#!/usr/bin/env python3
"""
compare_samples.py — compare telomere lengths between samples / genotypes (e.g. mutants vs WT).

Generalizes the stand-alone publication scripts (plot_publication_figures.py,
create_telomere_graphs.py): genotypes, replicates and chromosome ends come from a sample
sheet and the data, nothing is hardcoded.

Usage:
    python scripts/compare_samples.py --samples samples.tsv --outdir comparisons/pif1 \
        [--name pif1] [--reference-genotype WT] [--min-repeat-length 30] \
        [--outlier-quantiles 0.05 0.95] [--hue genotype|sample] [--ends-per-panel 6]

Sample sheet (tab-separated, one row per sequencing run; row order = plot order):
    sample_id   genotype    file
    1003_rep1   WT          results/1003_rep1/1003_rep1_post_y_prime_probe.tsv
    2191_rep1   pif1_delta  results/2191_rep1/2191_rep1_post_y_prime_probe.tsv
    ...
  'file' is the *_post_y_prime_probe.tsv from telomere_analysis.sh; relative paths are
  resolved from the sample sheet's folder. Samples sharing a genotype are replicates.

Read filtering (defaults match plot_publication_figures.py):
  - adapter found after the telomere (Adapter_After_Telomere == True)
  - repeat_length >= --min-repeat-length
  - per sample and chromosome end, keep reads between the --outlier-quantiles (inclusive);
    use --outlier-quantiles 0 1 to keep everything

Outputs (in --outdir):
  <name>_telomere_lengths_used.tsv        every read used, with sample, genotype, replicate
  <name>_sample_chr_end_summary.tsv       n / mean / median / sd / quantiles per sample x end
  <name>_genotype_chr_end_stats.tsv       mean of replicate means, sd, se, 95% CI per genotype x end
  <name>_stats_vs_<reference>.tsv         per end (and all ends): Mann-Whitney U on reads, with
                                          BH-adjusted q values, and a linear mixed model
                                          (repeat_length ~ genotype, random intercept per sample)
  figures/                                violin plots by chromosome end, mean +/- 95% CI plot,
                                          per-sample and per-genotype length histograms
"""

import argparse
import os
import sys
import warnings

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import seaborn as sns
from scipy import stats

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from telotracker_common import sort_chr_ends, chr_end_of  # noqa: E402

ALL_ENDS = 'all'


# ---------------------------------------------------------------------------------------
# Inputs
# ---------------------------------------------------------------------------------------

def parse_args():
    p = argparse.ArgumentParser(description='Compare telomere lengths between samples and genotypes.')
    p.add_argument('--samples', required=True, help='Sample sheet TSV: sample_id, genotype, file')
    p.add_argument('--outdir', required=True)
    p.add_argument('--name', default='comparison', help='Prefix for output files')
    p.add_argument('--reference-genotype', default=None,
                   help='Genotype the others are compared to (default: genotype of the first sample)')
    p.add_argument('--min-repeat-length', type=float, default=30)
    p.add_argument('--outlier-quantiles', type=float, nargs=2, default=[0.05, 0.95], metavar=('LOW', 'HIGH'))
    p.add_argument('--hue', choices=['genotype', 'sample'], default='genotype',
                   help='Group violins by genotype (replicates pooled) or by sample')
    p.add_argument('--ends-per-panel', type=int, default=6, help='Chromosome ends per panel figure')
    p.add_argument('--max-plot-length', type=float, default=2000, help='x/y limit for length plots (bp)')
    return p.parse_args()


def load_samples(sheet_path, min_repeat_length, quantiles):
    sheet = pd.read_csv(sheet_path, sep='\t', comment='#', dtype=str).dropna(how='all')
    missing = {'sample_id', 'genotype', 'file'} - set(sheet.columns)
    if missing:
        sys.exit(f'ERROR: sample sheet is missing column(s): {", ".join(sorted(missing))}')
    if sheet['sample_id'].duplicated().any():
        sys.exit(f'ERROR: duplicate sample_id in {sheet_path}')

    sheet_dir = os.path.dirname(os.path.abspath(sheet_path))
    low_q, high_q = quantiles
    frames, replicate_counter = [], {}

    for order, row in enumerate(sheet.itertuples(index=False)):
        path = row.file if os.path.isabs(row.file) else os.path.join(sheet_dir, row.file)
        if not os.path.exists(path):
            sys.exit(f'ERROR: file for {row.sample_id} not found: {path}')
        df = pd.read_csv(path, sep='\t')
        if 'chr_end' not in df.columns:
            df['chr_end'] = df['anchor_name'].map(chr_end_of)

        n_all = len(df)
        df = df[(df['Adapter_After_Telomere'] == True) & (df['repeat_length'] >= min_repeat_length)].copy()
        n_good = len(df)

        if (low_q, high_q) != (0, 1) and n_good:
            bounds = df.groupby('chr_end')['repeat_length'].quantile([low_q, high_q]).unstack()
            lo = df['chr_end'].map(bounds[low_q])
            hi = df['chr_end'].map(bounds[high_q])
            df = df[df['repeat_length'].between(lo, hi)]

        replicate_counter[row.genotype] = replicate_counter.get(row.genotype, 0) + 1
        df = df.assign(sample_id=row.sample_id, genotype=row.genotype,
                       replicate=replicate_counter[row.genotype], plot_order=order)
        frames.append(df[['sample_id', 'genotype', 'replicate', 'plot_order', 'chr_end', 'repeat_length']])
        print(f'  {row.sample_id:<30} {row.genotype:<16} rep {replicate_counter[row.genotype]}: '
              f'{n_all} anchored reads, {n_good} good telomeres, {len(df)} after outlier trim')

    data = pd.concat(frames, ignore_index=True)
    data['repeat_length'] = data['repeat_length'].astype(float)
    return sheet, data


# ---------------------------------------------------------------------------------------
# Tables
# ---------------------------------------------------------------------------------------

def with_all_ends(data):
    """Duplicate rows under chr_end='all' so every summary also has a whole-genome row."""
    return pd.concat([data, data.assign(chr_end=ALL_ENDS)], ignore_index=True)


def sample_summary(data, chr_order):
    g = with_all_ends(data).groupby(['sample_id', 'genotype', 'replicate', 'chr_end'])['repeat_length']
    out = g.agg(n='count', mean='mean', median='median', sd='std',
                q05=lambda x: x.quantile(0.05), q95=lambda x: x.quantile(0.95)).reset_index()
    return order_rows(out, chr_order, ['sample_id'])


def genotype_ci_stats(data, chr_order):
    """Mean of per-replicate means with a t-based 95% CI across replicates (n >= 2)."""
    rep_means = (with_all_ends(data)
                 .groupby(['genotype', 'chr_end', 'sample_id'])['repeat_length'].mean()
                 .reset_index(name='replicate_mean'))
    out = (rep_means.groupby(['genotype', 'chr_end'])['replicate_mean']
           .agg(mean_of_replicate_means='mean', sd='std', n_replicates='count').reset_index())
    out['se'] = out['sd'] / np.sqrt(out['n_replicates'])
    t_crit = out['n_replicates'].apply(lambda n: stats.t.ppf(0.975, n - 1) if n > 1 else np.nan)
    out['ci95_lower'] = out['mean_of_replicate_means'] - t_crit * out['se']
    out['ci95_upper'] = out['mean_of_replicate_means'] + t_crit * out['se']
    return order_rows(out, chr_order, ['genotype'])


def bh_adjust(p):
    """Benjamini-Hochberg q values (NaN-safe)."""
    p = pd.Series(p, dtype=float)
    ok = p.dropna()
    if ok.empty:
        return p
    order = ok.sort_values().index
    ranked = ok.loc[order] * len(ok) / np.arange(1, len(ok) + 1)
    q = np.minimum.accumulate(ranked[::-1])[::-1].clip(upper=1)
    return q.reindex(p.index)


def mixed_model(df, reference, extra_fixed=''):
    """repeat_length ~ genotype (+ extra), random intercept per sample. Returns {genotype: (coef, se, p)}."""
    import statsmodels.formula.api as smf
    formula = f'repeat_length ~ C(genotype, Treatment(reference={reference!r})){extra_fixed}'
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        fit = smf.mixedlm(formula, data=df, groups=df['sample_id']).fit()
    results = {}
    for term in fit.params.index:
        if term.startswith('C(genotype'):
            geno = term.split('[T.')[-1].rstrip(']')
            results[geno] = (fit.params[term], fit.bse[term], fit.pvalues[term])
    return results


def stats_vs_reference(data, reference, chr_order):
    try:
        import statsmodels  # noqa: F401
        have_statsmodels = True
    except ImportError:
        have_statsmodels = False
        print('  statsmodels not installed — mixed models skipped (conda install statsmodels)')

    rows = []
    others = [g for g in data['genotype'].unique() if g != reference]
    replicates = data.groupby('genotype')['sample_id'].nunique()

    for end in chr_order + [ALL_ENDS]:
        df_end = data if end == ALL_ENDS else data[data['chr_end'] == end]
        ref_vals = df_end.loc[df_end['genotype'] == reference, 'repeat_length']

        mm = {}
        if have_statsmodels and df_end['genotype'].nunique() > 1 and (df_end['genotype'] == reference).any():
            try:
                extra = ' + C(chr_end)' if end == ALL_ENDS else ''
                mm = mixed_model(df_end, reference, extra)
            except Exception as e:  # singular fits etc.
                print(f'  mixed model failed at {end}: {e}')

        for geno in others:
            vals = df_end.loc[df_end['genotype'] == geno, 'repeat_length']
            row = {'chr_end': end, 'genotype': geno, 'reference': reference,
                   'n_reads': len(vals), 'n_reads_reference': len(ref_vals),
                   'n_replicates': replicates.get(geno, 0), 'n_replicates_reference': replicates.get(reference, 0),
                   'median': vals.median(), 'median_reference': ref_vals.median(),
                   'mean': vals.mean(), 'mean_reference': ref_vals.mean(),
                   'mannwhitney_U': np.nan, 'mannwhitney_p': np.nan,
                   'mixedlm_diff_bp': np.nan, 'mixedlm_se': np.nan, 'mixedlm_p': np.nan}
            if len(vals) and len(ref_vals):
                u, p = stats.mannwhitneyu(vals, ref_vals, alternative='two-sided')
                row.update(mannwhitney_U=u, mannwhitney_p=p)
            if geno in mm:
                row.update(mixedlm_diff_bp=mm[geno][0], mixedlm_se=mm[geno][1], mixedlm_p=mm[geno][2])
            rows.append(row)

    out = pd.DataFrame(rows)
    if out.empty:
        return out
    # BH correction across chromosome ends, separately for each genotype (whole-genome row excluded)
    per_end = out['chr_end'] != ALL_ENDS
    for col in ['mannwhitney_p', 'mixedlm_p']:
        q_col = col.replace('_p', '_q_bh')
        out[q_col] = np.nan
        for geno in others:
            idx = out.index[per_end & (out['genotype'] == geno)]
            out.loc[idx, q_col] = bh_adjust(out.loc[idx, col]).values
    out['note'] = np.where((out['n_replicates'] < 2) | (out['n_replicates_reference'] < 2),
                           'fewer than 2 replicates in a group: mixed-model p values are not reliable', '')
    return order_rows(out, chr_order, ['genotype'])


def order_rows(df, chr_order, first_keys):
    rank = {c: i for i, c in enumerate(chr_order + [ALL_ENDS])}
    return (df.assign(_rank=df['chr_end'].map(rank))
              .sort_values(first_keys + ['_rank'], kind='stable').drop(columns='_rank'))


# ---------------------------------------------------------------------------------------
# Figures
# ---------------------------------------------------------------------------------------

def violin_by_chr_end(data, chr_ends, hue, hue_order, palette, title, path, max_len):
    df = data[data['chr_end'].isin(chr_ends)]
    if df.empty:
        return
    sns.set(style='ticks')
    fig, ax = plt.subplots(figsize=(max(6, len(chr_ends) * max(0.8, 0.35 * len(hue_order))), 8))
    sns.violinplot(data=df, x='chr_end', order=chr_ends, y='repeat_length', hue=hue, hue_order=hue_order,
                   palette=palette, inner='quart', cut=0, ax=ax)
    sns.stripplot(data=df, x='chr_end', order=chr_ends, y='repeat_length', hue=hue, hue_order=hue_order,
                  dodge=True, jitter=0.05, alpha=0.4, size=1.5, palette='dark:black', legend=False, ax=ax)
    counts = df.groupby(['chr_end', hue])['repeat_length'].agg(['count', 'max'])
    width = 0.8 / len(hue_order)
    for i, end in enumerate(chr_ends):
        for j, h in enumerate(hue_order):
            if (end, h) in counts.index:
                n, top = counts.loc[(end, h)]
                ax.text(i - 0.4 + width * (j + 0.5), min(top, max_len) + 10, f'n={int(n)}',
                        ha='center', va='bottom', fontsize=6, rotation=90)
    ax.set_ylim(0, min(max_len, df['repeat_length'].max()) * 1.15)
    ax.set_title(title)
    ax.set_xlabel('Chromosome End')
    ax.set_ylabel('Telomere Length (bp)')
    ax.legend(title=hue, bbox_to_anchor=(1.01, 1), loc='upper left')
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()
    print(f'  {path}')


def ci_plot(ci_stats, chr_order, genotype_order, palette, title, path):
    df = ci_stats[ci_stats['chr_end'].isin(chr_order)]
    if df.empty:
        return
    sns.set(style='ticks')
    fig, ax = plt.subplots(figsize=(max(8, len(chr_order) * 0.45), 6))
    width = 0.8 / len(genotype_order)
    x = {c: i for i, c in enumerate(chr_order)}
    for j, geno in enumerate(genotype_order):
        g = df[df['genotype'] == geno]
        xs = g['chr_end'].map(x) - 0.4 + width * (j + 0.5)
        err = np.vstack([g['mean_of_replicate_means'] - g['ci95_lower'], g['ci95_upper'] - g['mean_of_replicate_means']])
        ax.errorbar(xs, g['mean_of_replicate_means'], yerr=np.nan_to_num(err), fmt='o', ms=4,
                    capsize=2, color=palette[geno], label=geno)
    ax.set_xticks(range(len(chr_order)))
    ax.set_xticklabels(chr_order)
    ax.set_xlabel('Chromosome End')
    ax.set_ylabel('Mean telomere length (bp)\nmean of replicate means ± 95% CI')
    ax.set_title(title)
    ax.legend(bbox_to_anchor=(1.01, 1), loc='upper left')
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()
    print(f'  {path}')


def length_histogram(df, title, path, max_len, color='#4863A0'):
    sns.set(style='ticks')
    fig, ax = plt.subplots(figsize=(16, 11))
    sns.histplot(data=df, x='repeat_length', binwidth=25, binrange=(0, max_len), kde=True,
                 stat='percent', color=color, line_kws={'linewidth': 3}, ax=ax)
    mean, sd, kurt = df['repeat_length'].mean(), df['repeat_length'].std(), df['repeat_length'].kurtosis()
    ax.axvline(mean, color='black', linestyle='--', linewidth=2)
    n_over = int((df['repeat_length'] > max_len).sum())
    extra = f', {n_over} > {int(max_len)} bp not shown' if n_over else ''
    ax.set_title(f'{title} (N = {len(df)}, Mean = {mean:.0f}, SD = {sd:.1f}, kurtosis = {kurt:.2f}{extra})',
                 fontweight='bold', fontsize=18, pad=20)
    ax.set_xlabel('Telomere Repeat Length (bp)', fontweight='bold', fontsize=26)
    ax.set_ylabel('Frequency (%)', fontweight='bold', fontsize=26)
    ax.tick_params(axis='both', direction='out', length=8, width=2, labelsize=20)
    ax.set_xlim(0, max_len)
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()
    print(f'  {path}')


def genotype_overlay(data, genotype_order, palette, title, path, max_len):
    sns.set(style='ticks')
    fig, ax = plt.subplots(figsize=(14, 9))
    sns.kdeplot(data=data, x='repeat_length', hue='genotype', hue_order=genotype_order, palette=palette,
                common_norm=False, clip=(0, max_len), linewidth=2.5, ax=ax)
    ax.set_xlim(0, max_len)
    ax.set_xlabel('Telomere Repeat Length (bp)')
    ax.set_ylabel('Density (each genotype normalized)')
    ax.set_title(title)
    plt.tight_layout()
    plt.savefig(path, dpi=300)
    plt.close()
    print(f'  {path}')


# ---------------------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------------------

def main():
    args = parse_args()
    fig_dir = os.path.join(args.outdir, 'figures')
    os.makedirs(fig_dir, exist_ok=True)
    name = args.name

    print('Loading samples...')
    sheet, data = load_samples(args.samples, args.min_repeat_length, args.outlier_quantiles)

    genotype_order = list(dict.fromkeys(sheet['genotype']))
    sample_order = list(sheet['sample_id'])
    reference = args.reference_genotype or genotype_order[0]
    if reference not in genotype_order:
        sys.exit(f'ERROR: reference genotype "{reference}" is not in the sample sheet ({", ".join(genotype_order)})')
    genotype_order = [reference] + [g for g in genotype_order if g != reference]
    chr_order = sort_chr_ends(data['chr_end'].unique())

    geno_palette = dict(zip(genotype_order, sns.color_palette('Set2', len(genotype_order)).as_hex()))
    sample_palette = dict(zip(sample_order, sns.color_palette('pastel', len(sample_order)).as_hex()))

    print(f'\n{len(data)} reads from {len(sample_order)} samples, {len(genotype_order)} genotypes, '
          f'{len(chr_order)} chromosome ends; reference genotype = {reference}')

    # --- Tables ---
    print('\nWriting tables...')
    tables = {
        'telomere_lengths_used': data.drop(columns='plot_order'),
        'sample_chr_end_summary': sample_summary(data, chr_order),
        'genotype_chr_end_stats': genotype_ci_stats(data, chr_order),
    }
    if len(genotype_order) > 1:
        tables[f'stats_vs_{reference}'] = stats_vs_reference(data, reference, chr_order)
    geno_rank = {g: i for i, g in enumerate(genotype_order)}
    for key, df in tables.items():
        if key != 'telomere_lengths_used':   # keep genotypes in sample-sheet order (reference first)
            df = df.assign(_g=df['genotype'].map(geno_rank)).sort_values('_g', kind='stable').drop(columns='_g')
        path = os.path.join(args.outdir, f'{name}_{key}.tsv')
        df.to_csv(path, sep='\t', index=False, float_format=None if key == 'telomere_lengths_used' else '%.6g')
        print(f'  {path}')

    # --- Figures ---
    print('\nPlotting...')
    hue = 'genotype' if args.hue == 'genotype' else 'sample_id'
    hue_order = genotype_order if hue == 'genotype' else sample_order
    palette = geno_palette if hue == 'genotype' else sample_palette

    violin_by_chr_end(data, chr_order, hue, hue_order, palette, f'{name}: telomere length by chromosome end',
                      os.path.join(fig_dir, f'{name}_all_chr_ends_by_{args.hue}.png'), args.max_plot_length)
    step = max(1, args.ends_per_panel)
    for k in range(0, len(chr_order), step):
        part = chr_order[k:k + step]
        violin_by_chr_end(data, part, hue, hue_order, palette, f'{name}: chr ends {part[0]}–{part[-1]}',
                          os.path.join(fig_dir, f'{name}_chr_ends_part{k // step + 1}_by_{args.hue}.png'),
                          args.max_plot_length)

    ci_plot(tables['genotype_chr_end_stats'], chr_order, genotype_order, geno_palette,
            f'{name}: mean telomere length per chromosome end',
            os.path.join(fig_dir, f'{name}_mean_ci_by_genotype.png'))

    if len(genotype_order) > 1:
        genotype_overlay(data, genotype_order, geno_palette, f'{name}: telomere length distribution',
                         os.path.join(fig_dir, f'{name}_genotype_length_density.png'), args.max_plot_length)

    for sample_id in sample_order:
        df_s = data[data['sample_id'] == sample_id]
        if len(df_s):
            length_histogram(df_s, sample_id, os.path.join(fig_dir, f'{name}_{sample_id}_length_histogram.png'),
                             args.max_plot_length, color=geno_palette[df_s['genotype'].iloc[0]])

    print('\ncompare_samples.py done')


if __name__ == '__main__':
    main()
