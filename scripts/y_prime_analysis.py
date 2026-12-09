import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt
import sys
import os
from matplotlib.ticker import FuncFormatter

import argparse

from telotracker_common import (is_left_end, chr_end_of, sort_chr_ends, chr_palette,
                                load_expected_y_primes, default_reference_path, read_profile)

parser = argparse.ArgumentParser(
    description="Count Y' probe hits per read and compare to the expected Y' count of each chromosome end.",
    epilog="Examples:\n"
           "  # TeloTracker output folder (what telomere_analysis.sh runs)\n"
           "  python scripts/y_prime_analysis.py 6991_day0 results/6991_day0 --strain 6991\n"
           "  # Any other folder layout, e.g. an older 1003 working directory\n"
           "  python scripts/y_prime_analysis.py dorado_Rosemary_B2 results/Rosemary_B2 --profile 1003 --strain 6930 \\\n"
           "      --probe-dir old/dorado_Rosemary_B2/y_prime_blast_results_from_chr_anchored_reads/probes \\\n"
           "      --telomere-table old/dorado_Rosemary_B2/dorado_Rosemary_B2_post_telo_trimming.tsv",
    formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument('base_name')
parser.add_argument('output_dir', help='Where the Y-prime TSV, figures and stats are written')
parser.add_argument('--profile', default=None,
                    help="Reference profile (name in references/profiles/ or a .conf path). Sets the expected-Y' "
                         "table and the repeat-length cutoff unless those options are given explicitly.")
parser.add_argument('--strain', default=None,
                    help="Strain number; used to pick the expected-Y' row when base_name has no matching key")
parser.add_argument('--expected-y-primes', default=None,
                    help="Expected Y' counts table (default: from --profile, else telomerase_shutoff.tsv)")
parser.add_argument('--min-repeat-length', type=float, default=None,
                    help='Reads with repeat_length >= this (and an adapter after the telomere) are good telomere reads '
                         '(default: from --profile, else 30)')
parser.add_argument('--probe-dir', default=None,
                    help="Folder of per-end *blasted_probe.tsv files (default: <output_dir>/blast/y_prime_probe)")
parser.add_argument('--telomere-table', default=None,
                    help='Fine-trimming results (default: <output_dir>/<base_name>_post_telo_trimming.tsv)')
args = parser.parse_args()

profile = read_profile(args.profile) if args.profile else {}
if args.expected_y_primes is None:
    args.expected_y_primes = profile.get('Y_PRIME_EXPECTED_TSV',
                                         default_reference_path('y_prime_expected', 'telomerase_shutoff.tsv'))
if args.min_repeat_length is None:
    args.min_repeat_length = float(profile.get('MIN_TELOMERE_REPEAT_LENGTH', 30))

base_name  = args.base_name
output_dir = args.output_dir

print("Starting y_prime_analysis.py")

blast_dir      = os.path.join(output_dir, 'blast')
y_prime_dir    = args.probe_dir or os.path.join(output_dir, 'blast', 'y_prime_probe')
graphs_dir     = os.path.join(output_dir, 'graphs')
figures_dir    = os.path.join(output_dir, 'graphs', 'y_prime_figures')
stats_dir      = os.path.join(output_dir, 'graphs', 'stats_for_y_primes')

os.makedirs(figures_dir, exist_ok=True)
os.makedirs(stats_dir,   exist_ok=True)

telomere_repeat_results_input = args.telomere_table or os.path.join(output_dir, f'{base_name}_post_telo_trimming.tsv')
output_tsv_f_name             = os.path.join(output_dir, f'{base_name}_post_y_prime_probe.tsv')

strain_key, expected_y_primes = load_expected_y_primes(args.expected_y_primes, base_name, args.strain)
print(f"Expected Y' counts: row '{strain_key}' of {args.expected_y_primes}")


def read_direction(match_start_on_anchor, match_end_on_anchor):
    return 'forward' if match_start_on_anchor < match_end_on_anchor else 'reverse'

def repeat_type_of_read(l_end_chr, alignment_direction):
    if l_end_chr:
        return 'AC' if alignment_direction == 'forward' else 'TG'
    else:
        return 'TG' if alignment_direction == 'forward' else 'AC'

def match_length_calc(match_start_on_anchor, match_end_on_anchor):
    return abs(match_start_on_anchor - match_end_on_anchor)

def y_prime_change_calc(anchor_name):
    if anchor_name not in expected_y_primes:
        sys.exit(f"ERROR: {anchor_name} has no expected Y' count in {args.expected_y_primes} "
                 f"(row '{strain_key}'). Add a column for it.")
    return expected_y_primes[anchor_name]


def assign_delta_y_prime_sign(y_primes_relative_to_ref):
    if y_primes_relative_to_ref > 0:   return '+'
    elif y_primes_relative_to_ref < 0: return '-'
    else:                               return 'same'

def assign_reference_y_prime_end_status(reference_y_primes):
    if reference_y_primes == 0:    return 'Reference Y Primes = 0'
    if reference_y_primes == 1:    return 'Reference Y Primes = 1'
    elif reference_y_primes >= 2:  return 'Reference Y Primes = 2+'

def assign_read_y_prime_end_status(y_prime_probe_count):
    if y_prime_probe_count == 0:    return 'Read Y Primes = 0'
    if y_prime_probe_count == 1:    return 'Read Y Primes = 1'
    elif y_prime_probe_count >= 2:  return 'Read Y Primes = 2+'


# ---- Load all per-chromosome Y' probe blast results ----
# Header-only files (ends with no Y' hits) are skipped; concatenating empty tables triggers a pandas FutureWarning
probe_files = sorted(f for f in os.listdir(y_prime_dir) if f.endswith('blasted_probe.tsv'))
if not probe_files:
    sys.exit(f"ERROR: no *blasted_probe.tsv files in {y_prime_dir}")
tables = [pd.read_csv(os.path.join(y_prime_dir, f), sep='\t') for f in probe_files]
non_empty = [t for t in tables if not t.empty]
df = pd.concat(non_empty, ignore_index=True) if non_empty else tables[0].iloc[0:0]
print(f"Y' probe results: {len(probe_files)} files from {y_prime_dir}")

# Save combined probe results
combined_probe_out = os.path.join(y_prime_dir, f'all_{base_name}_probe_matches.tsv')
df.to_csv(combined_probe_out, sep='\t')

column_type_dict = {
    'read_id': str, 'total_read_length': int, 'read_bp_used_for_match': int,
    'match_start_on_read': int, 'match_end_on_read': int, 'anchor_name': str,
    'total_anchor_length': int, 'match_start_on_anchor': int, 'match_end_on_anchor': int,
    'pident': float, 'bitscore': float, 'evalue': float
}
df = df.astype(column_type_dict)

df_filtered = df[df['read_bp_used_for_match'] > df['total_anchor_length'] / 2]
df_filtered = df_filtered.sort_values(['read_id', 'match_start_on_read', 'bitscore'], ascending=False)
df_filtered['match_length'] = df_filtered.apply(
    lambda r: match_length_calc(r['match_start_on_anchor'], r['match_end_on_anchor']), axis=1)

df_filtered['l_end_chr']          = df_filtered['anchor_name'].apply(is_left_end)
df_filtered['alignment_direction'] = df_filtered.apply(
    lambda r: read_direction(r['match_start_on_anchor'], r['match_end_on_anchor']), axis=1)
df_filtered['repeat_type']        = df_filtered.apply(
    lambda r: repeat_type_of_read(r['l_end_chr'], r['alignment_direction']), axis=1)

read_y_prime_counts      = df_filtered['read_id'].value_counts().reset_index()
read_y_prime_counts.columns = ['read_id', 'y_prime_probe_count']

df_repeat_results = pd.read_csv(telomere_repeat_results_input, sep='\t', index_col=0)
df_repeat_results['read_id'] = df_repeat_results['read_id'].astype(str)

df_combined = pd.merge(df_repeat_results, read_y_prime_counts, on='read_id', how='outer')

df_combined['y_prime_probe_count'] = df_combined['y_prime_probe_count'].fillna(0)
df_combined = df_combined.dropna(subset=['anchor_name'])

df_combined['reference_y_primes']           = df_combined['anchor_name'].apply(y_prime_change_calc)
df_combined['y_primes_relative_to_ref']     = df_combined['y_prime_probe_count'] - df_combined['reference_y_primes']
df_combined['delta_y_prime_sign']           = df_combined['y_primes_relative_to_ref'].apply(assign_delta_y_prime_sign)
df_combined['reference_y_prime_end_status'] = df_combined['reference_y_primes'].apply(assign_reference_y_prime_end_status)
df_combined['read_y_prime_end_status']      = df_combined['y_prime_probe_count'].apply(assign_read_y_prime_end_status)
df_combined['y_prime_type_delta_y_prime_sign'] = df_combined['delta_y_prime_sign'] + ' ' + df_combined['reference_y_prime_end_status']

print(df_combined)

df_combined['chr_end']      = df_combined['anchor_name'].apply(chr_end_of)
chr_end_list   = sort_chr_ends(df_combined['chr_end'].unique())
chr_end_sorter = {c: i for i, c in enumerate(chr_end_list)}

df_combined['chr_end_rank'] = df_combined['chr_end'].map(chr_end_sorter)
df_combined.sort_values('chr_end_rank', ascending=True, inplace=True)

df_combined.to_csv(output_tsv_f_name, sep='\t', index=False)
print(f'Written: {output_tsv_f_name}')


# ---- Good telomere reads: repeat_length >= --min-repeat-length (set by the reference profile) ----
print(f'Good telomere reads: repeat_length >= {args.min_repeat_length} and adapter after telomere')
df_good_reads = df_combined.loc[(df_combined['repeat_length'] >= args.min_repeat_length) & (df_combined['Adapter_After_Telomere'] == True)]
print('Reads in df_good_reads:')
print(df_good_reads)
print(df_good_reads['y_prime_probe_count'].value_counts())
print(df_good_reads['y_primes_relative_to_ref'].value_counts())
print(df_good_reads['anchor_name'].value_counts())

# ---- Stats file output ----
stats_neutral  = df_good_reads[df_good_reads['delta_y_prime_sign'] == 'same']['y_primes_relative_to_ref'].describe()
stats_positive = df_good_reads[df_good_reads['delta_y_prime_sign'] == '+']['y_primes_relative_to_ref'].describe()
stats_negative = df_good_reads[df_good_reads['delta_y_prime_sign'] == '-']['y_primes_relative_to_ref'].describe()

output_stats_f_name = os.path.join(stats_dir, f'{base_name}_stats_y_prime.txt')
print(f'\nWriting {output_stats_f_name}')
with open(output_stats_f_name, 'w') as f:
    f.write(f'Neutral Y prime ends:\n{stats_neutral}\n'
            f'Positive Y prime ends:\n{stats_positive}\n'
            f'Negative Y prime ends:\n{stats_negative}\n')


# ---------------------------------------------------------------------------
# Y prime plots
# ---------------------------------------------------------------------------

def y_prime_count_violin_strip_plot(dataframe, section='all', plot_scale=(22, 9)):

    sns.set(style="whitegrid")

    chr_list = [c for c in chr_end_list if c in dataframe['chr_end'].unique()]

    if not chr_list:
        print(f'Warning: no chr_end values found in data, skipping y_prime_count_violin_strip_plot ({section})')
        return

    chr_color_dict = chr_palette(chr_end_list)
    chr_color_code = [chr_color_dict[c] for c in chr_list]
    sns.set_palette(chr_color_code)

    fig, ax = plt.subplots(figsize=plot_scale)
    sns.violinplot(x='chr_end', hue='chr_end', order=chr_list, y='y_primes_relative_to_ref', data=dataframe, gridsize=1000, cut=0, palette=chr_color_code,legend=False, ax=ax)
    sns.stripplot(x='chr_end', order=chr_list, y='y_primes_relative_to_ref', data=dataframe, linewidth=0.5, alpha=0.6, edgecolor="k", s=4, color="#FF2400", ax=ax)
    
    total_reads = len(dataframe)
    ax.set_title(f'{base_name} {section} Delta Y Primes (N = {total_reads} Reads, Ave. Y Prime to ref = {dataframe["y_primes_relative_to_ref"].mean():.3f})',
                 fontweight="bold", fontsize=20, color='k', pad=15)
    plt.xlabel("Chromosome End", fontweight="bold", fontsize=20)
    plt.ylabel("Delta Y Primes", fontweight="bold", fontsize=30)
    plt.xticks(fontweight="bold", fontsize=13)
    plt.yticks(fontweight="bold", fontsize=20)

    """
    for i, anchor in enumerate(chr_list):
        df_anchor = dataframe[dataframe['chr_end'] == anchor]
        num_reads = df_anchor['y_primes_relative_to_ref'].count()
        plt.text(i, ax.get_ylim()[1] - 0.4, f'{num_reads * 100 / total_reads:.0f}%',
                 ha='center', fontsize=10, fontweight="bold")
        ref_y = df_anchor['reference_y_primes'].iloc[0] if len(df_anchor) > 0 else 'N/A'
        plt.text(i, ax.get_ylim()[0] + 0.2, f'Ref={ref_y}',
                 ha='center', fontsize=10, fontweight="bold")
    """

    suffix = '' if section == 'all' else f'_{section}'
    save_file_name = os.path.join(figures_dir, f'{base_name}{suffix}_delta_y_primes.png')
    print(f'Graphing {save_file_name}...')
    plt.savefig(save_file_name, dpi=300, format="png")
    plt.close()


def delta_sign_violin_strip_plot(dataframe, plot_scale=(16, 9)):

    sns.set(style="whitegrid")

    fig, ax = plt.subplots(figsize=plot_scale)
    sns.violinplot(x='delta_y_prime_sign', hue='delta_y_prime_sign', hue_order=["-", "same", "+"], order=["-", "same", "+"], y='y_primes_relative_to_ref',
                   data=dataframe, gridsize=1000, cut=0, palette=['tab:red', 'tab:blue', 'tab:green'], legend=False, ax=ax)
    ax.set(ylim=(-10, 20))
    sns.stripplot(x='delta_y_prime_sign', order=["-", "same", "+"], y='y_primes_relative_to_ref', data=dataframe,
                  linewidth=0.5, alpha=0.6, edgecolor="k", s=4, color="tab:gray", ax=ax)

    total_reads    = len(dataframe)
    total_same     = len(dataframe[dataframe['delta_y_prime_sign'] == "same"])
    total_positive = len(dataframe[dataframe['delta_y_prime_sign'] == "+"])
    total_negative = len(dataframe[dataframe['delta_y_prime_sign'] == "-"])

    ax.set_title(f'{base_name} Delta Y Primes (N = {total_reads} Reads, -:{total_negative}, =:{total_same}, & +:{total_positive})',
                 fontweight="bold", fontsize=20, color='k', pad=15)
    plt.xlabel("Sign of Delta Y Primes", fontweight="bold", fontsize=20)
    plt.ylabel("Number of Delta Y Primes", fontweight="bold", fontsize=30)
    plt.xticks(fontweight="bold", fontsize=13)
    plt.yticks(fontweight="bold", fontsize=20)

    save_file_name = os.path.join(figures_dir, f'{base_name}_sign_delta_y_primes.png')
    print(f'Graphing {save_file_name}...')
    plt.savefig(save_file_name, dpi=300, format="png")
    plt.close()


def ref_y_prime_type_delta_barplot(dataframe, size=(16, 11)):
    """Percentage of -, same and + reads within each reference Y' class (0, 1, 2+)."""
    if dataframe.empty:
        return
    sns.set(style="ticks")
    fig, ax = plt.subplots(figsize=size)
    normalized = (dataframe.groupby(['reference_y_prime_end_status', 'delta_y_prime_sign']).size()
                  / dataframe.groupby('reference_y_prime_end_status').size() * 100).reset_index(name='percentage')
    sns.barplot(data=normalized, x='reference_y_prime_end_status', y='percentage', hue='delta_y_prime_sign',
                hue_order=['-', 'same', '+'], palette=['#e80008', '#00b6ff', '#00ff16'], ax=ax)
    ax.set_ylabel("Percentage of each Y Prime Type")
    ax.set_xlabel('')
    ax.set_title(f'{base_name} Delta by Reference Y Prime Type')
    ax.legend(title='Delta Y Prime')
    save_file_name = os.path.join(figures_dir, f'{base_name}_ref_y_prime_type_delta.png')
    print(f'Graphing {save_file_name}...')
    plt.savefig(save_file_name, dpi=300, format="png")
    plt.close()


# ---- Call plots on good telomere reads ----
df_y_prime = df_good_reads.dropna(subset=['y_primes_relative_to_ref', 'chr_end'])

if df_y_prime.empty:
    print("No good telomere reads with Y' information; skipping Y' plots.")
    sys.exit(0)

y_prime_count_violin_strip_plot(df_y_prime)
y_prime_count_violin_strip_plot(df_y_prime[df_y_prime['y_primes_relative_to_ref'] > 0], section='gain')

delta_sign_violin_strip_plot(df_y_prime)

ref_y_prime_type_delta_barplot(df_y_prime)
