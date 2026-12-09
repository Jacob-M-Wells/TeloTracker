"""
telotracker_common.py — helpers shared by the TeloTracker scripts.

Chromosome ends are never hardcoded: they come from the sequence names in the anchor
FASTA of the active reference profile (e.g. chr1L_anchor ... chr17R_anchor).
"""

import os
import re

import pandas as pd

ANCHOR_SUFFIX = '_anchor'

# 34 distinct colours (enough for 17 chromosomes); longer lists fall back to a generated palette
CHR_COLORS = ['#641E16', '#512E5F', '#4A235A', '#154360', '#2E86C1', '#0E6251', '#0B5345', '#145A32',
              '#7D6608', '#7E5109', '#D35400', '#626567', '#4D5656', '#212F3C', '#17202A', '#F93409',
              '#FFED24', '#CD6155', '#D7BDE2', '#BB8FCE', '#A9CCE3', '#AED6F1', '#A3E4D7', '#45B39D',
              '#229954', '#F7DC6F', '#F5B041', '#E59866', '#D7DBDD', '#95A5A6', '#5D6D7E', '#ABB2B9',
              '#FFC2B4', '#FFFEB4']


# ---------------------------------------------------------------------------------------
# Chromosome-end names
# ---------------------------------------------------------------------------------------

def chr_end_of(name):
    """'chr10L_anchor' / 'chr10L' / '10L' -> '10L'."""
    name = str(name)
    if name.endswith(ANCHOR_SUFFIX):
        name = name[:-len(ANCHOR_SUFFIX)]
    if name.startswith('chr'):
        name = name[3:]
    return name


def is_left_end(anchor_name):
    """True for left-arm anchors (chr<N>L_anchor)."""
    return chr_end_of(anchor_name).endswith('L')


def chr_end_sort_key(name):
    """Natural sort key: 1L, 1R, 2L, ..., 10L, ... (non-numeric chromosome names sort after)."""
    end = chr_end_of(name)
    chrom, arm = end[:-1], end[-1:]
    if chrom.isdigit():
        return (0, int(chrom), '', arm)
    return (1, 0, chrom, arm)


def sort_chr_ends(names):
    return sorted(names, key=chr_end_sort_key)


def read_anchor_names(anchor_fasta):
    """Anchor names (first word of each FASTA header), in natural chromosome order."""
    names = []
    with open(anchor_fasta) as f:
        for line in f:
            if line.startswith('>'):
                names.append(line[1:].split()[0])
    if not names:
        raise ValueError(f'No sequences found in anchor FASTA: {anchor_fasta}')
    return sort_chr_ends(names)


def chr_names_r_then_l(anchor_names):
    """['chr1R', ..., 'chrNR', 'chr1L', ..., 'chrNL'] — the per-chromosome file order the
    original pipeline used."""
    ends = [a[:-len(ANCHOR_SUFFIX)] if a.endswith(ANCHOR_SUFFIX) else a for a in anchor_names]
    right = sort_chr_ends([e for e in ends if e.endswith('R')])
    left = sort_chr_ends([e for e in ends if e.endswith('L')])
    return right + left


def chr_palette(names):
    """
    Colour per chromosome end, fixed per end regardless of which ends are present:
    chrN R -> CHR_COLORS[N-1], chrN L -> CHR_COLORS[17 + N-1] (the original 34-colour layout,
    17 right ends then 17 left ends). Other names fall back to a generated palette.
    Keys are returned exactly as given (e.g. 'chr1R_anchor' or '1R').
    """
    names = list(names)
    colors = {}
    for name in names:
        end = chr_end_of(name)
        chrom, arm = end[:-1], end[-1:]
        if chrom.isdigit() and 1 <= int(chrom) <= 17 and arm in ('L', 'R'):
            colors[name] = CHR_COLORS[(int(chrom) - 1) + (17 if arm == 'L' else 0)]
    missing = [n for n in names if n not in colors]
    if missing:
        import seaborn as sns
        colors.update(zip(missing, sns.color_palette('husl', len(missing)).as_hex()))
    return colors


# ---------------------------------------------------------------------------------------
# Expected Y' counts
# ---------------------------------------------------------------------------------------

def load_expected_y_primes(tsv_path, base_name, strain_number=None):
    """
    Return (strain_key, {anchor_name: expected_y_prime_count}) from a profile's table.

    Row choice:
      1. first row (file order) with an alias (aliases separated by '|') found in base_name
      2. otherwise a row with an alias equal to strain_number
      3. otherwise the 'default' row
    """
    df = pd.read_csv(tsv_path, sep='\t', comment='#', dtype={'strain_key': str})
    chr_cols = [c for c in df.columns if c != 'strain_key']

    def aliases(key):
        return [a.strip() for a in str(key).split('|') if a.strip()]

    chosen = None
    for _, row in df.iterrows():
        if row['strain_key'] == 'default':
            continue
        if any(a in base_name for a in aliases(row['strain_key'])):
            chosen = row
            break
    if chosen is None and strain_number is not None:
        for _, row in df.iterrows():
            if str(strain_number) in aliases(row['strain_key']):
                chosen = row
                break
    if chosen is None:
        default_rows = df[df['strain_key'] == 'default']
        if default_rows.empty:
            raise ValueError(f'No row matches "{base_name}" and no "default" row in {tsv_path}')
        chosen = default_rows.iloc[0]

    counts = {f'chr{c}{ANCHOR_SUFFIX}': int(chosen[c]) for c in chr_cols}
    return chosen['strain_key'], counts


def read_profile(profile):
    """
    Read a reference profile (references/profiles/<name>.conf, or a path to a .conf file) into a dict.
    Only simple KEY=VALUE lines are read; relative paths stay relative to the repository root and are
    resolved for the *_DB, *_FILE and *_TSV settings.
    """
    repo_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    path = profile if os.path.isfile(profile) else os.path.join(repo_dir, 'references', 'profiles', f'{profile}.conf')
    if not os.path.isfile(path):
        raise FileNotFoundError(f'Reference profile not found: {profile} ({path})')
    settings = {}
    for line in open(path):
        line = line.split('#', 1)[0].strip()
        if '=' not in line:
            continue
        key, value = line.split('=', 1)
        value = value.strip().strip('"').strip("'")
        if key.endswith(('_DB', '_FILE', '_TSV')) and value and not os.path.isabs(value):
            value = os.path.join(repo_dir, value)
        settings[key.strip()] = value
    return settings


def default_reference_path(*parts):
    """Path inside the repository's references/ directory."""
    repo_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    return os.path.join(repo_dir, 'references', *parts)
