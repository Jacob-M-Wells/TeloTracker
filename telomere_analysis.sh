#!/bin/bash
set -euo pipefail

#######################################################################################
# TeloTracker - Analysis Pipeline
#
# Usage:
#   bash telomere_analysis.sh [--profile NAME] <input> <base_name> <output_dir> <strain_number> [strain_ref_dir]
#
# Arguments:
#   input            Path to input .bam, .fastq, or .fastq.gz file
#   base_name        Sample name used for output file naming (e.g. "6991_day0")
#   output_dir       Directory where all outputs will be written
#   strain_number    Strain identifier (e.g. 6991, 7172, 7302, 1003)
#   strain_ref_dir   (Optional) Path to strain-specific reference directory for Steps 7-10
#                    e.g. "references/6991_features". Omit or set to "none" for core analysis only
#
# Options:
#   -p, --profile NAME   Reference profile (default: telomerase_shutoff). NAME is a file in
#                        references/profiles/ (without .conf) or a path to a .conf file.
#                        Available: telomerase_shutoff, telomerase_deletion, 1003
#                        The PROFILE environment variable works too.
#
# Environment:
#   THREADS              CPU threads for BLAST and Porechop (default 80)
#
# Examples:
#   bash telomere_analysis.sh sample.bam 6991_day0 ./results 6991
#   bash telomere_analysis.sh sample.fastq.gz 6991_day0 ./results 6991 references/6991_features
#   bash telomere_analysis.sh --profile 1003 2191_repeat1.bam 2191_repeat1 ./results 2191
#
# A reference profile (references/profiles/*.conf) sets everything that is specific to a
# reference genome: the anchor set (and so the chromosome ends analysed), the anchor BLAST
# settings, the Y' probe, read pre-filtering, the fine-trimming input, the good-telomere
# repeat-length cutoff and the expected Y' count table. See references/profiles/1003.conf.
#######################################################################################

REPO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPT_DIR="$REPO_DIR/scripts"

usage() { sed -n '5,31p' "${BASH_SOURCE[0]}" | sed 's/^# \{0,1\}//'; }
# sed: print the header lines 5-31 of this script (-n with 'p' prints only that range),
#      then strip the leading "# " from each line so the help text reads cleanly.

# --- Arguments ---
PROFILE=${PROFILE:-telomerase_shutoff}
positional=()
while [[ $# -gt 0 ]]; do
    case "$1" in
        -p|--profile) PROFILE="$2"; shift 2 ;;
        --profile=*)  PROFILE="${1#*=}"; shift ;;
        -h|--help)    usage; exit 0 ;;
        *)            positional+=("$1"); shift ;;
    esac
done

if [[ ${#positional[@]} -lt 4 ]]; then
    usage
    exit 1
fi

INPUT=${positional[0]}
BASE_NAME=${positional[1]}
OUTPUT_DIR=${positional[2]}
STRAIN_NUMBER=${positional[3]}
STRAIN_REF_DIR=${positional[4]:-"none"}

# --- Configuration ---
THREADS=${THREADS:-80}

# --- Load the reference profile ---
if [[ -f "$PROFILE" ]]; then
    PROFILE_FILE="$PROFILE"
else
    PROFILE_FILE="$REPO_DIR/references/profiles/${PROFILE}.conf"
fi
if [[ ! -f "$PROFILE_FILE" ]]; then
    echo "ERROR: reference profile '$PROFILE' not found ($PROFILE_FILE)"
    echo "       Available: $(ls "$REPO_DIR/references/profiles" | sed 's/\.conf$//' | tr '\n' ' ')"
    # sed: drop the .conf extension from each file name; tr puts the names on one line
    exit 1
fi
# shellcheck source=/dev/null
source "$PROFILE_FILE"

# Profile paths may be relative to the repository root
resolve() { case "$1" in /*) echo "$1" ;; *) echo "$REPO_DIR/$1" ;; esac; }
ANCHOR_DB=$(resolve "$ANCHOR_DB")
Y_PRIME_PROBE_DB=$(resolve "$PROBE_DB")
ADAPTER_SEQ_FILE=$(resolve "$ADAPTER_SEQ_FILE")
Y_PRIME_EXPECTED_TSV=$(resolve "$Y_PRIME_EXPECTED_TSV")

for f in "$ANCHOR_DB" "$Y_PRIME_PROBE_DB" "$ADAPTER_SEQ_FILE" "$Y_PRIME_EXPECTED_TSV"; do
    [[ -f "$f" ]] || { echo "ERROR: file from profile not found: $f"; exit 1; }
done

ANCHOR_SET=$(basename "$ANCHOR_DB" .fasta)

# Chromosome ends to analyse = anchor names in the anchor FASTA (chr1L_anchor -> chr1L)
# sed: -n prints nothing by default; on header lines (starting with '>') capture the name
#      before "_anchor" and print only that capture (the trailing 'p').
CHR_ENDS=($(sed -n 's/^>\([^ ]*\)_anchor.*/\1/p' "$ANCHOR_DB"))
if [[ ${#CHR_ENDS[@]} -eq 0 ]]; then
    echo "ERROR: no chr*_anchor sequences found in $ANCHOR_DB"
    exit 1
fi

# --- Output subdirectories ---
dir_blast=$OUTPUT_DIR/blast
dir_chr_anchors=$OUTPUT_DIR/blast/chr_anchor_reads
dir_y_prime_blast=$OUTPUT_DIR/blast/y_prime_probe
dir_porechop=$OUTPUT_DIR/porechop
dir_graphs=$OUTPUT_DIR/graphs
dir_repeatmasker_y=$OUTPUT_DIR/repeatmasker/y_primes
dir_repeatmasker_x=$OUTPUT_DIR/repeatmasker/x_element_ends
dir_repeatmasker_spacer=$OUTPUT_DIR/repeatmasker/spacers

porechop_log=$dir_porechop/${BASE_NAME}_porechop.log

BLAST_HEADER="read_id\ttotal_read_length\tread_bp_used_for_match\tmatch_start_on_read\tmatch_end_on_read\tanchor_name\ttotal_anchor_length\tmatch_start_on_anchor\tmatch_end_on_anchor\tpident\tbitscore\tevalue"
BLAST_OUTFMT="6 qseqid qlen length qstart qend sseqid slen sstart send pident bitscore evalue"

#######################################################################################

mkdir -p "$dir_blast" "$dir_chr_anchors" "$dir_y_prime_blast" "$dir_porechop" "$dir_graphs"

# Record the settings used for this run (for methods sections / reproducibility)
settings_file=$OUTPUT_DIR/${BASE_NAME}_run_settings.txt
{
    echo "TeloTracker run: $(date)"
    echo "git commit:      $(git --git-dir="$REPO_DIR/.git" rev-parse --short HEAD 2>/dev/null || echo unknown)"
    echo "input:           $INPUT"
    echo "base_name:       $BASE_NAME"
    echo "strain_number:   $STRAIN_NUMBER"
    echo "strain_ref_dir:  $STRAIN_REF_DIR"
    echo "profile:         $PROFILE_FILE"
    echo "  description:   $PROFILE_DESCRIPTION"
    echo "  anchors:       $ANCHOR_DB (${#CHR_ENDS[@]} chromosome ends)"
    echo "  anchor blast:  -task $ANCHOR_BLAST_TASK -perc_identity $ANCHOR_PERC_IDENTITY -min_raw_gapped_score $ANCHOR_MIN_RAW_GAPPED_SCORE"
    echo "  probe:         $Y_PRIME_PROBE_DB (-perc_identity $PROBE_PERC_IDENTITY)"
    echo "  adapters:      $ADAPTER_SEQ_FILE"
    echo "  prefilter:     $PREFILTER_READS (min length $PREFILTER_MIN_LENGTH, min qscore $PREFILTER_MIN_QSCORE)"
    echo "  trim input:    $TRIM_INPUT"
    echo "  good telomere: repeat_length >= $MIN_TELOMERE_REPEAT_LENGTH with adapter after telomere"
    echo "  expected Y':   $Y_PRIME_EXPECTED_TSV"
} > "$settings_file"

echo "===== TeloTracker: Starting $BASE_NAME ====="
sed 's/^/  /' "$settings_file"   # sed: indent each settings line by two spaces for the log
echo ""

# -------------------------------------------------------------------------------------
echo "----- Step 0: Prep input files -----"
# -------------------------------------------------------------------------------------

raw_fastq=$OUTPUT_DIR/${BASE_NAME}_raw.fastq
filtered_fastq=$OUTPUT_DIR/${BASE_NAME}.fastq
input_fasta=$OUTPUT_DIR/${BASE_NAME}.fasta

# Step 0a: Convert input to raw fastq
if [[ "$INPUT" == *.bam ]]; then
    echo "  Converting BAM to FASTQ..."
    samtools fastq -T '*' "$INPUT" > "$raw_fastq"
elif [[ "$INPUT" == *.fastq.gz ]]; then
    echo "  Decompressing FASTQ..."
    zcat "$INPUT" > "$raw_fastq"
elif [[ "$INPUT" == *.fastq ]]; then
    echo "  Copying FASTQ..."
    cp "$INPUT" "$raw_fastq"
else
    echo "ERROR: Unrecognized input format: $INPUT"
    echo "       Expected .bam, .fastq, or .fastq.gz"
    exit 1
fi

# Step 0b: Optional read pre-filter by length and qscore (set by the profile)
if [[ "$PREFILTER_READS" == "true" ]]; then
    echo "  Filtering reads (min length: ${PREFILTER_MIN_LENGTH}bp, min qscore: ${PREFILTER_MIN_QSCORE})..."
    python "$SCRIPT_DIR/filter_reads.py" "$raw_fastq" "$filtered_fastq" "$PREFILTER_MIN_LENGTH" "$PREFILTER_MIN_QSCORE"
else
    echo "  Read pre-filter off for this profile — using all reads"
    mv "$raw_fastq" "$filtered_fastq"
fi

# Step 0c: Convert fastq to fasta
# sed explanation:
#   1~4s/^@/>/p  — on every 4th line starting at line 1 (the header), replace @ with > and print
#   2~4p         — print every 4th line starting at line 2 (the sequence)
sed -n '1~4s/^@/>/p;2~4p' "$filtered_fastq" > "$input_fasta"

# -------------------------------------------------------------------------------------
echo "----- Step 1: BLAST reads for chromosome anchors -----"
# -------------------------------------------------------------------------------------

blast_out=$dir_blast/${BASE_NAME}_blasted_${ANCHOR_SET}.tsv

echo -e "$BLAST_HEADER" > "$blast_out"

blastn \
    -query "$input_fasta" \
    -db "$ANCHOR_DB" \
    -task "$ANCHOR_BLAST_TASK" \
    -perc_identity "$ANCHOR_PERC_IDENTITY" \
    -min_raw_gapped_score "$ANCHOR_MIN_RAW_GAPPED_SCORE" \
    -num_threads "$THREADS" \
    -outfmt "$BLAST_OUTFMT" \
    >> "$blast_out"

# -------------------------------------------------------------------------------------
echo "----- Step 2: Filter BLAST results for anchored reads -----"
# -------------------------------------------------------------------------------------

python "$SCRIPT_DIR/filter_for_reads_with_anchors.py" "$BASE_NAME" "$ANCHOR_SET" "$OUTPUT_DIR"

# -------------------------------------------------------------------------------------
echo "----- Step 3: Split and label chromosome-anchored reads -----"
# -------------------------------------------------------------------------------------

python "$SCRIPT_DIR/split_and_label_all_reads_include_anchor.py" "$BASE_NAME" "$ANCHOR_SET" "$OUTPUT_DIR" "$ANCHOR_DB"

# -------------------------------------------------------------------------------------
echo "----- Step 4: Trim adapters with Porechop and fine-trim telomeres -----"
# -------------------------------------------------------------------------------------

cat "$dir_chr_anchors/${BASE_NAME}_blasted_${ANCHOR_SET}"_chr*_anchor_reads.fasta \
    > "$OUTPUT_DIR/${BASE_NAME}_all_chr_anchored_reads.fasta"

porechop_abi \
    -t "$THREADS" \
    --format fastq -ddb -v 3 --no_split \
    -cap "$ADAPTER_SEQ_FILE" \
    -i "$OUTPUT_DIR/${BASE_NAME}_all_chr_anchored_reads.fasta" \
    -o "$dir_porechop/${BASE_NAME}_trimmed.fastq" \
    > "$porechop_log"

sed -n '1~4s/^@/>/p;2~4p' "$dir_porechop/${BASE_NAME}_trimmed.fastq" \
    > "$dir_porechop/${BASE_NAME}_trimmed.fasta"

python "$SCRIPT_DIR/check_for_adapters.py" "$BASE_NAME" "$porechop_log" "$OUTPUT_DIR"
python "$SCRIPT_DIR/compare_adapter_callers_dorado.py" "$BASE_NAME" "$ANCHOR_SET" "$OUTPUT_DIR" "$input_fasta"
python "$SCRIPT_DIR/fine_telomere_trimming.py" "$BASE_NAME" "$ANCHOR_SET" "$OUTPUT_DIR" "$ANCHOR_DB" "$TRIM_INPUT"

# -------------------------------------------------------------------------------------
echo "----- Step 5: BLAST anchored reads for Y' probe sequences -----"
# -------------------------------------------------------------------------------------

for chr_end in "${CHR_ENDS[@]}"; do
    echo "  Blasting ${chr_end}"

    query=$dir_chr_anchors/${BASE_NAME}_blasted_${ANCHOR_SET}_${chr_end}_anchor_reads
    out=$dir_y_prime_blast/${BASE_NAME}_${chr_end}_blasted_probe.tsv

    echo -e "$BLAST_HEADER" > "$out"

    if [[ ! -s "$query.fasta" ]]; then
        echo "    No reads for ${chr_end} — skipping"
        continue
    fi

    blastn \
        -query "$query.fasta" \
        -db "$Y_PRIME_PROBE_DB" \
        -perc_identity "$PROBE_PERC_IDENTITY" \
        -num_threads "$THREADS" \
        -outfmt "$BLAST_OUTFMT" \
        >> "$out"
done

# -------------------------------------------------------------------------------------
echo "----- Step 6: Y' analysis and telomere graphs -----"
# -------------------------------------------------------------------------------------

python "$SCRIPT_DIR/y_prime_analysis.py" "$BASE_NAME" "$OUTPUT_DIR" \
    --strain "$STRAIN_NUMBER" \
    --expected-y-primes "$Y_PRIME_EXPECTED_TSV" \
    --min-repeat-length "$MIN_TELOMERE_REPEAT_LENGTH"

python "$SCRIPT_DIR/single_sample_plots.py" "$BASE_NAME" "$OUTPUT_DIR" \
    --min-repeat-length "$MIN_TELOMERE_REPEAT_LENGTH"

# -------------------------------------------------------------------------------------
# Steps 7-10: Reference-based RepeatMasker analysis (Y', X element ends, spacers)
# Requires a strain-specific reference directory — pass as the 5th argument
# -------------------------------------------------------------------------------------

if [[ "$STRAIN_REF_DIR" == "none" ]]; then
    echo ""
    echo "===== No strain reference directory provided — skipping Steps 7-10. ====="
    echo "===== TeloTracker: $BASE_NAME complete (core analysis only). ====="
    exit 0
fi

if [[ ! -d "$STRAIN_REF_DIR" ]]; then
    echo ""
    echo "WARNING: Strain reference directory '$STRAIN_REF_DIR' not found — skipping Steps 7-10."
    echo "===== TeloTracker: $BASE_NAME complete (core analysis only). ====="
    exit 0
fi

echo "  Using reference strain features for: $STRAIN_NUMBER ($STRAIN_REF_DIR)"

# -------------------------------------------------------------------------------------
echo "----- Step 7: RepeatMasker for Y' sequences -----"
# -------------------------------------------------------------------------------------

mkdir -p "$dir_repeatmasker_y"

if [ -n "$(ls -A "$dir_repeatmasker_y")" ]; then
    rm -r "$dir_repeatmasker_y"/*
fi

for chr_end in "${CHR_ENDS[@]}"; do
    echo "  Searching ${chr_end}"

    query=$dir_chr_anchors/${BASE_NAME}_blasted_${ANCHOR_SET}_${chr_end}_anchor_reads
    out=$dir_repeatmasker_y/${BASE_NAME}_${chr_end}_y_prime_repeatmasker.ssv

    echo -e "SW_score\tdivergence_percent\tdeletion_percent\tinsertion_percent\tread_id\tmatch_start_on_read\tmatch_end_on_read\tleftover_on_read\tstrand\ty_prime_id\ty_prime_group\tmatch_start_on_y_prime\tmatch_end_on_y_prime\tleftover_on_y_prime\tmatch_id\tsub_match" \
        > "$out"

    if [[ ! -s "$query.fasta" ]]; then
        echo "    No reads for ${chr_end} — skipping"
        continue
    fi

    RepeatMasker \
        "$query.fasta" \
        -lib "$STRAIN_REF_DIR/repeatmasker_${STRAIN_NUMBER}_all_y_primes.fasta" \
        -s -pa 14 --cutoff 1000 -no_is -norna -gff \
        -dir "$dir_repeatmasker_y"

    grep "Y_Prime" "$dir_repeatmasker_y/${BASE_NAME}_blasted_${ANCHOR_SET}_${chr_end}_anchor_reads.fasta.out" \
        >> "$out" || true    # grep exits 1 when there are no matches
done

python "$SCRIPT_DIR/make_y_prime_repeatmasker_tsv.py" "$BASE_NAME" "$OUTPUT_DIR"
python "$SCRIPT_DIR/get_summary_stats_for_y_prime_repeatmasker.py" "$BASE_NAME" "$ANCHOR_SET" "$OUTPUT_DIR"
python "$SCRIPT_DIR/get_stats_of_recombination.py" "$BASE_NAME" "$OUTPUT_DIR" "$STRAIN_NUMBER"
python "$SCRIPT_DIR/make_pairings_from_y_primes_all_ends.py" "$BASE_NAME" "$ANCHOR_SET" "$OUTPUT_DIR" "$STRAIN_NUMBER"

# -------------------------------------------------------------------------------------
echo "----- Step 8: RepeatMasker for X element ends -----"
# -------------------------------------------------------------------------------------

mkdir -p "$dir_repeatmasker_x"

if [ -n "$(ls -A "$dir_repeatmasker_x")" ]; then
    rm -r "$dir_repeatmasker_x"/*
fi

for pairing_file in "$OUTPUT_DIR"/paired_by_y_prime_reads/*.fasta; do
    pairing=$(basename "$pairing_file" .fasta)
    echo "  Processing $pairing"

    RepeatMasker \
        "$pairing_file" \
        -lib "$STRAIN_REF_DIR/${STRAIN_NUMBER}_x_element_ends_pairings/${STRAIN_NUMBER}_paired_${pairing}.fasta" \
        -s -pa 14 --cutoff 500 -no_is -norna -gff \
        -dir "$dir_repeatmasker_x"

    filtered=$dir_repeatmasker_x/${pairing}_x_element_ends_filtered.out
    grep "x_ends" "$dir_repeatmasker_x/${pairing}.fasta.out" > "$filtered" || true  # grep exits 1 when there are no matches

    out=$dir_repeatmasker_x/${BASE_NAME}_${pairing}_x_element_ends_repeatmasker.ssv
    echo -e "SW_score\tdivergence_percent\tdeletion_percent\tinsertion_percent\tread_id\tmatch_start_on_read\tmatch_end_on_read\tleftover_on_read\tstrand\tx_element_ends\tsection_number\tmatch_start_on_chr_end_section\tmatch_end_on_chr_end_section\tleftover_on_chr_end_section\tmatch_id\tsub_match" \
        > "$out"
    cat "$filtered" >> "$out"
done

python "$SCRIPT_DIR/make_x_element_ends_pairs_repeatmasker_tsv.py" "$BASE_NAME" "$OUTPUT_DIR" "$STRAIN_NUMBER"

# -------------------------------------------------------------------------------------
echo "----- Step 9: RepeatMasker for spacer sequences -----"
# -------------------------------------------------------------------------------------

mkdir -p "$dir_repeatmasker_spacer"

if [ -n "$(ls -A "$dir_repeatmasker_spacer")" ]; then
    rm -r "$dir_repeatmasker_spacer"/*
fi

for pairing_file in "$OUTPUT_DIR"/paired_by_y_prime_reads/*.fasta; do
    pairing=$(basename "$pairing_file" .fasta)
    echo "  Processing $pairing"

    RepeatMasker \
        "$pairing_file" \
        -lib "$STRAIN_REF_DIR/${STRAIN_NUMBER}_spacer_pairings/${STRAIN_NUMBER}_paired_${pairing}.fasta" \
        -s -pa 14 --cutoff 500 -no_is -norna -gff \
        -dir "$dir_repeatmasker_spacer"

    filtered=$dir_repeatmasker_spacer/${pairing}_spacer_filtered.out
    grep "_from_repeat_to_plus_50kb" "$dir_repeatmasker_spacer/${pairing}.fasta.out" > "$filtered" || true  # grep exits 1 when there are no matches
    out=$dir_repeatmasker_spacer/${BASE_NAME}_${pairing}_spacer_repeatmasker.ssv
    echo -e "SW_score\tdivergence_percent\tdeletion_percent\tinsertion_percent\tread_id\tmatch_start_on_read\tmatch_end_on_read\tleftover_on_read\tstrand\tchr_end_tract\tsection_number\tmatch_start_on_chr_end_section\tmatch_end_on_chr_end_section\tleftover_on_chr_end_section\tmatch_id\tsub_match" \
        > "$out"
    cat "$filtered" >> "$out"
done

python "$SCRIPT_DIR/make_spacer_pairs_repeatmasker_tsv.py" "$BASE_NAME" "$OUTPUT_DIR" "$STRAIN_NUMBER"

# -------------------------------------------------------------------------------------
echo "----- Step 10: Get the recombination switch location -----"
# -------------------------------------------------------------------------------------

python "$SCRIPT_DIR/get_recombination_switch_location.py" "$BASE_NAME" "$OUTPUT_DIR" "$STRAIN_NUMBER"

#######################################################################################
echo "===== TeloTracker: $BASE_NAME complete ====="
