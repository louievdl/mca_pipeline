#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  mca_qc_ppln.sh FASTQ_DIRECTORY [QC_OUTPUT_DIRECTORY] [TRIM_OUTPUT_DIRECTORY]

The FASTQ directory may be a BaseSpace QC directory containing a merged/
subdirectory, or the merged directory itself. Optional output arguments are
accepted for compatibility; the pipeline writes to directories adjacent to the
resolved FASTQ directory.
USAGE
}

(( $# >= 1 && $# <= 3 )) || { usage; exit 64; }

RUN_DIR=$(pwd -P)
PPLN_SCRIPT_DIR=$(realpath "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")")
PPLN_PARENT_DIR=$(realpath "${PPLN_SCRIPT_DIR}/../..")
IMAGE_PATH="${PPLN_PARENT_DIR}/images/louievdl_rstudio_450l.sif"
R_LIBPATHS="${PPLN_PARENT_DIR}/R4.5s"
FASTQS_GIVEN_PATH=$1
QC_OUTDIR_ARG=${2:-}
TRIM_OUTDIR_ARG=${3:-}

resolve_path() {
  local value=$1
  value=${value/#\~/$HOME}
  if [[ "$value" = /* ]]; then printf '%s' "$value"; else printf '%s/%s' "$RUN_DIR" "$value"; fi
}
FASTQS_FULL_PATH=$(resolve_path "$FASTQS_GIVEN_PATH")
[[ -d "$FASTQS_FULL_PATH" ]] || { printf 'FASTQ directory not found: %s\n' "$FASTQS_FULL_PATH" >&2; exit 66; }
FASTQS_FULL_PATH=$(realpath "$FASTQS_FULL_PATH")
if [[ "$(basename -- "$FASTQS_FULL_PATH")" != merged && -d "${FASTQS_FULL_PATH}/merged" ]]; then
  FASTQS_FULL_PATH=$(realpath "${FASTQS_FULL_PATH}/merged")
fi

mapfile -d '' -t forward_reads < <(find "$FASTQS_FULL_PATH" -maxdepth 1 -type f -name '*_R1.f*q.gz' -print0 | sort -z)
num_samples=${#forward_reads[@]}
(( num_samples > 0 )) || { printf 'No forward FASTQ files matching *_R1.f*q.gz were found in %s.\n' "$FASTQS_FULL_PATH" >&2; exit 66; }

DEST_DIR=$(realpath -m "${FASTQS_FULL_PATH}/../auto_qc")
TRIM_OUTDIR=$(realpath -m "${FASTQS_FULL_PATH}/../data/trimmed")
[[ -z "$QC_OUTDIR_ARG" ]] || printf 'Note: compatibility QC output argument ignored; using %s.\n' "$DEST_DIR"
[[ -z "$TRIM_OUTDIR_ARG" ]] || printf 'Note: compatibility trim output argument ignored; using %s.\n' "$TRIM_OUTDIR"
mkdir -p -- \
  "$DEST_DIR/raw/fwd" "$DEST_DIR/raw/rev" \
  "$DEST_DIR/trim/fwd" "$DEST_DIR/trim/rev" \
  "$DEST_DIR/dada2" "$TRIM_OUTDIR"

for required_path in "$IMAGE_PATH" "$R_LIBPATHS"; do
  [[ -e "$required_path" ]] || { printf 'Pipeline resource not found: %s\n' "$required_path" >&2; exit 66; }
done
required_scripts=(
  "${PPLN_PARENT_DIR}/fastq_dir_to_samplesheet.py"
  "${PPLN_SCRIPT_DIR}/primer_ask.sh"
  "${PPLN_SCRIPT_DIR}/fqc_trim_fqc.sh"
  "${PPLN_SCRIPT_DIR}/run_fastqc_to_hardtrim_len.sh"
  "${PPLN_SCRIPT_DIR}/dada2_analysis.sh"
)
for script_path in "${required_scripts[@]}"; do
  [[ -f "$script_path" ]] || { printf 'Required helper not found: %s\n' "$script_path" >&2; exit 66; }
done
command -v sbatch >/dev/null 2>&1 || { printf 'sbatch is unavailable.\n' >&2; exit 69; }

META_FULL_PATH="${FASTQS_FULL_PATH}/metadata.csv"
python3 "${PPLN_PARENT_DIR}/fastq_dir_to_samplesheet.py" \
  -r1 '_R1.fq.gz' -r2 '_R2.fq.gz' \
  "$FASTQS_FULL_PATH" "$META_FULL_PATH"
[[ -s "$META_FULL_PATH" ]] || { printf 'Sample-sheet generation failed: %s\n' "$META_FULL_PATH" >&2; exit 74; }

# primer_ask.sh supplies TRIM_N, CLIP5_R1/2, and the four Cutadapt sequence
# variables used by the established fqc_trim_fqc.sh interface.
# shellcheck source=/dev/null
source "${PPLN_SCRIPT_DIR}/primer_ask.sh"
required_primer_vars=(TRIM_N CLIP5_R1 CLIP5_R2 R1_ADAP_PRIM_5P R1_ADAP_PRIM_3P R2_ADAP_PRIM_5P R2_ADAP_PRIM_3P)
missing_primer_vars=()
for key in "${required_primer_vars[@]}"; do [[ -v "$key" ]] || missing_primer_vars+=("$key"); done
(( ${#missing_primer_vars[@]} == 0 )) || { printf 'primer_ask.sh did not define: %s\n' "${missing_primer_vars[*]}" >&2; exit 65; }

printf 'FASTQ directory: %s\nSamples: %s\nQC output: %s\nTrimmed reads: %s\n' \
  "$FASTQS_FULL_PATH" "$num_samples" "$DEST_DIR" "$TRIM_OUTDIR"

FQC_TRIM_FQC_PID=$(sbatch --parsable --array="1-${num_samples}%20" \
  "${PPLN_SCRIPT_DIR}/fqc_trim_fqc.sh" \
  "$META_FULL_PATH" "$DEST_DIR" "$TRIM_OUTDIR" "$TRIM_N" \
  "$R1_ADAP_PRIM_5P" "$R1_ADAP_PRIM_3P" \
  "$R2_ADAP_PRIM_5P" "$R2_ADAP_PRIM_3P" "$CLIP5_R1" "$CLIP5_R2")
FQC_JOB=${FQC_TRIM_FQC_PID%%;*}

HARDTRIM_LENS_PID=$(sbatch --parsable \
  --dependency="afterok:${FQC_JOB}" \
  --partition=spot-compute --cpus-per-task=1 --mem=5G \
  "${PPLN_SCRIPT_DIR}/run_fastqc_to_hardtrim_len.sh" \
  "$PPLN_SCRIPT_DIR" "$DEST_DIR" 30)
HARDTRIM_JOB=${HARDTRIM_LENS_PID%%;*}

# The downstream DADA2 submission needs the inferred lengths as positional
# arguments. Wait for the specific Slurm job rather than polling indefinitely.
if command -v squeue >/dev/null 2>&1; then
  while squeue -h -j "$HARDTRIM_JOB" 2>/dev/null | grep -q .; do sleep 20; done
fi
hardtrim_file="${DEST_DIR}/fwd_rev_hardtrim_lens.txt"
[[ -s "$hardtrim_file" ]] || { printf 'Truncation-length job did not create %s. Check Slurm job %s.\n' "$hardtrim_file" "$HARDTRIM_JOB" >&2; exit 74; }
read -r READ1_TRUNC_LEN READ2_TRUNC_LEN extra < "$hardtrim_file"
[[ "$READ1_TRUNC_LEN" =~ ^[0-9]+$ && "$READ2_TRUNC_LEN" =~ ^[0-9]+$ && -z "${extra:-}" ]] || {
  printf 'Expected two integer truncation lengths in %s.\n' "$hardtrim_file" >&2; exit 65;
}

gecos=$(getent passwd "$(whoami)" | cut -d : -f 5 || true)
if [[ -n "$gecos" ]]; then
  IFS=', ' read -r account surname given _ <<< "$gecos"
  if [[ -n "${given:-}" && -n "${surname:-}" && -n "${account:-}" ]]; then
    proj_author="${given} ${surname} (${account}@abdn.ac.uk)"
  else proj_author=$gecos; fi
else proj_author=${USER:-Unknown user}; fi

DATA_TO_ANALYSE='trimmed'
if (( CLIP5_R1 == 0 )); then
  trim_stmt='No primer trimming was done.'
elif (( CLIP5_R1 > 0 )); then
  trim_stmt="Before initial amplicon analysis, cutadapt hard-trimmed read 1 and read 2 by ${CLIP5_R1} and ${CLIP5_R2} bases from their 5-prime ends."
else
  trim_stmt='Before initial amplicon analysis, cutadapt removed the configured adapter and primer sequences'
  [[ -n "$TRIM_N" ]] && trim_stmt+=' and terminal ambiguous bases'
  trim_stmt+='.'
fi
trim_stmt+='<br><br>'

TRUNC_Q_READ1=2
TRUNC_Q_READ2=2
MAX_EXP_ERRORS_PER_READ1=2
MAX_EXP_ERRORS_PER_READ2=2
MIN_AMPLICON_LENGTH=100
MAX_AMPLICON_LENGTH=600
POS_CONTROL_NAME=''
GENUS_DB=''
SPECIES_DB=''
TAXON_LEVELS='Kingdom,Phylum,Class,Order,Family,Genus,Species'
dada_threads=6
dada_mem_mb=$(awk -v n="$num_samples" -v t="$dada_threads" 'BEGIN {printf "%d", (3000 + 50*n + 2000*(n^0.7)*(t^0.5))/2}')
AMPLICON_OUT="${DEST_DIR}/dada2/dada2_analysis.html"

if [[ -s "$AMPLICON_OUT" ]]; then
  AMPLICON_PID='existing-output'
else
  AMPLICON_PID=$(sbatch --parsable \
    --dependency="afterok:${HARDTRIM_JOB}" \
    --partition=spot-compute --cpus-per-task="$dada_threads" --mem="$dada_mem_mb" \
    "${PPLN_SCRIPT_DIR}/dada2_analysis.sh" \
    "$AMPLICON_OUT" "$proj_author" "$dada_threads" "$trim_stmt" \
    "$META_FULL_PATH" "$DATA_TO_ANALYSE" \
    "$READ1_TRUNC_LEN" "$READ2_TRUNC_LEN" \
    "$TRUNC_Q_READ1" "$TRUNC_Q_READ2" \
    "$MAX_EXP_ERRORS_PER_READ1" "$MAX_EXP_ERRORS_PER_READ2" \
    "$MIN_AMPLICON_LENGTH" "$MAX_AMPLICON_LENGTH" \
    "$POS_CONTROL_NAME" "$GENUS_DB" "$SPECIES_DB" "$TAXON_LEVELS" \
    "$PPLN_SCRIPT_DIR")
fi

printf 'Submitted/status summary:\n  trim/FastQC array: %s\n  truncation estimator: %s\n  DADA2: %s\n' \
  "$FQC_TRIM_FQC_PID" "$HARDTRIM_LENS_PID" "$AMPLICON_PID"
