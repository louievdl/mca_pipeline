#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  mca_ppln.sh CONFIG_FILE

Run from the project launch directory. CONFIG_FILE is a Bash configuration file;
relative paths in it are interpreted relative to the launch directory.
USAGE
}

[[ $# -eq 1 ]] || { usage; exit 64; }

RUN_DIR=$(pwd -P)
PPLN_SCRIPT_DIR=$(realpath "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")")
PPLN_PARENT_DIR=$(realpath "${PPLN_SCRIPT_DIR}/../..")
IMAGE_PATH="${PPLN_PARENT_DIR}/images/louievdl_rstudio_450l.sif"
R_LIBPATHS="${PPLN_PARENT_DIR}/R4.5s"
CONFIG_GIVEN_PATH=$1

[[ -f "$CONFIG_GIVEN_PATH" ]] || { printf 'Configuration file not found: %s\n' "$CONFIG_GIVEN_PATH" >&2; exit 66; }
CONFIG_FULL_PATH=$(realpath "$CONFIG_GIVEN_PATH")
# shellcheck source=/dev/null
source "$CONFIG_FULL_PATH"

required_config=(
  PROJECT_DIR ANALYSIS_SUFFIX METADATA_PATH ADAPTER_R1 ADAPTER_R2 PRIMER_R1
  PRIMER_R2 TRIM_N CLIP5_R1 CLIP5_R2 DATA_TO_ANALYSE READ1_TRUNC_LEN
  READ2_TRUNC_LEN TRUNC_Q_READ1 TRUNC_Q_READ2 MAX_EXP_ERRORS_PER_READ1
  MAX_EXP_ERRORS_PER_READ2 MIN_AMPLICON_LENGTH MAX_AMPLICON_LENGTH
  POS_CONTROL_NAME GENUS_DB SPECIES_DB TAXON_LEVELS VAR1 VAR2 VARSUBJ
  VARBIOLREP SAMPLE_REMOVE ASV_MIN_DEPTH ASV_MIN_FRAC_SAMPLES SUBJ_THRESH
  CLEAN_SAMPLE_MINCOUNT TOP_N_GENERA FDR_THRESH TAXON_FILTER_STRING
  ALPHA_DIV_MEASURES PLOT_OUTLIER_CORR DO_DIFF_ABUND
)
missing_config=()
for key in "${required_config[@]}"; do [[ -v "$key" ]] || missing_config+=("$key"); done
(( ${#missing_config[@]} == 0 )) || { printf 'Missing configuration variables: %s\n' "${missing_config[*]}" >&2; exit 65; }

resolve_config_path() {
  local value=$1
  value=${value/#\~/$HOME}
  if [[ "$value" = /* ]]; then printf '%s' "$value"; else printf '%s/%s' "$RUN_DIR" "$value"; fi
}

OUT_FULL_PATH=$(resolve_config_path "$PROJECT_DIR")
METADATA_PATH=$(resolve_config_path "$METADATA_PATH")
[[ -f "$METADATA_PATH" ]] || { printf 'Metadata file not found: %s\n' "$METADATA_PATH" >&2; exit 66; }
META_FULL_PATH=$(realpath "$METADATA_PATH")
mkdir -p -- "$OUT_FULL_PATH"
OUT_FULL_PATH=$(realpath "$OUT_FULL_PATH")

for resource in "$IMAGE_PATH" "$R_LIBPATHS"; do
  [[ -e "$resource" ]] || { printf 'Pipeline resource not found: %s\n' "$resource" >&2; exit 66; }
done
for script in fqc_trim_fqc.sh mqc.sh dada2_analysis.sh diversity_diffabund.sh; do
  [[ -f "${PPLN_SCRIPT_DIR}/${script}" ]] || { printf 'Pipeline helper not found: %s\n' "${PPLN_SCRIPT_DIR}/${script}" >&2; exit 66; }
done
command -v sbatch >/dev/null 2>&1 || { printf 'sbatch is unavailable.\n' >&2; exit 69; }

result_dirs=(
  "${OUT_FULL_PATH}/results/qc/raw/fwd"
  "${OUT_FULL_PATH}/results/qc/raw/rev"
  "${OUT_FULL_PATH}/results/qc/trim/fwd"
  "${OUT_FULL_PATH}/results/qc/trim/rev"
  "${OUT_FULL_PATH}/results/dada2"
  "${OUT_FULL_PATH}/results/diversity_diffabund${ANALYSIS_SUFFIX}"
  "${OUT_FULL_PATH}/data/trimmed"
  "${OUT_FULL_PATH}/data/metadata"
)
mkdir -p -- "${result_dirs[@]}"

metadata_base=$(basename "$META_FULL_PATH")
metadata_stem=${metadata_base%.*}
metadata_ext=${metadata_base##*.}
[[ "$metadata_base" == *.* ]] || metadata_ext=csv
META_DEST_FNAME="${metadata_stem}${ANALYSIS_SUFFIX}.${metadata_ext}"
config_base=$(basename "$CONFIG_FULL_PATH")
CONF_DEST_FNAME="${config_base%.sh}${ANALYSIS_SUFFIX}.sh"
cp -a -- "$META_FULL_PATH" "${OUT_FULL_PATH}/results/${META_DEST_FNAME}"
cp -a -- "$CONFIG_FULL_PATH" "${OUT_FULL_PATH}/results/${CONF_DEST_FNAME}"
cp -a -- "$META_FULL_PATH" "${OUT_FULL_PATH}/data/metadata/$(basename "$META_FULL_PATH")"

# Count non-empty data rows after the first row. The stage script is responsible
# for any deeper metadata validation.
num_samples=$(awk 'NR > 1 && NF {n++} END {print n+0}' "$META_FULL_PATH")
(( num_samples > 0 )) || { printf 'Metadata contains no sample rows: %s\n' "$META_FULL_PATH" >&2; exit 65; }

reverse_complement() {
  printf '%s' "$1" | tr 'ACTGYRKMBVHDactgyrkmbvhd' 'TGACRYMKVBDHtgacrymkvbdh' | rev
}
R1_ADAP_PRIM_5P="${ADAPTER_R1}${PRIMER_R1}"
R2_ADAP_PRIM_5P="${ADAPTER_R2}${PRIMER_R2}"
R1_ADAP_PRIM_3P=$(reverse_complement "$R2_ADAP_PRIM_5P")
R2_ADAP_PRIM_3P=$(reverse_complement "$R1_ADAP_PRIM_5P")

gecos=$(getent passwd "$(whoami)" | cut -d : -f 5 || true)
if [[ -n "$gecos" ]]; then
  IFS=', ' read -r account surname given _ <<< "$gecos"
  if [[ -n "${given:-}" && -n "${surname:-}" && -n "${account:-}" ]]; then
    proj_author="${given} ${surname} (${account}@abdn.ac.uk)"
  else
    proj_author=$gecos
  fi
else
  proj_author=${USER:-Unknown user}
fi

trim_stmt=''
if [[ "$DATA_TO_ANALYSE" == trimmed ]]; then
  if (( CLIP5_R1 == 0 )); then
    trim_stmt='No primer trimming was done.'
  elif (( CLIP5_R1 > 0 )); then
    trim_stmt="Before amplicon analysis, cutadapt hard-trimmed read 1 and read 2 by ${CLIP5_R1} and ${CLIP5_R2} bases from their 5-prime ends."
  else
    trim_stmt='Before amplicon analysis, cutadapt removed configured Illumina adapter sequences'
    [[ -n "$PRIMER_R1" && -n "$PRIMER_R2" ]] && trim_stmt+=" and primers (read 1: ${PRIMER_R1}; read 2: ${PRIMER_R2})"
    [[ -n "$TRIM_N" ]] && trim_stmt+=' and terminal ambiguous bases'
    trim_stmt+='.'
  fi
fi
trim_stmt+='<br><br>'

printf 'Project root: %s\nMetadata: %s\nSamples: %s\nPipeline scripts: %s\n' "$OUT_FULL_PATH" "$META_FULL_PATH" "$num_samples" "$PPLN_SCRIPT_DIR"

MULTIQC_PID=''
trim_qc_report="${OUT_FULL_PATH}/results/qc/multiqc_trim_rev.html"
if [[ ! -f "$trim_qc_report" ]]; then
  FQC_TRIM_FQC_PID=$(sbatch --parsable --array="1-${num_samples}%20" \
    "${PPLN_SCRIPT_DIR}/fqc_trim_fqc.sh" \
    "$META_FULL_PATH" "${OUT_FULL_PATH}/results/qc" "${OUT_FULL_PATH}/data/trimmed" \
    "$TRIM_N" "$R1_ADAP_PRIM_5P" "$R1_ADAP_PRIM_3P" \
    "$R2_ADAP_PRIM_5P" "$R2_ADAP_PRIM_3P" "$CLIP5_R1" "$CLIP5_R2")
  MULTIQC_PID=$(sbatch --parsable --dependency="afterok:${FQC_TRIM_FQC_PID%%;*}" \
    "${PPLN_SCRIPT_DIR}/mqc.sh" "$OUT_FULL_PATH")
  MULTIQC_DEP=(--dependency="afterok:${MULTIQC_PID%%;*}")
else
  MULTIQC_DEP=()
fi

# Preserve the established empirical memory request, but calculate it without an
# external Perl process.
dada_threads=6
dada_mem_mb=$(awk -v n="$num_samples" -v t="$dada_threads" 'BEGIN {printf "%d", 3000 + 50*n + 2000*(n^0.7)*(t^0.5)}')
AMPLICON_OUT="${OUT_FULL_PATH}/results/dada2/dada2_analysis.html"
if [[ ! -f "$AMPLICON_OUT" ]]; then
  AMPLICON_PID=$(sbatch "${MULTIQC_DEP[@]}" --parsable \
    --partition=uoa-compute-priority --cpus-per-task="$dada_threads" --mem="$dada_mem_mb" \
    "${PPLN_SCRIPT_DIR}/dada2_analysis.sh" "$AMPLICON_OUT" "$proj_author" \
    "$dada_threads" "$trim_stmt" "$META_FULL_PATH" "$DATA_TO_ANALYSE" \
    "$READ1_TRUNC_LEN" "$READ2_TRUNC_LEN" "$TRUNC_Q_READ1" "$TRUNC_Q_READ2" \
    "$MAX_EXP_ERRORS_PER_READ1" "$MAX_EXP_ERRORS_PER_READ2" \
    "$MIN_AMPLICON_LENGTH" "$MAX_AMPLICON_LENGTH" "$POS_CONTROL_NAME" \
    "$GENUS_DB" "$SPECIES_DB" "$TAXON_LEVELS" "$PPLN_SCRIPT_DIR")
  AMPLICON_DEP=(--dependency="afterok:${AMPLICON_PID%%;*}")
else
  AMPLICON_PID='existing-output'
  AMPLICON_DEP=()
fi

DIV_DA_OUT="${OUT_FULL_PATH}/results/diversity_diffabund${ANALYSIS_SUFFIX}/diversity_diffabund.html"
if [[ ! -f "$DIV_DA_OUT" ]]; then
  DIV_DA_PID=$(sbatch "${AMPLICON_DEP[@]}" --parsable \
    --partition=uoa-compute-priority --mem=16G \
    "${PPLN_SCRIPT_DIR}/diversity_diffabund.sh" "$DIV_DA_OUT" "$proj_author" 1 \
    "$ANALYSIS_SUFFIX" "$META_FULL_PATH" "$VAR1" "$VAR2" "$VARSUBJ" \
    "$VARBIOLREP" "$SAMPLE_REMOVE" "$ASV_MIN_DEPTH" "$ASV_MIN_FRAC_SAMPLES" \
    "$SUBJ_THRESH" "$CLEAN_SAMPLE_MINCOUNT" "$TOP_N_GENERA" "$FDR_THRESH" \
    "$TAXON_FILTER_STRING" "$TAXON_LEVELS" "$ALPHA_DIV_MEASURES" \
    "$PLOT_OUTLIER_CORR" "$DO_DIFF_ABUND" "$PPLN_SCRIPT_DIR")
else
  DIV_DA_PID='existing-output'
fi

printf 'Submitted/status summary:\n  trimming QC: %s\n  MultiQC: %s\n  DADA2: %s\n  diversity/differential abundance: %s\n' \
  "${FQC_TRIM_FQC_PID:-existing-output}" "${MULTIQC_PID:-existing-output}" \
  "$AMPLICON_PID" "$DIV_DA_PID"
