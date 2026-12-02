#!/usr/bin/env bash
#SBATCH --partition=spot-compute
#SBATCH --mem=8192

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  mqc.sh PROJECT_DIR

Summarise the four FastQC result directories produced by fqc_trim_fqc.sh:
raw forward, raw reverse, trimmed forward, and trimmed reverse reads.
USAGE
}

[[ $# -eq 1 ]] || { usage; exit 64; }

PROJECT_DIR=$1
QC_ROOT="${PROJECT_DIR}/results/qc"
MULTIQC_MODULE='multiqc/1.12'

[[ -d "$PROJECT_DIR" ]] || { printf 'Project directory not found: %s\n' "$PROJECT_DIR" >&2; exit 66; }
[[ -d "$QC_ROOT" ]] || { printf 'QC directory not found: %s\n' "$QC_ROOT" >&2; exit 66; }

module load "$MULTIQC_MODULE"
cleanup() {
  module unload "$MULTIQC_MODULE" >/dev/null 2>&1 || true
}
trap cleanup EXIT
command -v multiqc >/dev/null 2>&1 || {
  printf 'multiqc is unavailable after loading %s.\n' "$MULTIQC_MODULE" >&2
  exit 69
}

run_multiqc_report() {
  local label=$1
  local input_dir=$2
  local output_file=$3
  local force_output=$4

  [[ -d "$input_dir" ]] || {
    printf 'FastQC input directory not found for %s: %s\n' "$label" "$input_dir" >&2
    return 66
  }
  if ! find "$input_dir" -maxdepth 1 -type f \
      \( -name '*_fastqc.zip' -o -name '*_fastqc.html' \) \
      -print -quit | grep -q .; then
    printf 'No FastQC reports were found for %s in %s.\n' "$label" "$input_dir" >&2
    return 74
  fi

  mkdir -p -- "$(dirname -- "$output_file")"
  local output_name output_dir temporary_name temporary_file
  output_name=$(basename -- "$output_file")
  output_dir=$(dirname -- "$output_file")
  temporary_name=".${output_name}.partial.${SLURM_JOB_ID:-$$}"
  temporary_file="${output_dir}/${temporary_name}"
  rm -f -- "$temporary_file"

  local command=(
    multiqc
    "$input_dir"
    --outdir "$output_dir"
    --filename "$temporary_name"
    --no-data-dir
  )
  [[ "$force_output" == true ]] && command+=(--force)

  printf 'Creating %s report from %s\n' "$label" "$input_dir"
  "${command[@]}"

  [[ -s "$temporary_file" ]] || {
    printf 'MultiQC did not produce a non-empty report for %s: %s\n' "$label" "$temporary_file" >&2
    return 74
  }
  mv -f -- "$temporary_file" "$output_file"
  printf 'Created %s\n' "$output_file"
}

run_multiqc_report \
  'raw forward reads' \
  "${QC_ROOT}/raw/fwd" \
  "${QC_ROOT}/multiqc_raw_fwd.html" \
  false

run_multiqc_report \
  'raw reverse reads' \
  "${QC_ROOT}/raw/rev" \
  "${QC_ROOT}/multiqc_raw_rev.html" \
  false

run_multiqc_report \
  'trimmed forward reads' \
  "${QC_ROOT}/trim/fwd" \
  "${QC_ROOT}/multiqc_trim_fwd.html" \
  true

run_multiqc_report \
  'trimmed reverse reads' \
  "${QC_ROOT}/trim/rev" \
  "${QC_ROOT}/multiqc_trim_rev.html" \
  true

printf 'All four MultiQC summaries completed successfully.\n'
