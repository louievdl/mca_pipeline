#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  run_fastqc_to_hardtrim_len.sh PIPELINE_SCRIPT_DIR QC_DIRECTORY MIN_QUALITY

Runs fastqc_to_hardtrim_len.R inside the established pipeline container. The R
script must write QC_DIRECTORY/fwd_rev_hardtrim_lens.txt for mca_qc_ppln.sh.
USAGE
}

[[ $# -eq 3 ]] || { usage; exit 64; }

PPLN_SCRIPT_DIR=$1
DEST_DIR=$2
QUAL_MIN=$3
R_SCRIPT="${PPLN_SCRIPT_DIR}/fastqc_to_hardtrim_len.R"
IMAGE_PATH="${PPLN_SCRIPT_DIR}/../../images/louievdl_rstudio_450l.sif"
SINGULARITY_MODULE='singularity/3.8.5'
HOST_NAME=$(hostname)

[[ -d "$PPLN_SCRIPT_DIR" ]] || { printf 'Pipeline script directory not found: %s\n' "$PPLN_SCRIPT_DIR" >&2; exit 66; }
[[ -d "$DEST_DIR" ]] || { printf 'QC directory not found: %s\n' "$DEST_DIR" >&2; exit 66; }
[[ -f "$R_SCRIPT" ]] || { printf 'R helper not found: %s\n' "$R_SCRIPT" >&2; exit 66; }
[[ -f "$IMAGE_PATH" ]] || { printf 'Container image not found: %s\n' "$IMAGE_PATH" >&2; exit 66; }
if ! awk -v x="$QUAL_MIN" 'BEGIN {exit !(x ~ /^[0-9]+([.][0-9]+)?$/ && x >= 0)}'; then
  printf 'MIN_QUALITY must be a non-negative number; received %q.\n' "$QUAL_MIN" >&2
  exit 65
fi

DEST_PARENT=$(realpath "$(dirname -- "$DEST_DIR")")
DEST_DIR=$(realpath "$DEST_DIR")
PPLN_SCRIPT_DIR=$(realpath "$PPLN_SCRIPT_DIR")
R_SCRIPT="${PPLN_SCRIPT_DIR}/fastqc_to_hardtrim_len.R"
IMAGE_PATH=$(realpath "$IMAGE_PATH")
EXPECTED_OUTPUT="${DEST_DIR}/fwd_rev_hardtrim_lens.txt"

printf 'Host: %s\nPipeline scripts: %s\nQC directory: %s\nMinimum quality: %s\nImage: %s\n' \
  "$HOST_NAME" "$PPLN_SCRIPT_DIR" "$DEST_DIR" "$QUAL_MIN" "$IMAGE_PATH"

module load "$SINGULARITY_MODULE"
cleanup() {
  module unload "$SINGULARITY_MODULE" >/dev/null 2>&1 || true
}
trap cleanup EXIT

if command -v singularity >/dev/null 2>&1; then
  CONTAINER_RUNTIME=singularity
elif command -v apptainer >/dev/null 2>&1; then
  CONTAINER_RUNTIME=apptainer
else
  printf 'Neither singularity nor apptainer is available after loading %s.\n' "$SINGULARITY_MODULE" >&2
  exit 69
fi

rm -f -- "${EXPECTED_OUTPUT}.partial"
"$CONTAINER_RUNTIME" exec \
  --no-home \
  --bind "${DEST_PARENT}:${DEST_PARENT}:rw" \
  --bind "${HOME}:${HOME}:rw" \
  --bind /uoa/scratch:/uoa/scratch:rw \
  --bind "${PPLN_SCRIPT_DIR}:${PPLN_SCRIPT_DIR}:ro" \
  "$IMAGE_PATH" \
  Rscript --vanilla "$R_SCRIPT" "$DEST_DIR" "$QUAL_MIN" "$PPLN_SCRIPT_DIR"

[[ -s "$EXPECTED_OUTPUT" ]] || {
  printf 'The truncation estimator did not create a non-empty output: %s\n' "$EXPECTED_OUTPUT" >&2
  exit 74
}
read -r forward_length reverse_length extra < "$EXPECTED_OUTPUT"
if [[ ! "$forward_length" =~ ^[0-9]+$ || ! "$reverse_length" =~ ^[0-9]+$ || -n "${extra:-}" ]]; then
  printf 'Expected exactly two non-negative integer lengths in %s.\n' "$EXPECTED_OUTPUT" >&2
  exit 74
fi

printf 'Recommended truncation lengths: read 1 = %s, read 2 = %s\n' \
  "$forward_length" "$reverse_length"
