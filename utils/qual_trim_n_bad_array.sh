#!/usr/bin/env bash

# Experimental Slurm-array wrapper for qual_trim_n_bad.pl.
# Metadata is expected to be comma-delimited with a header; FASTQ paths are
# taken from columns 2 and 3. Array task IDs are one-based.

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  qual_trim_n_bad_array.sh METADATA_FILE OUTPUT_DIR NUM_BAD_BP MIN_COMBINED_LENGTH

Normally submitted as a one-based Slurm array. The companion program
qual_trim_n_bad.pl must be installed beside this wrapper.
USAGE
}

[[ $# -eq 4 ]] || { usage; exit 64; }

METADATA_FILE=$1
OUT_DIR=$2
NUM_BAD_BP=$3
MIN_AMP_LEN=$4
TASK_ID=${SLURM_ARRAY_TASK_ID:-}
SCRIPT_DIR=$(realpath "$(dirname "$(readlink -f "${BASH_SOURCE[0]}")")")
TRIMMER="${SCRIPT_DIR}/qual_trim_n_bad.pl"

[[ -f "$METADATA_FILE" ]] || {
  printf 'Metadata file not found: %s\n' "$METADATA_FILE" >&2
  exit 66
}
[[ -f "$TRIMMER" ]] || {
  printf 'Companion trimmer not found: %s\n' "$TRIMMER" >&2
  exit 66
}
[[ "$TASK_ID" =~ ^[1-9][0-9]*$ ]] || {
  printf 'SLURM_ARRAY_TASK_ID must be a positive integer; received %q.\n' "$TASK_ID" >&2
  exit 65
}
[[ "$NUM_BAD_BP" =~ ^[0-9]+$ ]] || {
  printf 'NUM_BAD_BP must be a non-negative integer; received %q.\n' "$NUM_BAD_BP" >&2
  exit 65
}
[[ "$MIN_AMP_LEN" =~ ^[0-9]+$ ]] || {
  printf 'MIN_COMBINED_LENGTH must be a non-negative integer; received %q.\n' "$MIN_AMP_LEN" >&2
  exit 65
}

mkdir -p -- "$OUT_DIR"

# Select exactly one metadata record without loading every FASTQ path into shell
# arrays. Task 1 maps to the first data row after the header.
metadata_row=$(awk -v target="$((TASK_ID + 1))" 'NR == target {print; exit}' "$METADATA_FILE")
[[ -n "$metadata_row" ]] || {
  printf 'No metadata record exists for Slurm array task %s.\n' "$TASK_ID" >&2
  exit 65
}

IFS=',' read -r sample_id read1_file read2_file _ <<< "$metadata_row"
sample_id=${sample_id%$'\r'}
read1_file=${read1_file%$'\r'}
read2_file=${read2_file%$'\r'}
[[ -n "$read1_file" && -n "$read2_file" ]] || {
  printf 'Metadata task %s does not contain two FASTQ paths.\n' "$TASK_ID" >&2
  exit 65
}
[[ -f "$read1_file" ]] || {
  printf 'Read-1 FASTQ not found for task %s: %s\n' "$TASK_ID" "$read1_file" >&2
  exit 66
}
[[ -f "$read2_file" ]] || {
  printf 'Read-2 FASTQ not found for task %s: %s\n' "$TASK_ID" "$read2_file" >&2
  exit 66
}

printf 'Experimental quality trimming for task %s (%s)\n' "$TASK_ID" "${sample_id:-unnamed sample}"
printf 'Read 1: %s\nRead 2: %s\nNUM_BAD_BP: %s\nMinimum combined length: %s\nOutput: %s\n' \
  "$read1_file" "$read2_file" "$NUM_BAD_BP" "$MIN_AMP_LEN" "$OUT_DIR"

# Invoke through Perl explicitly so execution does not depend on the helper file
# retaining an executable bit or a particular shebang path.
perl "$TRIMMER" \
  "$read1_file" \
  "$read2_file" \
  "$NUM_BAD_BP" \
  "$MIN_AMP_LEN" \
  "$OUT_DIR"

printf 'Experimental quality trimming completed for task %s.\n' "$TASK_ID"
