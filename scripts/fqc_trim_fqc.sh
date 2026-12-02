#!/usr/bin/env bash
#SBATCH --partition=spot-compute
#SBATCH --mem=8192

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  fqc_trim_fqc.sh METADATA QC_OUTDIR TRIM_OUTDIR TRIM_N \
    R1_5P R1_3P R2_5P R2_3P CLIP5_R1 CLIP5_R2

Normally submitted as a one-based Slurm array. Metadata must contain a header;
columns 2 and 3 contain the forward and reverse FASTQ paths.
USAGE
}

[[ $# -eq 10 ]] || { usage; exit 64; }

META_FULLPATH=$1
QC_OUTDIR=$2
TRIM_OUTDIR=$3
TRIM_N=$4
R1_ADAP_PRIM_5P=$5
R1_ADAP_PRIM_3P=$6
R2_ADAP_PRIM_5P=$7
R2_ADAP_PRIM_3P=$8
CLIP5_R1=$9
CLIP5_R2=${10}
TASK_ID=${SLURM_ARRAY_TASK_ID:-}

[[ -f "$META_FULLPATH" ]] || { printf 'Metadata file not found: %s\n' "$META_FULLPATH" >&2; exit 66; }
[[ "$TASK_ID" =~ ^[1-9][0-9]*$ ]] || { printf 'SLURM_ARRAY_TASK_ID must be a positive integer; received %q.\n' "$TASK_ID" >&2; exit 65; }
[[ "$CLIP5_R1" =~ ^-?[0-9]+$ && "$CLIP5_R2" =~ ^-?[0-9]+$ ]] || { printf 'CLIP5_R1 and CLIP5_R2 must be integers.\n' >&2; exit 65; }
case "$TRIM_N" in ''|--trim-n) ;; *) printf 'TRIM_N must be empty or --trim-n; received %q.\n' "$TRIM_N" >&2; exit 65 ;; esac

# Read one CSV row without repeatedly scanning the file. This intentionally
# preserves the established metadata contract: FASTQ paths are columns 2 and 3.
metadata_row=$(awk -v row="$((TASK_ID + 1))" 'NR == row {print; exit}' "$META_FULLPATH")
[[ -n "$metadata_row" ]] || { printf 'No metadata row exists for array task %s.\n' "$TASK_ID" >&2; exit 65; }
IFS=',' read -r _ read1 read2 _ <<< "$metadata_row"
read1=${read1%$'\r'}
read2=${read2%$'\r'}
[[ -f "$read1" ]] || { printf 'Forward FASTQ not found for task %s: %s\n' "$TASK_ID" "$read1" >&2; exit 66; }
[[ -f "$read2" ]] || { printf 'Reverse FASTQ not found for task %s: %s\n' "$TASK_ID" "$read2" >&2; exit 66; }

mkdir -p -- "$TRIM_OUTDIR"
if [[ -n "$QC_OUTDIR" ]]; then
  mkdir -p -- "$QC_OUTDIR/raw/fwd" "$QC_OUTDIR/raw/rev" "$QC_OUTDIR/trim/fwd" "$QC_OUTDIR/trim/rev"
fi

output_fastq_name() {
  local input_name base stem mate=$2
  base=$(basename -- "$input_name")
  case "$base" in
    *.fastq.gz) stem=${base%.fastq.gz} ;;
    *.fq.gz) stem=${base%.fq.gz} ;;
    *) printf 'Unsupported compressed FASTQ suffix: %s\n' "$base" >&2; return 65 ;;
  esac
  # Remove a terminal read marker so output names remain compatible with the
  # original *_val_1.fq.gz / *_val_2.fq.gz convention.
  stem=${stem%_R1}; stem=${stem%_R2}; stem=${stem%_1}; stem=${stem%_2}
  printf '%s_val_%s.fq.gz' "$stem" "$mate"
}
OUT_FQ_R1=$(output_fastq_name "$read1" 1)
OUT_FQ_R2=$(output_fastq_name "$read2" 2)
report_stem=$(basename -- "$read1")
report_stem=${report_stem%.fastq.gz}; report_stem=${report_stem%.fq.gz}; report_stem=${report_stem%_R1}; report_stem=${report_stem%_1}
OUT_RPT="${report_stem}.trimming_report.txt"
output_r1="${TRIM_OUTDIR}/${OUT_FQ_R1}"
output_r2="${TRIM_OUTDIR}/${OUT_FQ_R2}"
report_path="${TRIM_OUTDIR}/${OUT_RPT}"
partial_r1="${output_r1}.partial.${SLURM_JOB_ID:-$$}.${TASK_ID}"
partial_r2="${output_r2}.partial.${SLURM_JOB_ID:-$$}.${TASK_ID}"
partial_report="${report_path}.partial.${SLURM_JOB_ID:-$$}.${TASK_ID}"

printf 'Task %s\nRead 1: %s\nRead 2: %s\nOutput 1: %s\nOutput 2: %s\n' "$TASK_ID" "$read1" "$read2" "$output_r1" "$output_r2"

FASTQC_MODULE='fastqc/0.11.9'
CUTADAPT_MODULE='cutadapt/4.1'
cleanup() {
  rm -f -- "$partial_r1" "$partial_r2" "$partial_report"
  module unload "$FASTQC_MODULE" "$CUTADAPT_MODULE" >/dev/null 2>&1 || true
}
trap cleanup EXIT INT TERM HUP

run_fastqc() {
  local input=$1 output_dir=$2
  fastqc --outdir "$output_dir" "$input"
}

module load "$FASTQC_MODULE"
command -v fastqc >/dev/null 2>&1 || { printf 'fastqc unavailable after loading %s.\n' "$FASTQC_MODULE" >&2; exit 69; }
if [[ -n "$QC_OUTDIR" ]]; then
  run_fastqc "$read1" "$QC_OUTDIR/raw/fwd"
  run_fastqc "$read2" "$QC_OUTDIR/raw/rev"
fi
module unload "$FASTQC_MODULE"

module load "$CUTADAPT_MODULE"
command -v cutadapt >/dev/null 2>&1 || { printf 'cutadapt unavailable after loading %s.\n' "$CUTADAPT_MODULE" >&2; exit 69; }

cutadapt_args=()
[[ "$TRIM_N" == --trim-n ]] && cutadapt_args+=(--trim-n)
if (( CLIP5_R1 == 0 )); then
  printf 'Trimming disabled; copying paired FASTQ files.\n'
  cp -a -- "$read1" "$partial_r1"
  cp -a -- "$read2" "$partial_r2"
  printf 'No trimming was requested.\n' > "$partial_report"
elif (( CLIP5_R1 < 0 )); then
  printf 'Using sequence-based adapter and primer removal.\n'
  [[ -n "$R1_ADAP_PRIM_5P" ]] && cutadapt_args+=(-g "$R1_ADAP_PRIM_5P")
  [[ -n "$R1_ADAP_PRIM_3P" ]] && cutadapt_args+=(-a "$R1_ADAP_PRIM_3P")
  [[ -n "$R2_ADAP_PRIM_5P" ]] && cutadapt_args+=(-G "$R2_ADAP_PRIM_5P")
  [[ -n "$R2_ADAP_PRIM_3P" ]] && cutadapt_args+=(-A "$R2_ADAP_PRIM_3P")
  cutadapt --times 2 --minimum-length 20 -q 0 "${cutadapt_args[@]}" \
    -o "$partial_r1" -p "$partial_r2" "$read1" "$read2" > "$partial_report"
else
  (( CLIP5_R2 >= 0 )) || { printf 'CLIP5_R2 must be non-negative when CLIP5_R1 requests hard clipping.\n' >&2; exit 65; }
  printf 'Hard-clipping %s bases from read 1 and %s bases from read 2.\n' "$CLIP5_R1" "$CLIP5_R2"
  cutadapt -u "$CLIP5_R1" -U "$CLIP5_R2" --minimum-length 20 \
    -o "$partial_r1" -p "$partial_r2" "$read1" "$read2" > "$partial_report"
fi
module unload "$CUTADAPT_MODULE"

[[ -s "$partial_r1" && -s "$partial_r2" ]] || { printf 'Trimming did not produce two non-empty FASTQ outputs.\n' >&2; exit 74; }
# gzip -t validates compressed output without expanding it.
gzip -t "$partial_r1" "$partial_r2"
mv -f -- "$partial_r1" "$output_r1"
mv -f -- "$partial_r2" "$output_r2"
mv -f -- "$partial_report" "$report_path"

module load "$FASTQC_MODULE"
if [[ -n "$QC_OUTDIR" ]]; then
  run_fastqc "$output_r1" "$QC_OUTDIR/trim/fwd"
  run_fastqc "$output_r2" "$QC_OUTDIR/trim/rev"
fi
module unload "$FASTQC_MODULE"
trap - EXIT INT TERM HUP
printf 'QC and trimming completed successfully for task %s.\n' "$TASK_ID"
