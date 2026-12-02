#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  dada2_analysis.sh OUTPUT_HTML AUTHOR THREADS TRIM_STATEMENT METADATA \
    DATA_TO_ANALYSE R1_TRUNC_LEN R2_TRUNC_LEN R1_TRUNC_Q R2_TRUNC_Q \
    R1_MAX_EE R2_MAX_EE MIN_AMPLICON MAX_AMPLICON POS_CONTROL \
    GENUS_DB SPECIES_DB TAXON_LEVELS RMD_DIR
USAGE
}

[[ $# -eq 19 ]] || { usage; exit 64; }

OUTPUT=$1
OUT_DIR=$(dirname -- "$OUTPUT")
PROJ_PATH=$(dirname -- "$(dirname -- "$OUT_DIR")")
PROJ_AUTHOR=$2
DADA_THREADS=$3
TRIM_STATEMENT=$4
METADATA_FILE=$5
DATA_TO_ANALYSE=$6
READ1_TRUNC_LEN=$7
READ2_TRUNC_LEN=$8
TRUNC_Q_READ1=$9
TRUNC_Q_READ2=${10}
MAX_EE_READ1=${11}
MAX_EE_READ2=${12}
MIN_AMPLICON_LENGTH=${13}
MAX_AMPLICON_LENGTH=${14}
POS_CONTROL_NAME=${15}
GENUS_DB=${16}
SPECIES_DB=${17}
TAXON_LEVELS=${18}
RMD_DIR=${19}
RMD_FILE="${RMD_DIR}/dada2_analysis.Rmd"

validate_number() {
  local value=$1 name=$2
  if ! awk -v x="$value" 'BEGIN { exit !(x ~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/) }'; then
    printf '%s must be numeric; received %q.\n' "$name" "$value" >&2
    exit 65
  fi
}
validate_nonnegative_integer() {
  [[ "$1" =~ ^[0-9]+$ ]] || { printf '%s must be a non-negative integer; received %q.\n' "$2" "$1" >&2; exit 65; }
}
validate_positive_integer() {
  [[ "$1" =~ ^[1-9][0-9]*$ ]] || { printf '%s must be a positive integer; received %q.\n' "$2" "$1" >&2; exit 65; }
}

validate_positive_integer "$DADA_THREADS" THREADS
validate_nonnegative_integer "$READ1_TRUNC_LEN" R1_TRUNC_LEN
validate_nonnegative_integer "$READ2_TRUNC_LEN" R2_TRUNC_LEN
validate_nonnegative_integer "$TRUNC_Q_READ1" R1_TRUNC_Q
validate_nonnegative_integer "$TRUNC_Q_READ2" R2_TRUNC_Q
validate_number "$MAX_EE_READ1" R1_MAX_EE
validate_number "$MAX_EE_READ2" R2_MAX_EE
validate_nonnegative_integer "$MIN_AMPLICON_LENGTH" MIN_AMPLICON
validate_nonnegative_integer "$MAX_AMPLICON_LENGTH" MAX_AMPLICON
(( MIN_AMPLICON_LENGTH <= MAX_AMPLICON_LENGTH )) || { printf 'MIN_AMPLICON must not exceed MAX_AMPLICON.\n' >&2; exit 65; }
case "$DATA_TO_ANALYSE" in raw|pretrimmed|trimmed|none) ;; *) printf 'DATA_TO_ANALYSE must be raw, pretrimmed, trimmed, or none; received %q.\n' "$DATA_TO_ANALYSE" >&2; exit 65 ;; esac

for required_path in "$METADATA_FILE" "$GENUS_DB" "$RMD_FILE" "$PROJ_PATH"; do
  [[ -e "$required_path" ]] || { printf 'Required path does not exist: %s\n' "$required_path" >&2; exit 66; }
done
[[ -z "$SPECIES_DB" || -f "$SPECIES_DB" ]] || { printf 'Species database not found: %s\n' "$SPECIES_DB" >&2; exit 66; }
mkdir -p -- "$OUT_DIR" "${OUT_DIR}/site_libs"

# Preserve the original container resources used by this stage.
SINGULARITY_MODULE='singularity/4.1.0'
IMAGE_PATH='/uoa/scratch/shared/cgebm/cgebm_pipelines/louievdl_rstudio_450l.sif'
R_LIBPATHS='/uoa/scratch/shared/cgebm/cgebm_pipelines/R4.5s'
for resource in "$IMAGE_PATH" "$R_LIBPATHS"; do
  [[ -e "$resource" ]] || { printf 'Container resource not found: %s\n' "$resource" >&2; exit 66; }
done

export OMP_NUM_THREADS=$DADA_THREADS OPENBLAS_NUM_THREADS=$DADA_THREADS MKL_NUM_THREADS=$DADA_THREADS VECLIB_MAXIMUM_THREADS=$DADA_THREADS NUMEXPR_NUM_THREADS=$DADA_THREADS

module load "$SINGULARITY_MODULE"
cleanup() { module unload "$SINGULARITY_MODULE" >/dev/null 2>&1 || true; }
trap cleanup EXIT
if command -v singularity >/dev/null 2>&1; then CONTAINER_RUNTIME=singularity
elif command -v apptainer >/dev/null 2>&1; then CONTAINER_RUNTIME=apptainer
else printf 'Neither singularity nor apptainer is available after loading %s.\n' "$SINGULARITY_MODULE" >&2; exit 69
fi

printf 'Host: %s\nOutput: %s\nProject: %s\nMetadata: %s\nData source: %s\nThreads: %s\n' \
  "$(hostname)" "$OUTPUT" "$PROJ_PATH" "$METADATA_FILE" "$DATA_TO_ANALYSE" "$DADA_THREADS"

"$CONTAINER_RUNTIME" exec \
  --bind "${HOME}:${HOME}:rw" \
  --bind "$(pwd -P):$(pwd -P):rw" \
  --bind /run:/run \
  --bind /uoa/scratch:/uoa/scratch:rw \
  --bind /tmp:/tmp:rw \
  --pwd "$(pwd -P)" \
  --home "$HOME" \
  "$IMAGE_PATH" \
  Rscript --vanilla - \
    "$OUTPUT" "$PROJ_AUTHOR" "$DADA_THREADS" "$TRIM_STATEMENT" "$METADATA_FILE" \
    "$DATA_TO_ANALYSE" "$READ1_TRUNC_LEN" "$READ2_TRUNC_LEN" "$TRUNC_Q_READ1" \
    "$TRUNC_Q_READ2" "$MAX_EE_READ1" "$MAX_EE_READ2" "$MIN_AMPLICON_LENGTH" \
    "$MAX_AMPLICON_LENGTH" "$POS_CONTROL_NAME" "$GENUS_DB" "$SPECIES_DB" \
    "$TAXON_LEVELS" "$RMD_DIR" "$PROJ_PATH" "$R_LIBPATHS" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 21L) stop("Internal error: expected 21 arguments, received ", length(args), call. = FALSE)

parse_number <- function(value, name) {
  result <- suppressWarnings(as.numeric(value))
  if (length(result) != 1L || !is.finite(result)) stop(name, " must be finite numeric; received '", value, "'.", call. = FALSE)
  result
}
parse_integer <- function(value, name, minimum = 0L) {
  result <- suppressWarnings(as.integer(value))
  if (length(result) != 1L || is.na(result) || result < minimum) stop(name, " must be an integer >= ", minimum, "; received '", value, "'.", call. = FALSE)
  result
}

output_file <- args[[1]]
rmd_dir <- args[[19]]
project_path <- args[[20]]
library_path <- args[[21]]
if (nzchar(library_path)) .libPaths(c(library_path, .libPaths()))

render_params <- list(
  threads = parse_integer(args[[3]], "threads", 1L),
  proj_author = args[[2]],
  proj_path = project_path,
  trim_stmt = args[[4]],
  metadata_file = args[[5]],
  data_to_analyse = args[[6]],
  read1_trunc_len = parse_integer(args[[7]], "read1_trunc_len"),
  read2_trunc_len = parse_integer(args[[8]], "read2_trunc_len"),
  trunc_q_read1 = parse_integer(args[[9]], "trunc_q_read1"),
  trunc_q_read2 = parse_integer(args[[10]], "trunc_q_read2"),
  max_exp_errors_per_read1 = parse_number(args[[11]], "max_exp_errors_per_read1"),
  max_exp_errors_per_read2 = parse_number(args[[12]], "max_exp_errors_per_read2"),
  min_amplicon_length = parse_integer(args[[13]], "min_amplicon_length"),
  max_amplicon_length = parse_integer(args[[14]], "max_amplicon_length"),
  pos_control_name = args[[15]],
  genus_db = args[[16]],
  species_db = args[[17]],
  taxon_levels = args[[18]]
)

cat("R library paths:\n"); print(.libPaths())
cat("DADA2 render parameters:\n"); print(render_params)
rmarkdown::render(
  input = file.path(rmd_dir, "dada2_analysis.Rmd"),
  run_pandoc = TRUE,
  clean = TRUE,
  output_file = basename(output_file),
  output_dir = dirname(output_file),
  output_options = list(lib_dir = file.path(dirname(output_file), "site_libs")),
  intermediates_dir = dirname(output_file),
  params = render_params,
  envir = new.env(parent = globalenv())
)
print(sessionInfo())
RSCRIPT

[[ -s "$OUTPUT" ]] || { printf 'DADA2 render completed without creating a non-empty output: %s\n' "$OUTPUT" >&2; exit 74; }
printf 'DADA2 report completed successfully: %s\n' "$OUTPUT"
