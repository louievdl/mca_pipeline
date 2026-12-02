#!/usr/bin/env bash

set -euo pipefail

usage() {
  cat >&2 <<'USAGE'
Usage:
  diversity_diffabund.sh OUTPUT_HTML AUTHOR THREADS ANALYSIS_SUFFIX METADATA \
    VAR1_SPEC VAR2_SPEC SUBJECT_VAR BIOLREP_VAR SAMPLE_REMOVE ASV_MIN_DEPTH \
    ASV_MIN_FRAC SUBJECT_THRESHOLD SAMPLE_MINCOUNT TOP_N_GENERA FDR \
    TAXON_FILTERS TAXON_LEVELS ALPHA_MEASURES PLOT_OUTLIER_CORR \
    DO_DIFF_ABUND RMD_DIR
USAGE
}

[[ $# -eq 22 ]] || { usage; exit 64; }

OUTPUT=$1
OUT_DIR=$(dirname -- "$OUTPUT")
PROJ_PATH=$(dirname -- "$(dirname -- "$OUT_DIR")")
PROJ_AUTHOR=$2
THREADS=$3
ANALYSIS_SUFFIX=$4
METADATA_FILE=$5
VAR1_SPEC=$6
VAR2_SPEC=$7
VARSUBJ=$8
VARBIOLREP=$9
SAMPLE_REMOVE=${10}
ASV_MIN_DEPTH=${11}
ASV_MIN_FRAC=${12}
SUBJ_THRESHOLD=${13}
CLEAN_SAMPLE_MINCOUNT=${14}
TOP_N_GENERA=${15}
FDR_THRESHOLD=${16}
TAXON_FILTERS=${17}
TAXON_LEVELS=${18}
ALPHA_MEASURES=${19}
PLOT_OUTLIER_CORR=${20}
DO_DIFF_ABUND=${21}
RMD_DIR=${22}
RMD_FILE="${RMD_DIR}/diversity_diffabund.Rmd"

validate_number() {
  local value=$1 name=$2
  if ! awk -v x="$value" 'BEGIN { exit !(x ~ /^[-+]?[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/) }'; then
    printf '%s must be numeric; received %q.\n' "$name" "$value" >&2
    exit 65
  fi
}
validate_positive_integer() {
  [[ "$1" =~ ^[1-9][0-9]*$ ]] || { printf '%s must be a positive integer; received %q.\n' "$2" "$1" >&2; exit 65; }
}
validate_boolean_string() {
  case "${1,,}" in true|false) ;; *) printf '%s must be true or false; received %q.\n' "$2" "$1" >&2; exit 65 ;; esac
}
validate_factor_spec() {
  local spec=$1 label=$2
  [[ -z "$spec" ]] && return 0
  [[ "$spec" == *:* ]] || { printf '%s must use name:level1,level2 syntax; received %q.\n' "$label" "$spec" >&2; exit 65; }
  local variable=${spec%%:*} levels=${spec#*:}
  [[ -n "$variable" && "$levels" == *,* ]] || { printf '%s must provide a variable and at least two levels.\n' "$label" >&2; exit 65; }
}

validate_positive_integer "$THREADS" THREADS
validate_factor_spec "$VAR1_SPEC" VAR1
validate_factor_spec "$VAR2_SPEC" VAR2
validate_number "$ASV_MIN_DEPTH" ASV_MIN_DEPTH
validate_number "$ASV_MIN_FRAC" ASV_MIN_FRAC
validate_number "$SUBJ_THRESHOLD" SUBJECT_THRESHOLD
validate_number "$CLEAN_SAMPLE_MINCOUNT" SAMPLE_MINCOUNT
validate_positive_integer "$TOP_N_GENERA" TOP_N_GENERA
validate_number "$FDR_THRESHOLD" FDR
validate_boolean_string "$PLOT_OUTLIER_CORR" PLOT_OUTLIER_CORR
validate_boolean_string "$DO_DIFF_ABUND" DO_DIFF_ABUND
awk -v x="$ASV_MIN_FRAC" 'BEGIN {exit !(x >= 0 && x <= 1)}' || { printf 'ASV_MIN_FRAC must lie in [0,1].\n' >&2; exit 65; }
awk -v x="$SUBJ_THRESHOLD" 'BEGIN {exit !(x >= 0 && x <= 1)}' || { printf 'SUBJECT_THRESHOLD must lie in [0,1].\n' >&2; exit 65; }
awk -v x="$FDR_THRESHOLD" 'BEGIN {exit !(x > 0 && x <= 1)}' || { printf 'FDR must lie in (0,1].\n' >&2; exit 65; }

for required_path in "$METADATA_FILE" "$RMD_FILE" "$PROJ_PATH"; do
  [[ -e "$required_path" ]] || { printf 'Required path does not exist: %s\n' "$required_path" >&2; exit 66; }
done
mkdir -p -- "$OUT_DIR" "${OUT_DIR}/site_libs"

SINGULARITY_MODULE='singularity/4.1.0'
IMAGE_PATH='/uoa/scratch/shared/cgebm/cgebm_pipelines/louievdl_rstudio_450l.sif'
R_LIBPATHS='/uoa/scratch/shared/cgebm/cgebm_pipelines/R4.5s'
for resource in "$IMAGE_PATH" "$R_LIBPATHS"; do
  [[ -e "$resource" ]] || { printf 'Container resource not found: %s\n' "$resource" >&2; exit 66; }
done

export OMP_NUM_THREADS=$THREADS OPENBLAS_NUM_THREADS=$THREADS MKL_NUM_THREADS=$THREADS VECLIB_MAXIMUM_THREADS=$THREADS NUMEXPR_NUM_THREADS=$THREADS

module load "$SINGULARITY_MODULE"
cleanup() { module unload "$SINGULARITY_MODULE" >/dev/null 2>&1 || true; }
trap cleanup EXIT
if command -v singularity >/dev/null 2>&1; then CONTAINER_RUNTIME=singularity
elif command -v apptainer >/dev/null 2>&1; then CONTAINER_RUNTIME=apptainer
else printf 'Neither singularity nor apptainer is available after loading %s.\n' "$SINGULARITY_MODULE" >&2; exit 69
fi

printf 'Host: %s\nOutput: %s\nProject: %s\nMetadata: %s\nPrimary factor: %s\nSecondary factor: %s\nThreads: %s\n' \
  "$(hostname)" "$OUTPUT" "$PROJ_PATH" "$METADATA_FILE" "$VAR1_SPEC" "$VAR2_SPEC" "$THREADS"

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
    "$OUTPUT" "$PROJ_AUTHOR" "$THREADS" "$ANALYSIS_SUFFIX" "$METADATA_FILE" \
    "$VAR1_SPEC" "$VAR2_SPEC" "$VARSUBJ" "$VARBIOLREP" "$SAMPLE_REMOVE" \
    "$ASV_MIN_DEPTH" "$ASV_MIN_FRAC" "$SUBJ_THRESHOLD" "$CLEAN_SAMPLE_MINCOUNT" \
    "$TOP_N_GENERA" "$FDR_THRESHOLD" "$TAXON_FILTERS" "$TAXON_LEVELS" \
    "$ALPHA_MEASURES" "$PLOT_OUTLIER_CORR" "$DO_DIFF_ABUND" "$RMD_DIR" \
    "$PROJ_PATH" "$R_LIBPATHS" <<'RSCRIPT'
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 24L) stop("Internal error: expected 24 arguments, received ", length(args), call. = FALSE)

parse_number <- function(value, name) {
  result <- suppressWarnings(as.numeric(value))
  if (length(result) != 1L || !is.finite(result)) stop(name, " must be finite numeric; received '", value, "'.", call. = FALSE)
  result
}
parse_integer <- function(value, name, minimum = 1L) {
  result <- suppressWarnings(as.integer(value))
  if (length(result) != 1L || is.na(result) || result < minimum) stop(name, " must be an integer >= ", minimum, "; received '", value, "'.", call. = FALSE)
  result
}
split_csv <- function(value) {
  if (!nzchar(value)) character() else trimws(strsplit(value, ",", fixed = TRUE)[[1]])
}
parse_factor_spec <- function(value, label, allow_empty = FALSE) {
  if (!nzchar(value) && allow_empty) return(list(name = "", levels = character()))
  pieces <- strsplit(value, ":", fixed = TRUE)[[1]]
  if (length(pieces) != 2L) stop(label, " must use name:level1,level2 syntax.", call. = FALSE)
  list(name = trimws(pieces[1]), levels = split_csv(pieces[2]))
}

output_file <- args[[1]]
rmd_dir <- args[[22]]
project_path <- args[[23]]
library_path <- args[[24]]
if (nzchar(library_path)) .libPaths(c(library_path, .libPaths()))
var1_definition <- parse_factor_spec(args[[6]], "var1")
var2_definition <- parse_factor_spec(args[[7]], "var2", allow_empty = TRUE)

render_params <- list(
  threads = parse_integer(args[[3]], "threads"),
  proj_author = args[[2]], proj_path = project_path,
  analysis_suffix = args[[4]], metadata_file = args[[5]],
  var1 = var1_definition$name, var1_levels = var1_definition$levels,
  var2 = var2_definition$name, var2_levels = var2_definition$levels,
  varsubj = args[[8]], varbiolrep = args[[9]],
  sample_remove = split_csv(args[[10]]),
  asv_min_depth = parse_number(args[[11]], "asv_min_depth"),
  asv_min_frac_samples = parse_number(args[[12]], "asv_min_frac_samples"),
  subj_thresh = parse_number(args[[13]], "subj_thresh"),
  clean_sample_mincount = parse_number(args[[14]], "clean_sample_mincount"),
  top_n_genera = parse_integer(args[[15]], "top_n_genera"),
  fdr_thresh = parse_number(args[[16]], "fdr_thresh"),
  taxon_filters = args[[17]], taxon_levels = args[[18]],
  alpha_div_measures = split_csv(args[[19]]),
  plot_outlier_corr = tolower(args[[20]]), do_diff_abund = tolower(args[[21]]),
  rmd_dir = rmd_dir
)

cat("R library paths:\n"); print(.libPaths())
cat("Diversity/differential-abundance render parameters:\n"); print(render_params)
rmarkdown::render(
  input = file.path(rmd_dir, "diversity_diffabund.Rmd"),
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

[[ -s "$OUTPUT" ]] || { printf 'Report rendering completed without a non-empty output: %s\n' "$OUTPUT" >&2; exit 74; }
printf 'Diversity and differential-abundance report completed successfully: %s\n' "$OUTPUT"
