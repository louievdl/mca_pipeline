#!/usr/bin/env Rscript

# Estimate one forward and one reverse DADA2 truncation length from post-trimming
# FastQC reports. For each sample, the candidate length is the final base/range
# whose mean Phred score meets the configured threshold; the pipeline uses the
# median candidate across samples for robustness to unusually good or poor runs.

usage <- function(status = 64L) {
  cat(
    "Usage:\n",
    "  Rscript fastqc_to_hardtrim_len.R QC_DIRECTORY MIN_QUALITY PIPELINE_SCRIPT_DIR\n\n",
    "The script reads *_fastqc.zip reports from QC_DIRECTORY/trim/fwd and\n",
    "QC_DIRECTORY/trim/rev and writes QC_DIRECTORY/fwd_rev_hardtrim_lens.txt.\n",
    file = if (status == 0L) stdout() else stderr(),
    sep = ""
  )
  quit(save = "no", status = status)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1L && args[[1]] %in% c("-h", "--help")) usage(0L)
if (length(args) != 3L) usage()

qc_dir <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
minimum_quality <- suppressWarnings(as.numeric(args[[2]]))
pipeline_script_dir <- normalizePath(args[[3]], winslash = "/", mustWork = TRUE)
if (length(minimum_quality) != 1L || !is.finite(minimum_quality) || minimum_quality < 0) {
  stop("MIN_QUALITY must be one finite, non-negative number.", call. = FALSE)
}

external_library <- normalizePath(
  file.path(pipeline_script_dir, "..", "..", "R4.5s"),
  winslash = "/",
  mustWork = TRUE
)
.libPaths(c(external_library, .libPaths()))
if (!requireNamespace("fastqcr", quietly = TRUE)) {
  stop(
    "The fastqcr package is required in the pipeline R library. Packages are not installed during an HPC run.",
    call. = FALSE
  )
}

parse_base_coordinate <- function(base_label) {
  labels <- as.character(base_label)
  vapply(labels, function(label) {
    pieces <- strsplit(label, "-", fixed = TRUE)[[1]]
    coordinates <- suppressWarnings(as.numeric(pieces))
    if (!length(coordinates) || any(!is.finite(coordinates))) {
      stop("Unexpected FastQC base label: ", label, call. = FALSE)
    }
    # FastQC collapses later positions into ranges. The upper endpoint is the
    # furthest base represented and is the appropriate truncation coordinate.
    max(coordinates)
  }, numeric(1))
}

estimate_direction_length <- function(zip_files, quality_threshold, direction) {
  if (!length(zip_files)) {
    stop("No FastQC ZIP reports found for ", direction, " reads.", call. = FALSE)
  }
  qc_collection <- fastqcr::qc_read_collection(
    files = zip_files,
    modules = "Per base sequence quality"
  )
  quality_table <- qc_collection$per_base_sequence_quality
  required_columns <- c("sample", "Base", "Mean")
  missing_columns <- setdiff(required_columns, names(quality_table))
  if (length(missing_columns)) {
    stop(
      "FastQC collection for ", direction, " reads is missing columns: ",
      paste(missing_columns, collapse = ", "),
      call. = FALSE
    )
  }

  quality_table$coordinate <- parse_base_coordinate(quality_table$Base)
  quality_table$Mean <- suppressWarnings(as.numeric(quality_table$Mean))
  quality_table <- quality_table[
    is.finite(quality_table$coordinate) & is.finite(quality_table$Mean),
    ,
    drop = FALSE
  ]
  if (!nrow(quality_table)) {
    stop("No usable per-base quality observations found for ", direction, " reads.", call. = FALSE)
  }

  sample_names <- unique(as.character(quality_table$sample))
  sample_maximum <- vapply(sample_names, function(sample_name) {
    sample_table <- quality_table[quality_table$sample == sample_name, , drop = FALSE]
    passing_coordinates <- sample_table$coordinate[sample_table$Mean >= quality_threshold]
    if (!length(passing_coordinates)) return(NA_real_)
    max(passing_coordinates)
  }, numeric(1))

  failed_samples <- names(sample_maximum)[!is.finite(sample_maximum)]
  usable_maximum <- sample_maximum[is.finite(sample_maximum)]
  if (!length(usable_maximum)) {
    stop(
      "No ", direction,
      " sample retained any position at mean quality >= ", quality_threshold, ".",
      call. = FALSE
    )
  }
  if (length(failed_samples)) {
    warning(
      length(failed_samples), " ", direction,
      " sample(s) never reached the quality threshold and were omitted: ",
      paste(failed_samples, collapse = ", "),
      call. = FALSE
    )
  }

  estimate <- as.integer(floor(stats::median(usable_maximum)))
  if (!is.finite(estimate) || estimate < 1L) {
    stop("Invalid truncation-length estimate for ", direction, " reads.", call. = FALSE)
  }

  list(
    estimate = estimate,
    per_sample = sample_maximum,
    total_samples = length(sample_maximum),
    usable_samples = length(usable_maximum)
  )
}

forward_dir <- file.path(qc_dir, "trim", "fwd")
reverse_dir <- file.path(qc_dir, "trim", "rev")
for (directory in c(forward_dir, reverse_dir)) {
  if (!dir.exists(directory)) stop("FastQC directory not found: ", directory, call. = FALSE)
}
forward_zips <- sort(list.files(forward_dir, pattern = "_fastqc\\.zip$", full.names = TRUE))
reverse_zips <- sort(list.files(reverse_dir, pattern = "_fastqc\\.zip$", full.names = TRUE))

forward_result <- estimate_direction_length(forward_zips, minimum_quality, "forward")
reverse_result <- estimate_direction_length(reverse_zips, minimum_quality, "reverse")

output_path <- file.path(qc_dir, "fwd_rev_hardtrim_lens.txt")
temporary_path <- paste0(
  output_path,
  ".partial.",
  Sys.getpid()
)
on.exit(unlink(temporary_path), add = TRUE)
writeLines(
  paste(forward_result$estimate, reverse_result$estimate),
  con = temporary_path,
  useBytes = TRUE
)
if (!file.exists(temporary_path) || file.info(temporary_path)$size <= 0) {
  stop("Failed to create truncation-length output.", call. = FALSE)
}
if (!file.rename(temporary_path, output_path)) {
  stop("Could not install truncation-length output: ", output_path, call. = FALSE)
}
on.exit(NULL, add = FALSE)

summary_path <- file.path(qc_dir, "fwd_rev_hardtrim_lens_summary.tsv")
summary_table <- rbind(
  data.frame(
    direction = "forward",
    quality_threshold = minimum_quality,
    recommended_length = forward_result$estimate,
    usable_samples = forward_result$usable_samples,
    total_samples = forward_result$total_samples
  ),
  data.frame(
    direction = "reverse",
    quality_threshold = minimum_quality,
    recommended_length = reverse_result$estimate,
    usable_samples = reverse_result$usable_samples,
    total_samples = reverse_result$total_samples
  )
)
utils::write.table(
  summary_table,
  summary_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat(
  "Recommended truncation lengths: forward = ", forward_result$estimate,
  ", reverse = ", reverse_result$estimate, "\n",
  "Primary output: ", output_path, "\n",
  "Audit summary: ", summary_path, "\n",
  sep = ""
)
