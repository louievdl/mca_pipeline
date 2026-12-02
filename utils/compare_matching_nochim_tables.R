#!/usr/bin/env Rscript

# Compare two DADA2 non-chimeric ASV count tables for their shared samples.
# Counts are scaled within each sample to 10,000 reads before plotting, allowing
# runs with different library sizes to be compared on the same axes.

usage <- function(status = 64L) {
  cat(
    "Usage:\n",
    "  Rscript compare_matching_nochim_tables.R NAME1 TABLE1 NAME2 TABLE2 OUTPUT_PDF\n\n",
    "Each table must be tab-delimited, with ASV sequences/identifiers in its first\n",
    "column and sample counts in the remaining columns. OUTPUT_PDF is used as a\n",
    "filename stem; the script writes *_facets.pdf and\n",
    "*_unmatched_normcount_histo.pdf.\n",
    file = if (status == 0L) stdout() else stderr(),
    sep = ""
  )
  quit(save = "no", status = status)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1L && args[[1]] %in% c("-h", "--help")) usage(0L)
if (length(args) != 5L) usage()

run_names <- c(args[[1]], args[[3]])
input_files <- c(args[[2]], args[[4]])
output_stem <- args[[5]]

if (any(!nzchar(run_names)) || anyDuplicated(run_names)) {
  stop("NAME1 and NAME2 must be non-empty and different.", call. = FALSE)
}
missing_files <- input_files[!file.exists(input_files)]
if (length(missing_files)) {
  stop("Input table(s) not found: ", paste(missing_files, collapse = ", "), call. = FALSE)
}
if (!grepl("\\.pdf$", output_stem, ignore.case = TRUE)) {
  stop("OUTPUT_PDF must end in .pdf.", call. = FALSE)
}
if (!requireNamespace("ggplot2", quietly = TRUE)) {
  stop("The ggplot2 package is required.", call. = FALSE)
}

dir.create(dirname(output_stem), recursive = TRUE, showWarnings = FALSE)

read_asv_table <- function(path) {
  table <- utils::read.delim(
    path,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
  )
  if (ncol(table) < 2L || nrow(table) < 1L) {
    stop("ASV table is empty or has no sample columns: ", path, call. = FALSE)
  }
  names(table)[1] <- "asv"
  table$asv <- as.character(table$asv)
  if (anyNA(table$asv) || any(!nzchar(table$asv)) || anyDuplicated(table$asv)) {
    stop("The first column must contain unique, non-empty ASV identifiers: ", path, call. = FALSE)
  }
  count_columns <- setdiff(names(table), "asv")
  table[count_columns] <- lapply(table[count_columns], function(values) {
    numeric_values <- suppressWarnings(as.numeric(values))
    if (anyNA(numeric_values) || any(!is.finite(numeric_values)) || any(numeric_values < 0)) {
      stop("Sample counts must be finite, numeric and non-negative in: ", path, call. = FALSE)
    }
    numeric_values
  })
  table
}

tables <- lapply(input_files, read_asv_table)
shared_samples <- intersect(setdiff(names(tables[[1]]), "asv"), setdiff(names(tables[[2]]), "asv"))
if (!length(shared_samples)) stop("The two tables have no sample columns in common.", call. = FALSE)

only_first <- setdiff(setdiff(names(tables[[1]]), "asv"), shared_samples)
only_second <- setdiff(setdiff(names(tables[[2]]), "asv"), shared_samples)
if (length(only_first)) warning("Samples present only in ", run_names[[1]], ": ", paste(only_first, collapse = ", "))
if (length(only_second)) warning("Samples present only in ", run_names[[2]], ": ", paste(only_second, collapse = ", "))

to_long <- function(table, shared) {
  values <- as.matrix(table[, shared, drop = FALSE])
  data.frame(
    asv = rep(table$asv, times = length(shared)),
    sampleid = rep(shared, each = nrow(table)),
    count = as.numeric(values),
    stringsAsFactors = FALSE
  )
}

long_tables <- lapply(tables, to_long, shared = shared_samples)
names(long_tables) <- run_names
comparison <- merge(
  long_tables[[1]], long_tables[[2]],
  by = c("asv", "sampleid"), all = TRUE,
  suffixes = c(".first", ".second"), sort = FALSE
)
comparison$count.first[is.na(comparison$count.first)] <- 0
comparison$count.second[is.na(comparison$count.second)] <- 0
comparison <- comparison[comparison$count.first + comparison$count.second > 0, , drop = FALSE]
if (!nrow(comparison)) stop("No non-zero ASV counts remain after matching the tables.", call. = FALSE)

scale_to_10k <- function(counts) {
  total <- sum(counts)
  if (total <= 0) return(rep(0, length(counts)))
  counts * 10000 / total
}
comparison[[run_names[[1]]]] <- ave(comparison$count.first, comparison$sampleid, FUN = scale_to_10k)
comparison[[run_names[[2]]]] <- ave(comparison$count.second, comparison$sampleid, FUN = scale_to_10k)

matched <- comparison[
  comparison$count.first > 0 & comparison$count.second > 0,
  , drop = FALSE
]
unmatched <- comparison[
  comparison$count.first == 0 | comparison$count.second == 0,
  , drop = FALSE
]

facet_columns <- min(5L, length(shared_samples))
facet_rows <- ceiling(length(shared_samples) / facet_columns)
facet_width_mm <- 30
facet_height_mm <- 30
surround_width_mm <- 7.8
surround_height_mm <- 13

facets_pdf <- sub("\\.pdf$", "_facets.pdf", output_stem, ignore.case = TRUE)
unmatched_pdf <- sub("\\.pdf$", "_unmatched_normcount_histo.pdf", output_stem, ignore.case = TRUE)

if (nrow(matched)) {
  scatter_plot <- ggplot2::ggplot(
    matched,
    ggplot2::aes(x = .data[[run_names[[1]]]], y = .data[[run_names[[2]]]])
  ) +
    ggplot2::geom_point(shape = 16, size = 0.09, colour = "#004080") +
    ggplot2::scale_x_log10() +
    ggplot2::scale_y_log10() +
    ggplot2::facet_wrap(ggplot2::vars(.data$sampleid), scales = "free", ncol = facet_columns) +
    ggplot2::labs(
      x = paste0(run_names[[1]], " counts per 10,000"),
      y = paste0(run_names[[2]], " counts per 10,000")
    ) +
    ggplot2::theme_classic(base_size = 8) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(hjust = 0.5),
      strip.background = ggplot2::element_rect(linetype = "blank"),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      axis.line = ggplot2::element_line(linewidth = 0.35)
    )
  ggplot2::ggsave(
    facets_pdf, scatter_plot,
    width = facet_columns * facet_width_mm + surround_width_mm,
    height = facet_rows * facet_height_mm + surround_height_mm,
    units = "mm", limitsize = FALSE
  )
} else {
  warning("No ASVs had non-zero counts in both tables; no facet plot was written.")
}

if (nrow(unmatched)) {
  unmatched$normalised_count <- unmatched[[run_names[[1]]]] + unmatched[[run_names[[2]]]]
  histogram <- ggplot2::ggplot(
    unmatched,
    ggplot2::aes(x = .data$normalised_count)
  ) +
    ggplot2::geom_histogram(bins = 50, fill = "#004080", colour = NA) +
    ggplot2::labs(
      x = "Counts per 10,000 in the table where the ASV was detected",
      y = "ASV/sample observations"
    ) +
    ggplot2::theme_classic(base_size = 8)
  ggplot2::ggsave(unmatched_pdf, histogram, width = 70, height = 50, units = "mm")
} else {
  warning("Every retained ASV/sample observation was non-zero in both tables; no unmatched histogram was written.")
}

cat(
  "Compared ", length(shared_samples), " shared sample(s).\n",
  "Matched non-zero ASV/sample observations: ", nrow(matched), "\n",
  "Observations detected in only one table: ", nrow(unmatched), "\n",
  if (file.exists(facets_pdf)) paste0("Facet plot: ", facets_pdf, "\n") else "",
  if (file.exists(unmatched_pdf)) paste0("Unmatched-count histogram: ", unmatched_pdf, "\n") else "",
  sep = ""
)
