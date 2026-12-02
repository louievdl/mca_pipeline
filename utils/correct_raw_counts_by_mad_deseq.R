# Legacy, model-agnostic count winsorisation for a DESeqDataSet.
#
# This helper is retained for reproducing early pipeline analyses. It identifies
# extreme gene-by-sample count proportions using a cross-sample median and MAD,
# clips those proportions to a configurable MAD boundary, installs the resulting
# integer counts in a copy of the object, and optionally refits DESeq2.
#
# For routine differential-expression analysis, prefer DESeq2's model-aware
# Cook's-distance handling. This function ignores the design matrix when deciding
# which observations are unusual and can therefore attenuate real group effects.

correct_raw_counts_by_mad <- function(
  dds,
  max_mads = 3,
  mad_constant = 1.4826,
  zero_mad_action = c("skip", "epsilon"),
  refit = TRUE,
  fit_type = "parametric",
  size_factor_type = "poscounts",
  quiet = FALSE
) {
  zero_mad_action <- match.arg(zero_mad_action)

  if (!methods::is(dds, "DESeqDataSet")) {
    stop("dds must inherit from DESeqDataSet.", call. = FALSE)
  }
  numeric_arguments <- c(max_mads = max_mads, mad_constant = mad_constant)
  if (any(lengths(lapply(numeric_arguments, length)) != 1L) ||
      any(!is.finite(numeric_arguments)) || max_mads <= 0 || mad_constant <= 0) {
    stop("max_mads and mad_constant must be positive finite scalars.", call. = FALSE)
  }
  if (!is.logical(refit) || length(refit) != 1L || is.na(refit)) {
    stop("refit must be TRUE or FALSE.", call. = FALSE)
  }
  if (!requireNamespace("DESeq2", quietly = TRUE)) {
    stop("The DESeq2 package is required.", call. = FALSE)
  }

  original_counts <- DESeq2::counts(dds, normalized = FALSE, replaced = FALSE)
  if (!is.matrix(original_counts) || !is.numeric(original_counts) ||
      any(!is.finite(original_counts)) || any(original_counts < 0)) {
    stop("The DESeqDataSet must contain finite, non-negative raw counts.", call. = FALSE)
  }
  if (nrow(original_counts) == 0L || ncol(original_counts) < 3L) {
    stop("At least one gene and three samples are required.", call. = FALSE)
  }

  library_totals <- colSums(original_counts)
  if (any(library_totals <= 0)) {
    stop(
      "Every sample must have a positive raw library total. Empty samples: ",
      paste(colnames(original_counts)[library_totals <= 0], collapse = ", "),
      call. = FALSE
    )
  }

  # Relative abundance is used only for robust cross-sample screening. The
  # replacement is transformed back onto each sample's original library scale.
  proportions <- sweep(original_counts, 2L, library_totals, "/")
  gene_medians <- apply(proportions, 1L, stats::median, na.rm = TRUE)
  gene_mads <- apply(
    proportions,
    1L,
    stats::mad,
    center = gene_medians,
    constant = mad_constant,
    na.rm = TRUE
  )

  usable_mad <- is.finite(gene_mads) & gene_mads > 0
  mad_for_score <- gene_mads
  if (zero_mad_action == "epsilon") {
    positive_mads <- gene_mads[usable_mad]
    epsilon <- if (length(positive_mads)) {
      max(min(positive_mads) / 1000, .Machine$double.eps)
    } else {
      .Machine$double.eps
    }
    mad_for_score[!usable_mad] <- epsilon
    usable_mad[] <- TRUE
  }

  robust_scores <- matrix(
    NA_real_,
    nrow = nrow(proportions),
    ncol = ncol(proportions),
    dimnames = dimnames(proportions)
  )
  robust_scores[usable_mad, ] <- sweep(
    sweep(proportions[usable_mad, , drop = FALSE], 1L, gene_medians[usable_mad], "-"),
    1L,
    mad_for_score[usable_mad],
    "/"
  )

  high_outlier <- robust_scores > max_mads
  low_outlier <- robust_scores < -max_mads
  high_outlier[is.na(high_outlier)] <- FALSE
  low_outlier[is.na(low_outlier)] <- FALSE
  outlier_mask <- high_outlier | low_outlier

  lower_bound <- pmax(gene_medians - max_mads * mad_for_score, 0)
  upper_bound <- gene_medians + max_mads * mad_for_score
  corrected_proportions <- proportions
  if (any(high_outlier)) {
    corrected_proportions[high_outlier] <-
      matrix(upper_bound, nrow(proportions), ncol(proportions))[high_outlier]
  }
  if (any(low_outlier)) {
    corrected_proportions[low_outlier] <-
      matrix(lower_bound, nrow(proportions), ncol(proportions))[low_outlier]
  }

  corrected_counts <- sweep(corrected_proportions, 2L, library_totals, "*")
  corrected_counts <- round(pmax(corrected_counts, 0))
  storage.mode(corrected_counts) <- "integer"
  dimnames(corrected_counts) <- dimnames(original_counts)

  corrected_dds <- dds
  SummarizedExperiment::assays(corrected_dds)[["madOriginalCounts"]] <- original_counts
  SummarizedExperiment::assays(corrected_dds)[["madRobustScore"]] <- robust_scores
  SummarizedExperiment::assays(corrected_dds)[["madOutlier"]] <- outlier_mask
  DESeq2::counts(corrected_dds) <- corrected_counts

  correction_summary <- data.frame(
    sample = colnames(original_counts),
    high_outliers = colSums(high_outlier),
    low_outliers = colSums(low_outlier),
    total_replacements = colSums(outlier_mask),
    original_library_total = library_totals,
    corrected_library_total = colSums(corrected_counts),
    stringsAsFactors = FALSE
  )
  S4Vectors::metadata(corrected_dds)$madCorrection <- list(
    max_mads = max_mads,
    mad_constant = mad_constant,
    zero_mad_action = zero_mad_action,
    genes_with_zero_or_invalid_mad = rownames(original_counts)[!is.finite(gene_mads) | gene_mads <= 0],
    summary = correction_summary
  )

  if (!quiet) {
    message(
      "MAD winsorisation replaced ", sum(outlier_mask),
      " gene-by-sample count(s) across ", sum(colSums(outlier_mask) > 0),
      " sample(s)."
    )
  }

  if (!refit) return(corrected_dds)

  tryCatch(
    {
      corrected_dds <- DESeq2::estimateSizeFactors(
        corrected_dds,
        type = size_factor_type
      )
      DESeq2::DESeq(
        corrected_dds,
        test = "Wald",
        fitType = fit_type,
        sfType = size_factor_type,
        quiet = quiet
      )
    },
    error = function(error) {
      warning(
        "MAD-corrected DESeq2 refit failed; returning the original uncorrected object. ",
        "Reason: ", conditionMessage(error),
        call. = FALSE
      )
      dds
    }
  )
}
