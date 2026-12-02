#!/usr/bin/env Rscript

# Post-hoc longitudinal modelling of alpha-diversity measures saved by the MCA
# diversity analysis. This utility expects a workspace containing `ps2.rich`,
# `params`, and `out_path`. It fits mixed-effects models rather than treating
# repeated observations from the same subject as independent.

usage <- function(status = 64L) {
  cat(
    "Usage:\n",
    "  Rscript post_hoc_diversity_lm_analysis.R WORKSPACE_RDA [OUTPUT_DIR]\n\n",
    "WORKSPACE_RDA must contain ps2.rich and params. OUTPUT_DIR defaults to\n",
    "out_path saved in the workspace, or the workspace directory if absent.\n",
    file = if (status == 0L) stdout() else stderr(),
    sep = ""
  )
  quit(save = "no", status = status)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) == 1L && args[[1]] %in% c("-h", "--help")) usage(0L)
if (length(args) < 1L || length(args) > 2L) usage()

workspace_path <- normalizePath(args[[1]], winslash = "/", mustWork = TRUE)
required_packages <- c("ggplot2", "dplyr", "lme4", "lmerTest", "emmeans")
missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]
if (length(missing_packages)) {
  stop("Required packages are unavailable: ", paste(missing_packages, collapse = ", "), call. = FALSE)
}

workspace <- new.env(parent = emptyenv())
loaded_objects <- load(workspace_path, envir = workspace)
for (object_name in c("ps2.rich", "params")) {
  if (!object_name %in% loaded_objects || !exists(object_name, workspace, inherits = FALSE)) {
    stop("Workspace does not contain required object: ", object_name, call. = FALSE)
  }
}

ps2_rich <- as.data.frame(get("ps2.rich", workspace, inherits = FALSE), check.names = FALSE)
params <- get("params", workspace, inherits = FALSE)
if (!is.list(params)) stop("params must be a list.", call. = FALSE)
required_params <- c("var1", "var2", "varsubj", "var1_levels", "var2_levels")
missing_params <- setdiff(required_params, names(params))
if (length(missing_params)) {
  stop("params is missing: ", paste(missing_params, collapse = ", "), call. = FALSE)
}

var1 <- as.character(params$var1)
var2 <- as.character(params$var2)
subject_var <- as.character(params$varsubj)
var1_levels <- as.character(params$var1_levels)
var2_levels <- as.character(params$var2_levels)
required_columns <- c(var1, var2, subject_var, "InvSimpson", "Shannon")
missing_columns <- setdiff(required_columns, names(ps2_rich))
if (length(missing_columns)) {
  stop("ps2.rich is missing columns: ", paste(missing_columns, collapse = ", "), call. = FALSE)
}

output_dir <- if (length(args) == 2L) {
  args[[2]]
} else if ("out_path" %in% loaded_objects && exists("out_path", workspace, inherits = FALSE)) {
  as.character(get("out_path", workspace, inherits = FALSE))
} else {
  dirname(workspace_path)
}
output_dir <- normalizePath(output_dir, winslash = "/", mustWork = FALSE)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

ps2_rich[[subject_var]] <- factor(ps2_rich[[subject_var]])
ps2_rich[[var1]] <- factor(ps2_rich[[var1]], levels = var1_levels)
ps2_rich[[var2]] <- factor(ps2_rich[[var2]], levels = var2_levels)
if (anyNA(ps2_rich[[var1]]) || anyNA(ps2_rich[[var2]]) || anyNA(ps2_rich[[subject_var]])) {
  stop("Configured factor levels do not cover all retained observations.", call. = FALSE)
}

# Preserve an ordered numeric representation only where every secondary-factor
# level is numeric. It is used for trajectory plots, not silently substituted
# into the inferential model.
time_numeric <- suppressWarnings(as.numeric(as.character(ps2_rich[[var2]])))
if (anyNA(time_numeric)) time_numeric <- seq_along(var2_levels)[ps2_rich[[var2]]]
ps2_rich$time_numeric <- time_numeric
ps2_rich <- ps2_rich[order(ps2_rich[[subject_var]], ps2_rich$time_numeric), , drop = FALSE]

normalise_within_subject <- function(values, subjects) {
  subject_mean <- ave(values, subjects, FUN = function(x) mean(x, na.rm = TRUE))
  result <- values / subject_mean
  result[!is.finite(result)] <- NA_real_
  result
}
ps2_rich$InvSimpson_subject_ratio <- normalise_within_subject(
  ps2_rich$InvSimpson,
  ps2_rich[[subject_var]]
)
ps2_rich$Shannon_subject_ratio <- normalise_within_subject(
  ps2_rich$Shannon,
  ps2_rich[[subject_var]]
)

colour_values <- grDevices::hcl.colors(max(3L, length(var1_levels)), "Dark 3")[seq_along(var1_levels)]
names(colour_values) <- var1_levels

trajectory_plot <- function(data, response, y_label, normalised = FALSE) {
  ggplot2::ggplot(
    data,
    ggplot2::aes(
      x = .data$time_numeric,
      y = .data[[response]],
      group = .data[[subject_var]],
      colour = .data[[var1]]
    )
  ) +
    ggplot2::geom_line(alpha = 0.55, linewidth = 0.35) +
    ggplot2::geom_point(size = 1.2) +
    ggplot2::scale_colour_manual(values = colour_values, drop = FALSE) +
    ggplot2::scale_x_continuous(breaks = seq_along(var2_levels), labels = var2_levels) +
    ggplot2::labs(
      x = var2,
      y = y_label,
      colour = var1,
      title = if (normalised) paste(y_label, "normalised to each subject mean") else paste(y_label, "by subject")
    ) +
    ggplot2::theme_classic(base_size = 8)
}

box_plot <- function(data, response, y_label) {
  ggplot2::ggplot(
    data,
    ggplot2::aes(x = .data[[var2]], y = .data[[response]], colour = .data[[var1]])
  ) +
    ggplot2::geom_boxplot(outlier.shape = NA, position = ggplot2::position_dodge(width = 0.75)) +
    ggplot2::geom_point(
      ggplot2::aes(group = interaction(.data[[var1]], .data[[var2]])),
      position = ggplot2::position_jitterdodge(jitter.width = 0.12, dodge.width = 0.75),
      size = 1,
      alpha = 0.7
    ) +
    ggplot2::scale_colour_manual(values = colour_values, drop = FALSE) +
    ggplot2::labs(x = var2, y = y_label, colour = var1) +
    ggplot2::theme_classic(base_size = 8)
}

plot_pdf <- file.path(output_dir, "6_alpha_diversity_longitudinal_models.pdf")
grDevices::pdf(plot_pdf, width = 110 / 25.4, height = 75 / 25.4, onefile = TRUE)
print(trajectory_plot(ps2_rich, "InvSimpson", "Inverse Simpson diversity"))
print(trajectory_plot(ps2_rich, "InvSimpson_subject_ratio", "Inverse Simpson ratio", TRUE))
print(box_plot(ps2_rich, "InvSimpson_subject_ratio", "Inverse Simpson / subject mean"))
print(trajectory_plot(ps2_rich, "Shannon", "Shannon diversity"))
print(trajectory_plot(ps2_rich, "Shannon_subject_ratio", "Shannon ratio", TRUE))
print(box_plot(ps2_rich, "Shannon_subject_ratio", "Shannon / subject mean"))
print(
  ggplot2::ggplot(
    ps2_rich,
    ggplot2::aes(
      x = .data$Shannon_subject_ratio,
      y = .data$InvSimpson_subject_ratio,
      colour = .data[[var1]]
    )
  ) +
    ggplot2::geom_point() +
    ggplot2::scale_colour_manual(values = colour_values, drop = FALSE) +
    ggplot2::labs(
      x = "Shannon / subject mean",
      y = "Inverse Simpson / subject mean",
      colour = var1
    ) +
    ggplot2::theme_classic(base_size = 8)
)
grDevices::dev.off()

fit_diversity_model <- function(response, model_data) {
  fixed_formula <- stats::reformulate(
    termlabels = paste0("`", var1, "` * `", var2, "`"),
    response = response
  )
  model_formula <- stats::as.formula(
    paste0(
      deparse(fixed_formula),
      " + (1 | `", subject_var, "`)"
    )
  )
  complete <- stats::complete.cases(
    model_data[, c(response, var1, var2, subject_var), drop = FALSE]
  )
  analysis_data <- droplevels(model_data[complete, , drop = FALSE])
  if (nrow(analysis_data) < 4L || nlevels(analysis_data[[subject_var]]) < 2L) {
    stop("Insufficient complete repeated-measures observations for ", response, ".", call. = FALSE)
  }
  model <- lmerTest::lmer(model_formula, data = analysis_data, REML = TRUE)
  list(
    model = model,
    anova = as.data.frame(stats::anova(model, type = 3)),
    emmeans_var1_at_var2 = as.data.frame(
      emmeans::emmeans(model, specs = stats::as.formula(paste0("~ `", var1, "` | `", var2, "`")))
    ),
    contrasts_var1_at_var2 = as.data.frame(
      emmeans::contrast(
        emmeans::emmeans(model, specs = stats::as.formula(paste0("~ `", var1, "` | `", var2, "`"))),
        method = "trt.vs.ctrl",
        ref = 1,
        adjust = "BH"
      )
    )
  )
}

models <- list(
  InvSimpson = fit_diversity_model("InvSimpson", ps2_rich),
  Shannon = fit_diversity_model("Shannon", ps2_rich)
)

safe_sheet_name <- function(x) substr(gsub("[\\[\\]*?/\\\\:]", "_", x), 1L, 31L)
model_tables <- list()
for (measure in names(models)) {
  model_tables[[safe_sheet_name(paste0(measure, "_anova"))]] <- cbind(
    term = rownames(models[[measure]]$anova),
    models[[measure]]$anova,
    row.names = NULL
  )
  model_tables[[safe_sheet_name(paste0(measure, "_emmeans"))]] <- models[[measure]]$emmeans_var1_at_var2
  model_tables[[safe_sheet_name(paste0(measure, "_contrasts"))]] <- models[[measure]]$contrasts_var1_at_var2
}

workbook_path <- file.path(output_dir, "6_alpha_diversity_longitudinal_models.xlsx")
if (!requireNamespace("openxlsx", quietly = TRUE)) {
  stop("The openxlsx package is required to export model tables.", call. = FALSE)
}
openxlsx::write.xlsx(model_tables, workbook_path, rowNames = FALSE, overwrite = TRUE)

analysis_table_path <- file.path(output_dir, "6_alpha_diversity_longitudinal_data.tsv")
utils::write.table(
  ps2_rich,
  analysis_table_path,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

model_rds <- file.path(output_dir, "6_alpha_diversity_longitudinal_models.rds")
saveRDS(models, model_rds)

cat(
  "Plots: ", plot_pdf, "\n",
  "Model tables: ", workbook_path, "\n",
  "Analysis data: ", analysis_table_path, "\n",
  "Model objects: ", model_rds, "\n",
  sep = ""
)
