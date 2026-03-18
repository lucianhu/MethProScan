#' Run Differential Methylation Analysis (DMC)
#'
#' Performs probe-wise differential methylation analysis using limma.
#' Statistical testing on M-values (better statistical properties).
#' Effect sizes from Beta-values (biological interpretation).
#'
#' @param mset SummarizedExperiment with M-values, Beta-values and colData('group', 'sample_id')
#' @param reference_level Reference group name (default: "LOW")
#' @param comparison_level Comparison group name (default: "HIGH")
#' @param include_array_type Logical, whether to include array type as covariate (default: FALSE)
#' @param array_levels Character vector of array type levels if include_array_type=TRUE (default: NULL, auto-detect)
#'
#' @return Data frame with DMC results
#'
#' @details
#' This function implements best practices for DNA methylation differential analysis:
#' \itemize{
#'   \item Statistical testing (t-statistics, p-values, FDR) on M-values for validity
#'   \item Effect sizes (beta_diff) from original Beta-values for interpretation
#'   \item logFC: M-value difference
#'   \item beta_diff: Beta-value difference
#' }
#'
#' @references
#' Du et al. (2010) BMC Bioinformatics. Comparison of Beta-value and M-value
#' methods for quantifying methylation levels.
#'
#' @export
run_dmc <- function(mset,
                    reference_level = "LOW",
                    comparison_level = "HIGH",
                    include_array_type = FALSE,
                    array_levels = NULL) {

  # Extract M-values and Beta-values (ORIGINAL from preprocessing)
  m_vals <- minfi::getM(mset)
  b_vals <- minfi::getBeta(mset)
  sample_info <- as.data.frame(SummarizedExperiment::colData(mset))

  # Build sample_info based on requested columns
  required_cols <- c("sample_id", "group")
  if (include_array_type) required_cols <- c(required_cols, "array_type")

  # Check if required columns exist
  missing_cols <- setdiff(required_cols, colnames(sample_info))
  if (length(missing_cols) > 0) {
    stop("Missing required columns in colData: ", paste(missing_cols, collapse = ", "))
  }

  sample_info <- sample_info |>
    dplyr::select(dplyr::all_of(required_cols))

  # Set factor levels for group
  sample_info$group <- factor(sample_info$group,
                              levels = c(reference_level, comparison_level))

  # Set factor levels for array_type if included
  if (include_array_type) {
    if (is.null(array_levels)) {
      array_levels <- unique(sample_info$array_type)
      message("Auto-detected array levels: ", paste(array_levels, collapse = ", "))
    }
    sample_info$array_type <- factor(sample_info$array_type, levels = array_levels)
  }

  # Match samples
  common_samples <- intersect(colnames(m_vals), sample_info$sample_id)
  if (length(common_samples) == 0) {
    stop("No overlapping samples between M-values and sample_info")
  }

  m_vals <- m_vals[, common_samples]
  b_vals <- b_vals[, common_samples]
  sample_info <- sample_info[match(common_samples, sample_info$sample_id), ]

  # Check sample sizes
  group_counts <- table(sample_info$group)

  if (any(group_counts < 3)) {
    warning("Groups have <3 samples. Results may be unreliable.")
  }

  # Summary message
  message(sprintf("DMC Analysis: %s vs %s", comparison_level, reference_level))
  message(sprintf("  Samples: %d %s vs %d %s",
                  group_counts[2], comparison_level,
                  group_counts[1], reference_level))
  message(sprintf("  CpG sites: %d", nrow(m_vals)))

  # Additional summary for array type covariate
  if (include_array_type) {
    array_counts <- table(sample_info$array_type)
    message("  Array type distribution: ", paste(names(array_counts), "=", array_counts, collapse = ", "))
  }

  # Build design matrix
  formula_parts <- "~ group"
  if (include_array_type) formula_parts <- paste0(formula_parts, " + array_type")

  design_formula <- stats::as.formula(formula_parts)
  design <- stats::model.matrix(design_formula, data = sample_info)

  message("  Design formula: ", formula_parts)

  # Statistical testing on M-values
  message("\nFitting linear model on M-values for statistics...")

  fit_mvals <- limma::lmFit(m_vals, design)
  fit2_mvals <- limma::eBayes(fit_mvals)

  # Extract results (coefficient 2 is the group comparison)
  dmc_results <- limma::topTable(
    fit2_mvals,
    coef = 2,
    sort.by = "p",
    number = nrow(m_vals),
    adjust.method = "BH"
  )

  # Effect sizes from Beta-values (ORIGINAL)
  message("Calculating effect sizes from original Beta-values...")

  fit_bvals <- limma::lmFit(b_vals, design)
  fit2_bvals <- limma::eBayes(fit_bvals)

  bvals_results <- limma::topTable(
    fit2_bvals,
    coef = 2,
    sort.by = "p",
    number = nrow(b_vals),
    adjust.method = "BH"
  )

  # Add Beta differences to main results
  dmc_results$beta_diff <- bvals_results$logFC[match(
    rownames(dmc_results),
    rownames(bvals_results)
  )]

  # Validation check
  if (any(is.na(dmc_results$beta_diff))) {
    n_missing <- sum(is.na(dmc_results$beta_diff))
    warning(sprintf("%d CpGs missing Beta differences!", n_missing))
  }

  invisible(dmc_results)
}
