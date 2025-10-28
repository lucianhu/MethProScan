#' Run Differential Methylation Analysis (DMC)
#'
#' Performs probe-wise differential methylation analysis using limma on M-values.
#'
#' @param mset SummarizedExperiment with M-values and colData('group', 'sample_id')
#' @param reference_level Reference group name (default: "LOW")
#' @param comparison_level Comparison group name (default: "HIGH")
#' @param include_sex Logical, whether to include sex as covariate (default: FALSE)
#' @param include_array_type Logical, whether to include array type as covariate (default: FALSE)
#' @param sex_levels Character vector of sex levels if include_sex=TRUE (default: NULL, auto-detect)
#' @param array_levels Character vector of array type levels if include_array_type=TRUE (default: NULL, auto-detect)
#'
#' @return Data frame with DMC results (logFC, AveExpr, t, P.Value, adj.P.Val, B)
#' @export
run_dmc <- function(mset,
                    reference_level = "LOW",
                    comparison_level = "HIGH",
                    include_sex = FALSE,
                    include_array_type = TRUE,
                    sex_levels = NULL,
                    array_levels = NULL) {
  
  # Extract M-values and metadata
  m_vals <- minfi::getM(mset)
  sample_info <- as.data.frame(SummarizedExperiment::colData(mset))
  
  # Build sample_info based on requested columns
  required_cols <- c("sample_id", "group")
  if (include_sex) required_cols <- c(required_cols, "sex")
  if (include_array_type) required_cols <- c(required_cols, "array_type")
  
  # Check if required columns exist
  missing_cols <- setdiff(required_cols, colnames(sample_info))
  if (length(missing_cols) > 0) {
    stop("Missing required columns in colData: ", paste(missing_cols, collapse = ", "))
  }
  
  sample_info <- sample_info %>%
    dplyr::select(dplyr::all_of(required_cols))
  
  # Set factor levels for group
  sample_info$group <- factor(sample_info$group, levels = c(reference_level, comparison_level))
  
  # Set factor levels for sex if included
  if (include_sex) {
    if (is.null(sex_levels)) {
      # Auto-detect levels if not provided
      sex_levels <- unique(sample_info$sex)
      message("Auto-detected sex levels: ", paste(sex_levels, collapse = ", "))
    }
    sample_info$sex <- factor(sample_info$sex, levels = sex_levels)
  }
  
  # Set factor levels for array_type if included
  if (include_array_type) {
    if (is.null(array_levels)) {
      # Auto-detect levels if not provided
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
  sample_info <- sample_info[match(common_samples, sample_info$sample_id), ]
  
  # Check sample sizes
  group_counts <- table(sample_info$group)
  
  if (any(group_counts < 3)) {
    warning("Groups have <3 samples. Results may be unreliable.")
  }
  
  # Summary message
  message(sprintf("DMC: %s vs %s | %d vs %d samples | %d CpGs",
                  comparison_level, reference_level,
                  group_counts[2], group_counts[1], nrow(m_vals)))
  
  # Additional summaries for covariates
  if (include_sex) {
    sex_counts <- table(sample_info$sex)
    message("Sex distribution: ", paste(names(sex_counts), "=", sex_counts, collapse = ", "))
    
    # Check for sex imbalance
    group_sex_counts <- table(sample_info$group, sample_info$sex)
    if (any(group_sex_counts == 0)) {
      warning("Some group-sex combinations have no samples. Consider removing sex from model.")
    }
  }
  
  if (include_array_type) {
    array_counts <- table(sample_info$array_type)
    message("Array type distribution: ", paste(names(array_counts), "=", array_counts, collapse = ", "))
  }
  
  # Build design matrix based on included covariates
  formula_parts <- "~ group"
  if (include_sex) formula_parts <- paste0(formula_parts, " + sex")
  if (include_array_type) formula_parts <- paste0(formula_parts, " + array_type")
  
  design_formula <- stats::as.formula(formula_parts)
  design <- stats::model.matrix(design_formula, data = sample_info)
  
  message("Using design formula: ", formula_parts)
  
  # Fit model
  fit <- limma::lmFit(m_vals, design)
  fit2 <- limma::eBayes(fit)
  
  # Extract results (coefficient 2 is always the group comparison)
  dmc_results <- limma::topTable(
    fit2,
    coef = 2,
    sort.by = "p",
    number = nrow(m_vals),
    adjust.method = "BH"
  )
  
  message("Limma analysis complete: ", nrow(dmc_results), " features")
  
  return(dmc_results)
}