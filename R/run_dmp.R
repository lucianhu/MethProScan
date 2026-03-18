#' Prepare Promoter Beta Matrix for DMP Analysis
#'
#' Pivots long-format promoter beta data to wide matrices and converts
#' beta-values to M-values for use in \code{\link{run_dmp}}.
#'
#' @param promoter_beta Data frame in long format with columns: \code{promoterId},
#'   \code{sample}, \code{group}, and the column named by \code{stat_type}.
#' @param stat_type Column name of the beta metric to use (default: \code{"biweight"}).
#'
#' @return Named list with:
#'   \describe{
#'     \item{wide_beta}{Promoters x samples matrix of beta-values}
#'     \item{wide_mval}{Promoters x samples matrix of M-values}
#'     \item{sample_info}{Data frame with \code{sample} and \code{group} columns,
#'       ordered to match matrix columns}
#'   }
#'
#' @noRd
prepare_dmp_analysis <- function(
  promoter_beta,
  stat_type = "biweight"
) {

  required_cols <- c("promoterId", "sample", "group", stat_type)
  missing_cols  <- setdiff(required_cols, colnames(promoter_beta))
  if (length(missing_cols) > 0) {
    stop("Missing required columns: ", paste(missing_cols, collapse = ", "))
  }

  # Pivot to wide
  message("Preparing wide matrix...")
  wide_beta <- promoter_beta |>
    dplyr::select(promoterId, sample, dplyr::all_of(stat_type)) |>
    tidyr::pivot_wider(
      names_from  = sample,
      values_from = dplyr::all_of(stat_type)
    ) |>
    tibble::column_to_rownames("promoterId")

  sample_info <- promoter_beta |>
    dplyr::distinct(.data$sample, .data$group) |>
    dplyr::arrange(match(.data$sample, colnames(wide_beta)))

  wide_beta <- wide_beta[, sample_info$sample]

  message(sprintf(
    "Matrix: %d promoters x %d samples",
    nrow(wide_beta), ncol(wide_beta)
  ))

  # Convert beta to M-values: M = log2(beta / (1 - beta))
  message(sprintf("Converting %s to M-values...", stat_type))
  clip_beta <- function(x, eps = 1e-6) pmin(pmax(x, eps), 1 - eps)
  wide_mval <- as.data.frame(lapply(wide_beta, function(col) {
    b <- clip_beta(col)
    log2(b / (1 - b))
  }))
  rownames(wide_mval) <- rownames(wide_beta)

  list(
    wide_beta   = wide_beta,
    wide_mval   = wide_mval,
    sample_info = sample_info
  )
}


#' Run Differential Methylation Analysis at Promoter Level (DMP)
#'
#' Performs promoter-wise differential methylation analysis using limma.
#' Statistical testing on M-values (better statistical properties).
#' Effect sizes from Beta-values (biological interpretation).
#'
#' @param wide_mval Promoters x samples matrix of M-values, from
#'   \code{prepare_dmp_analysis()}.
#' @param wide_beta Promoters x samples matrix of beta-values, from
#'   \code{prepare_dmp_analysis()}.
#' @param sample_info Data frame with \code{sample} and \code{group} columns,
#'   ordered to match matrix columns.
#' @param reference_level Reference group name (default: \code{"LOW"}).
#' @param comparison_level Comparison group name (default: \code{"HIGH"}).
#'
#' @return Data frame with DMP results including all limma columns
#'   (\code{logFC}, \code{AveExpr}, \code{t}, \code{P.Value}, \code{adj.P.Val},
#'   \code{B}) and \code{beta_diff} (effect size from beta-values).
#'
#' @details
#' Implements best practices for DNA methylation differential analysis:
#' \itemize{
#'   \item Statistical testing (t-statistics, p-values, FDR) on M-values
#'   \item Effect sizes (\code{beta_diff}) from beta-values for biological interpretation
#'   \item \code{logFC}: M-value difference (comparison - reference)
#'   \item \code{beta_diff}: Beta-value difference (comparison - reference)
#' }
#'
#' @references
#' Du et al. (2010) BMC Bioinformatics. Comparison of Beta-value and M-value
#' methods for quantifying methylation levels.
#'
#' @seealso \code{\link{dmp_analysis}} for the full analysis pipeline.
#'
#' @export
run_dmp <- function(
  wide_mval,
  wide_beta,
  sample_info,
  reference_level = "LOW",
  comparison_level = "HIGH"
) {

  sample_info$group <- factor(
    sample_info$group,
    levels = c(reference_level, comparison_level)
  )

  design <- stats::model.matrix(~ group, data = sample_info)
  message("Design formula: ~ group  (ref = ", reference_level, ")")

  # Statistical testing on M-values
  message("\nFitting linear model on M-values for statistics...")
  fit_mvals  <- limma::lmFit(as.matrix(wide_mval), design)
  fit_mvals  <- limma::eBayes(fit_mvals)
  dmp_results <- limma::topTable(
    fit_mvals,
    coef          = 2,
    sort.by       = "p",
    number        = nrow(wide_mval),
    adjust.method = "BH"
  )

  # Effect sizes from beta-values
  message("Calculating effect sizes from original beta-values...")
  fit_bvals  <- limma::lmFit(as.matrix(wide_beta), design)
  fit_bvals  <- limma::eBayes(fit_bvals)
  bvals_results <- limma::topTable(
    fit_bvals,
    coef          = 2,
    sort.by       = "p",
    number        = nrow(wide_beta),
    adjust.method = "BH"
  )

  dmp_results$beta_diff <- bvals_results$logFC[
    match(rownames(dmp_results), rownames(bvals_results))
  ]

  # Validation
  if (any(is.na(dmp_results$beta_diff))) {
    n_missing <- sum(is.na(dmp_results$beta_diff))
    warning(sprintf("%d promoters missing beta_diff!", n_missing))
  }

  invisible(dmp_results)
}