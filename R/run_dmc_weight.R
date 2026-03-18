#' Run CpG-Level Differential Methylation Analysis with Precision Weights
#'
#' Performs probe-wise differential methylation analysis using limma on
#' M-values for statistics, computes group-mean Δβ directly from beta values
#' for effect size reporting, and returns per-CpG standard errors and
#' precision weights for downstream promoter-wise p-value combination.
#'
#' @param mset SummarizedExperiment with M-values, Beta-values and
#'   colData containing \code{group} and \code{sample_id}.
#' @param reference_level Reference group name (default: \code{"LOW"}).
#' @param comparison_level Comparison group name (default: \code{"HIGH"}).
#' @param include_array_type Logical; include array type as covariate
#'   (default: \code{FALSE}).
#' @param array_levels Character vector of array type levels when
#'   \code{include_array_type = TRUE} (default: \code{NULL}, auto-detect).
#' @param weight_method Weighting scheme for per-CpG precision weights.
#'   One of \code{"precision"} or \code{"none"} (default: \code{"precision"}).
#' @param min_se Lower bound on SE when computing inverse-variance weights
#'   (default: \code{1e-8}).
#'
#' @return Data frame (rows = CpGs) with columns:
#'   \describe{
#'     \item{logFC}{M-value log fold-change from limma (used for testing).}
#'     \item{AveExpr}{Average M-value expression.}
#'     \item{t}{Moderated t-statistic.}
#'     \item{P.Value}{Two-tailed p-value.}
#'     \item{adj.P.Val}{BH-adjusted p-value (CpG-level).}
#'     \item{B}{log-odds of differential methylation.}
#'     \item{beta_diff}{Direct group-mean Δβ = mean(β_comparison) − mean(β_reference).
#'       Computed from raw beta values, not from a linear model fit on beta.}
#'     \item{beta_ref}{Mean beta in reference group.}
#'     \item{beta_cmp}{Mean beta in comparison group.}
#'     \item{se_logFC}{Posterior standard error of logFC from moderated fit.}
#'     \item{precision_weight}{Inverse-variance weight (1/SE²), or 1 if
#'       \code{weight_method = "none"}.}
#'     \item{signed_z}{Signed Z-score: sign(logFC) × Φ⁻¹(1 − p/2), capped at
#'       ±37 to avoid Inf from near-zero p-values.}
#'     \item{weight_method}{The weight_method used.}
#'   }
#'
#' @details
#' **Why M-values for testing, beta for effect size?**
#' M-values are approximately homoscedastic and better satisfy limma's linear
#' model assumptions. Beta values are bounded in [0,1] and heteroscedastic
#' near 0 and 1, making OLS estimates on beta unreliable. Therefore:
#' - Statistics (p-values, t-statistics) come from the M-value model.
#' - Effect sizes (Δβ) are computed as simple group-mean differences on the
#'   beta scale, which is directly interpretable (range −1 to 1).
#'
#' **Precision weights:**
#' SE is recovered from the moderated limma fit as
#' \eqn{SE = \text{stdev.unscaled} \times \sqrt{s2.post}}.
#' Precision weight = \eqn{1 / \max(SE, \text{min\_se})^2}.
#' CpGs with well-determined effects (small SE) receive higher weights in
#' downstream Stouffer combination.
#'
#' @references
#' Smyth (2004) Stat Appl Genet Mol Biol 3(1).
#'
#' @export
run_dmc_weight <- function(mset,
                           reference_level  = "LOW",
                           comparison_level = "HIGH",
                           include_array_type = FALSE,
                           array_levels     = NULL,
                           weight_method    = c("precision", "none"),
                           min_se           = 1e-8) {

  weight_method <- match.arg(weight_method)

  # ── 1. Extract matrices and sample metadata ──────────────────────────────
  m_vals      <- minfi::getM(mset)
  b_vals      <- minfi::getBeta(mset)
  sample_info <- as.data.frame(SummarizedExperiment::colData(mset))

  required_cols <- c("sample_id", "group")
  if (include_array_type) required_cols <- c(required_cols, "array_type")

  missing_cols <- setdiff(required_cols, colnames(sample_info))
  if (length(missing_cols) > 0) {
    stop("Missing required columns in colData: ",
         paste(missing_cols, collapse = ", "))
  }

  # ── 2. Filter to the requested pairwise comparison ───────────────────────
  # FIX (Bug 3): apply keep_samples to matrices BEFORE computing common_samples
  keep_samples <- !is.na(sample_info$group) &
    sample_info$group %in% c(reference_level, comparison_level)

  n_dropped <- sum(!keep_samples)
  if (n_dropped > 0) {
    message(sprintf("Dropping %d samples outside the requested comparison.",
                    n_dropped))
  }

  sample_info <- sample_info[keep_samples, , drop = FALSE]
  m_vals      <- m_vals[, sample_info$sample_id, drop = FALSE]
  b_vals      <- b_vals[, sample_info$sample_id, drop = FALSE]

  sample_info$group <- factor(
    sample_info$group,
    levels = c(reference_level, comparison_level)
  )

  if (anyNA(sample_info$group)) {
    stop("Some samples could not be assigned to the requested group contrast.")
  }

  # Align columns: intersect in case sample_id and matrix colnames differ
  common_samples <- intersect(colnames(m_vals), sample_info$sample_id)
  if (length(common_samples) == 0) {
    stop("No overlapping samples between M-value matrix and sample metadata.")
  }
  m_vals      <- m_vals[, common_samples, drop = FALSE]
  b_vals      <- b_vals[, common_samples, drop = FALSE]
  sample_info <- sample_info[match(common_samples, sample_info$sample_id), ,
                             drop = FALSE]

  if (include_array_type) {
    if (is.null(array_levels)) {
      array_levels <- sort(unique(as.character(sample_info$array_type)))
      message("Auto-detected array levels: ",
              paste(array_levels, collapse = ", "))
    }
    sample_info$array_type <- factor(sample_info$array_type,
                                     levels = array_levels)
  }

  group_counts <- table(sample_info$group)
  if (length(group_counts) != 2L || any(group_counts == 0L)) {
    stop("Both reference and comparison groups must have at least one sample.")
  }
  if (any(group_counts < 3L)) {
    warning("One or both groups have fewer than 3 samples. ",
            "Results may be unreliable.")
  }

  message(sprintf(
    "DMC analysis (%s vs %s): %d %s vs %d %s, %d CpGs",
    comparison_level, reference_level,
    group_counts[[comparison_level]], comparison_level,
    group_counts[[reference_level]],  reference_level,
    nrow(m_vals)
  ))

  # ── 3. Build design matrix ───────────────────────────────────────────────
  formula_str    <- if (include_array_type) "~ group + array_type" else "~ group"
  design_formula <- stats::as.formula(formula_str)
  design         <- stats::model.matrix(design_formula, data = sample_info)

  # Identify the group contrast coefficient robustly
  coef_idx <- which(grepl("^group", colnames(design)))
  if (length(coef_idx) != 1L) {
    stop("Could not uniquely identify the group coefficient. ",
         "Design matrix columns: ", paste(colnames(design), collapse = ", "))
  }

  message("Design formula: ", formula_str)

  # ── 4. Fit limma on M-values (for p-values and test statistics) ──────────
  fit_m  <- limma::lmFit(m_vals, design)
  fit_m2 <- limma::eBayes(fit_m)

  # Posterior SE of the group coefficient
  se_logFC        <- fit_m2$stdev.unscaled[, coef_idx] * sqrt(fit_m2$s2.post)
  names(se_logFC) <- rownames(fit_m2$coefficients)

  dmc_results <- limma::topTable(
    fit_m2,
    coef         = coef_idx,
    sort.by      = "none",   # preserve CpG order; sort later if needed
    number       = nrow(m_vals),
    adjust.method = "BH"
  )

  # ── 5. Compute Δβ as direct group-mean difference (FIX Bug 1) ────────────
  # Do NOT fit limma on beta values — beta is heteroscedastic and bounded.
  # Simple group means are the correct and interpretable effect size.
  ref_samples <- sample_info$sample_id[sample_info$group == reference_level]
  cmp_samples <- sample_info$sample_id[sample_info$group == comparison_level]

  beta_ref <- rowMeans(b_vals[, ref_samples, drop = FALSE], na.rm = TRUE)
  beta_cmp <- rowMeans(b_vals[, cmp_samples, drop = FALSE], na.rm = TRUE)

  dmc_results$beta_ref  <- beta_ref[rownames(dmc_results)]
  dmc_results$beta_cmp  <- beta_cmp[rownames(dmc_results)]
  dmc_results$beta_diff <- dmc_results$beta_cmp - dmc_results$beta_ref
  # beta_diff > 0: hypermethylated in comparison group
  # beta_diff < 0: hypomethylated in comparison group

  # ── 6. SE and precision weights ─────────────────────────────────────────
  dmc_results$se_logFC <- se_logFC[rownames(dmc_results)]

  invalid_se <- !is.finite(dmc_results$se_logFC) | dmc_results$se_logFC <= 0
  if (any(invalid_se)) {
    warning(sprintf("%d CpGs have invalid SE (set to NA).", sum(invalid_se)))
    dmc_results$se_logFC[invalid_se] <- NA_real_
  }

  if (weight_method == "precision") {
    dmc_results$precision_weight <- 1 / pmax(dmc_results$se_logFC, min_se)^2
    dmc_results$precision_weight[is.na(dmc_results$se_logFC)] <- NA_real_
  } else {
    dmc_results$precision_weight <- 1
  }

  # ── 7. Signed Z-score for Stouffer combination (FIX Bug 2) ──────────────
  # Cap at ±37: pnorm(-37) ≈ 5e-300, below which qnorm returns ±Inf
  # Two-tailed p → one-tailed Z via qnorm(p/2)
  p_capped <- pmax(dmc_results$P.Value, .Machine$double.xmin)
  z_raw    <- stats::qnorm(p_capped / 2, lower.tail = FALSE)
  dmc_results$signed_z <- sign(dmc_results$logFC) * pmin(z_raw, 37)

  dmc_results$weight_method <- weight_method

  invisible(dmc_results)
}