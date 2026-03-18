# =============================================================================
# Promoter-level differential methylation by combining CpG-level statistics
# =============================================================================
# Pipeline:
#   run_dmc_weight()              CpG-level limma (M-values) + Δβ from means
#         ↓
#   run_dmp_from_cpgs()           map CpGs → promoters, combine p-values
#         ↓
#   dmp_analysis_from_cpgs()      full wrapper: results + plots + export
# =============================================================================


# ── Public API ────────────────────────────────────────────────────────────────

#' Combine CpG-Level Statistics at Promoter Level
#'
#' Runs CpG-level differential methylation analysis with
#' \code{\link{run_dmc_weight}}, maps CpGs to promoters, then combines
#' CpG-level p-values into a single promoter-level statistic.
#'
#' @param mset SummarizedExperiment with methylation data.
#' @param cpg_map Data frame with at least \code{cpgName} and
#'   \code{promoterId}. Optional columns retained if present:
#'   \code{promoterName}, \code{geneName}, \code{geneId},
#'   \code{Relation_to_Island}.
#' @param reference_level Reference group name (default: \code{"LOW"}).
#' @param comparison_level Comparison group name (default: \code{"HIGH"}).
#' @param include_array_type Logical; include array type as covariate
#'   (default: \code{FALSE}).
#' @param array_levels Character vector of array type levels when
#'   \code{include_array_type = TRUE} (default: \code{NULL}).
#' @param min_cpgs Minimum number of valid CpGs required per promoter
#'   (default: \code{3}). Promoters with fewer CpGs are unreliable for
#'   p-value combination.
#' @param combine_method P-value combination method. One of
#'   \code{"acat"} (default), \code{"stouffer"}, or \code{"fisher"}.
#'   See Details.
#' @param weight_method Weighting scheme for Stouffer combination and
#'   beta_diff aggregation. One of \code{"none"} (default),
#'   \code{"beta_diff"}, or \code{"precision"}.
#'   Ignored when \code{combine_method = "acat"} or \code{"fisher"}.
#'
#' @return Data frame with one row per promoter, sorted by \code{adj.P.Val}.
#'   Columns include \code{promoterId}, \code{promoterName}, \code{geneName},
#'   \code{n_cpgs}, \code{n_sig_cpgs}, \code{pct_sig_cpgs},
#'   \code{beta_diff} (weighted mean Δβ), \code{beta_diff_median},
#'   \code{frac_hyper}, \code{frac_hypo}, \code{directional_consistency},
#'   \code{combined_score}, \code{P.Value}, \code{adj.P.Val}.
#'
#' @details
#' **P-value combination methods:**
#' \describe{
#'   \item{acat}{Aggregated Cauchy Association Test (Liu & Xie 2020).
#'     Robust to correlation between CpGs — recommended for promoter CpGs
#'     which are often co-methylated in CGI contexts. Does not require
#'     independence. Undirectional.}
#'   \item{stouffer}{Weighted Stouffer Z combination using signed Z-scores.
#'     Directional: CpGs changing in opposite directions partially cancel.
#'     Mathematically appropriate when promoter methylation is expected to
#'     change coherently. Use \code{weight_method = "precision"} to
#'     up-weight CpGs with smaller standard errors.}
#'   \item{fisher}{Fisher's combined probability test. Undirectional and
#'     assumes independence between CpGs — anticonservative when CpGs are
#'     correlated. Use only as a sensitivity check.}
#' }
#'
#' **Effect size (\code{beta_diff}):**
#' Promoter-level Δβ is a weighted mean of CpG-level Δβ values, where each
#' CpG's Δβ was computed as a direct group-mean difference on the beta scale
#' (not from a linear model on beta). See \code{\link{run_dmc_weight}}.
#'
#' **Directional metrics:**
#' \code{frac_hyper} and \code{frac_hypo} give the fraction of CpGs with
#' Δβ > 0 and Δβ < 0 respectively. \code{directional_consistency} =
#' max(frac_hyper, frac_hypo) — values near 1 indicate coherent promoter
#' methylation change; values near 0.5 indicate mixed direction (potentially
#' masking real signal in the aggregated Δβ).
#'
#' @references
#' Liu Y & Xie J (2020) ACAT: A fast and powerful p-value combination
#' method for rare-variant analysis in sequencing studies. Am J Hum Genet.
#'
#' @export
run_dmp_from_cpgs <- function(
    mset,
    cpg_map,
    reference_level    = "LOW",
    comparison_level   = "HIGH",
    include_array_type = FALSE,
    array_levels       = NULL,
    min_cpgs           = 3,
    combine_method     = c("acat", "stouffer", "fisher"),
    weight_method      = c("none", "beta_diff", "precision")
) {
  combine_method <- match.arg(combine_method)
  weight_method  <- match.arg(weight_method)

  required_cols <- c("cpgName", "promoterId")
  missing_cols  <- setdiff(required_cols, colnames(cpg_map))
  if (length(missing_cols) > 0) {
    stop("Missing required columns in cpg_map: ",
         paste(missing_cols, collapse = ", "))
  }

  if (combine_method %in% c("acat", "fisher") &&
      !identical(weight_method, "none")) {
    message(
      sprintf(
        "Note: weight_method = '%s' affects only beta_diff aggregation; ",
        weight_method
      ),
      sprintf("'%s' combination does not use weights for p-values.", combine_method)
    )
  }

  # ── Step 1: CpG-level DMC ─────────────────────────────────────────────────
  message("Running CpG-level DMC analysis...")
  dmc_weight_method <- if (identical(weight_method, "precision")) "precision" else "none"

  dmc_results <- run_dmc_weight(
    mset               = mset,
    reference_level    = reference_level,
    comparison_level   = comparison_level,
    include_array_type = include_array_type,
    array_levels       = array_levels,
    weight_method      = dmc_weight_method
  ) |>
    tibble::rownames_to_column("cpgName")

  # ── Step 2: Map CpGs to promoters ─────────────────────────────────────────
  optional_cols <- c("promoterName", "geneName", "geneId", "Relation_to_Island")
  map_keep <- intersect(
    c("cpgName", "promoterId", optional_cols),
    colnames(cpg_map)
  )
  cpg_map <- cpg_map |>
    dplyr::select(dplyr::all_of(map_keep)) |>
    dplyr::distinct()

  cpg_stats <- dmc_results |>
    dplyr::inner_join(cpg_map, by = "cpgName")

  if (nrow(cpg_stats) == 0L) {
    stop("No overlapping CpGs between DMC results and cpg_map. ",
         "Check that CpG IDs match (e.g. 'cg' prefix format).")
  }

  n_mapped <- dplyr::n_distinct(cpg_stats$cpgName)
  n_promoters <- dplyr::n_distinct(cpg_stats$promoterId)
  message(sprintf("Mapped %d CpGs to %d promoters.", n_mapped, n_promoters))

  # ── Step 3: Aggregate per promoter ────────────────────────────────────────
  promoter_split <- split(cpg_stats, cpg_stats$promoterId)
  promoter_results <- lapply(
    promoter_split,
    .summarize_promoter,
    combine_method = combine_method,
    weight_method  = weight_method
  )
  promoter_results <- dplyr::bind_rows(promoter_results)

  # ── Step 4: Filter, FDR adjust, sort ──────────────────────────────────────
  promoter_results <- promoter_results |>
    dplyr::filter(.data$n_cpgs >= min_cpgs) |>
    dplyr::mutate(
      adj.P.Val = stats::p.adjust(.data$P.Value, method = "BH")
    ) |>
    dplyr::arrange(.data$adj.P.Val, dplyr::desc(abs(.data$beta_diff)))

  message(sprintf(
    "Promoter aggregation complete: %d promoters retained (min_cpgs = %d, combine = %s).",
    nrow(promoter_results), min_cpgs, combine_method
  ))

  invisible(promoter_results)
}


#' Full Promoter-Level DMP Analysis
#'
#' Wrapper around \code{\link{run_dmp_from_cpgs}} that adds significance
#' labelling, MA plot, volcano plot, CSV export, and a summary file.
#'
#' @param mset SummarizedExperiment with methylation data.
#' @param cpg_map Data frame with promoter annotation and CpG mapping.
#' @param comparison_level Comparison group name (default: \code{"HIGH"}).
#' @param reference_level Reference group name (default: \code{"LOW"}).
#' @param beta_cutoff Absolute Δβ threshold for significance
#'   (default: \code{0.10}).
#' @param fdr_cutoff FDR threshold for significance (default: \code{0.05}).
#' @param min_directional_consistency Minimum \code{directional_consistency}
#'   required for a promoter to be called hyper- or hypomethylated
#'   (default: \code{0.70}). Promoters with mixed-direction CpGs (value < 0.7)
#'   are flagged as "Mixed" even if FDR and Δβ pass thresholds.
#' @param min_pct_sig_cpgs Minimum fraction of CpGs with CpG-level
#'   \code{adj.P.Val < fdr_cutoff} required for significance call
#'   (default: \code{0.20}).
#' @param output_dir Output directory (default: \code{"results"}).
#' @param include_array_type Logical; include array type as covariate
#'   (default: \code{FALSE}).
#' @param array_levels Character vector of array type levels when
#'   \code{include_array_type = TRUE} (default: \code{NULL}).
#' @param min_cpgs Minimum CpGs per promoter (default: \code{3}).
#' @param combine_method P-value combination method (default: \code{"acat"}).
#' @param weight_method Weighting scheme (default: \code{"none"}).
#' @param plot_ma Logical; create MA plot (default: \code{TRUE}).
#' @param plot_volcano Logical; create volcano plot (default: \code{TRUE}).
#'
#' @return Invisibly returns a list with \code{dmp_results} (data frame) and
#'   \code{summary} (list of counts).
#' @export
dmp_analysis_from_cpgs <- function(
    mset,
    cpg_map,
    comparison_level             = "HIGH",
    reference_level              = "LOW",
    beta_cutoff                  = 0.10,
    fdr_cutoff                   = 0.05,
    min_directional_consistency  = 0.70,
    min_pct_sig_cpgs             = 0.20,
    output_dir                   = "results",
    include_array_type           = FALSE,
    array_levels                 = NULL,
    min_cpgs                     = 3,
    combine_method               = c("acat", "stouffer", "fisher"),
    weight_method                = c("none", "beta_diff", "precision"),
    plot_ma                      = TRUE,
    plot_volcano                 = TRUE
) {
  combine_method <- match.arg(combine_method)
  weight_method  <- match.arg(weight_method)
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  prefix <- paste0("DMP_", comparison_level, "_vs_", reference_level,
                   "_from_cpgs")

  # ── Run aggregation ────────────────────────────────────────────────────────
  dmp <- run_dmp_from_cpgs(
    mset               = mset,
    cpg_map            = cpg_map,
    reference_level    = reference_level,
    comparison_level   = comparison_level,
    include_array_type = include_array_type,
    array_levels       = array_levels,
    min_cpgs           = min_cpgs,
    combine_method     = combine_method,
    weight_method      = weight_method
  )

  # ── Significance labelling (FIX: include directional_consistency filter) ──
  dmp <- dmp |>
    dplyr::mutate(
      regulation_meth = dplyr::case_when(
        .data$adj.P.Val >= fdr_cutoff ~ "Non-significant",
        abs(.data$beta_diff) < beta_cutoff ~ "Non-significant",
        .data$pct_sig_cpgs < min_pct_sig_cpgs ~ "Non-significant",
        .data$directional_consistency < min_directional_consistency ~ "Mixed",
        .data$beta_diff > 0 ~ "Hypermethylated",
        .data$beta_diff < 0 ~ "Hypomethylated",
        TRUE ~ "Non-significant"
      )
    )

  n_hyper <- sum(dmp$regulation_meth == "Hypermethylated")
  n_hypo  <- sum(dmp$regulation_meth == "Hypomethylated")
  n_mixed <- sum(dmp$regulation_meth == "Mixed")
  n_sig   <- sum(dmp$adj.P.Val < fdr_cutoff)

  # ── Plots ──────────────────────────────────────────────────────────────────
  if (plot_ma) {
    create_ma_plot(
      results    = dmp,
      filename   = paste0(prefix, "_MA"),
      lfc_col    = "beta_diff",
      avg_col    = "AveExpr",
      lfc_cutoff = beta_cutoff,
      fdr_cutoff = fdr_cutoff,
      ylab       = bquote("Promoter " * Delta * beta * " (CpG-combined)"),
      output_dir = output_dir
    )
  }

  if (plot_volcano) {
    create_volcano_plot(
      results    = dmp,
      title      = paste("DMPs:", comparison_level, "vs", reference_level),
      label_col  = "promoterName",
      filename   = paste0(prefix, "_volcano"),
      lfc_col    = "beta_diff",
      padj_col   = "adj.P.Val",
      lfc_cutoff = beta_cutoff,
      fdr_cutoff = fdr_cutoff,
      xlab       = bquote("Promoter " * Delta * beta * " (CpG-combined)"),
      output_dir = output_dir
    )
  }

  # ── Export ─────────────────────────────────────────────────────────────────
  utils::write.csv(
    dmp,
    file.path(output_dir, paste0(prefix, "_all_results.csv")),
    row.names = FALSE
  )

  summary_text <- c(
    "=== Promoter-Level DMP Summary (CpG-combined) ===",
    "",
    paste("Comparison       :", comparison_level, "vs", reference_level),
    paste("Analysis date    :", Sys.Date()),
    paste("Combine method   :", combine_method),
    paste("Weight method    :", weight_method),
    paste("Min CpGs/promoter:", min_cpgs),
    "",
    "Significance thresholds:",
    paste("  |Δβ| >", beta_cutoff),
    paste("  FDR <", fdr_cutoff),
    paste("  Directional consistency >=", min_directional_consistency),
    paste("  % CpGs significant >=", min_pct_sig_cpgs),
    "",
    "Results:",
    paste("  Total promoters tested   :", nrow(dmp)),
    paste("  Significant (FDR)        :", n_sig),
    paste("    Hypermethylated        :", n_hyper),
    paste("    Hypomethylated         :", n_hypo),
    paste("    Mixed direction        :", n_mixed,
          "(pass FDR/Δβ but inconsistent CpG directions)")
  )

  writeLines(summary_text,
             file.path(output_dir, paste0(prefix, "_summary.txt")))

  invisible(list(
    dmp_results = dmp,
    summary     = list(
      n_total          = nrow(dmp),
      n_significant    = n_sig,
      n_hypermethylated = n_hyper,
      n_hypomethylated  = n_hypo,
      n_mixed           = n_mixed
    )
  ))
}


# ── Internal helpers ──────────────────────────────────────────────────────────

# Per-promoter aggregation: called via lapply on split(cpg_stats, promoterId)
.summarize_promoter <- function(df, combine_method, weight_method) {

  # Validate input rows: require finite P.Value and beta_diff
  df <- df |>
    dplyr::filter(
      is.finite(.data$P.Value),
      .data$P.Value >= 0,
      .data$P.Value <= 1,
      is.finite(.data$beta_diff)
    )

  # Return NA skeleton if no valid CpGs remain
  # (FIX Bug 8: return NULL so bind_rows skips it cleanly)
  if (nrow(df) == 0L) return(NULL)

  weights <- .get_cpg_weights(df, weight_method)

  combined <- .combine_pvalues(
    p_values     = df$P.Value,
    effect_sizes = df$beta_diff,
    method       = combine_method,
    weights      = weights,
    signed_z     = df$signed_z
  )

  # Optional annotation columns
  promoter_name <- unique(stats::na.omit(df$promoterName))
  gene_name     <- unique(stats::na.omit(df$geneName))
  gene_id       <- unique(stats::na.omit(df$geneId))
  island_rel    <- unique(stats::na.omit(df$Relation_to_Island))

  # Directional metrics (FIX Bug 4: keep hyper/hypo separate)
  frac_hyper <- mean(df$beta_diff > 0, na.rm = TRUE)
  frac_hypo  <- mean(df$beta_diff < 0, na.rm = TRUE)
  # directional_consistency: how coherent the direction is across CpGs
  # 1.0 = all CpGs same direction, 0.5 = half-half (cancellation risk)
  dir_consistency <- max(frac_hyper, frac_hypo)

  # pct_sig_cpgs: fraction of CpGs significant at CpG-level FDR
  # Uses adj.P.Val from run_dmc_weight (CpG-level BH), not promoter-level
  cpg_level_fdr_col <- "adj.P.Val"
  n_sig_cpgs <- if (cpg_level_fdr_col %in% colnames(df)) {
    sum(df[[cpg_level_fdr_col]] < 0.05, na.rm = TRUE)
  } else {
    NA_integer_
  }
  n_cpgs <- dplyr::n_distinct(df$cpgName)

  data.frame(
    promoterId              = as.character(df$promoterId[[1L]]),
    promoterName            = if (length(promoter_name) > 0L) promoter_name[[1L]] else NA_character_,
    geneName                = if (length(gene_name) > 0L) paste(gene_name, collapse = ";") else NA_character_,
    geneId                  = if (length(gene_id) > 0L) paste(gene_id, collapse = ";") else NA_character_,
    Relation_to_Island      = if (length(island_rel) > 0L) paste(island_rel, collapse = ";") else NA_character_,
    n_cpgs                  = n_cpgs,
    n_sig_cpgs              = n_sig_cpgs,
    pct_sig_cpgs            = if (!is.na(n_sig_cpgs)) n_sig_cpgs / n_cpgs else NA_real_,
    AveExpr                 = stats::weighted.mean(df$AveExpr, w = weights, na.rm = TRUE),
    logFC                   = stats::weighted.mean(df$logFC, w = weights, na.rm = TRUE),
    beta_diff               = stats::weighted.mean(df$beta_diff, w = weights, na.rm = TRUE),
    beta_diff_median        = stats::median(df$beta_diff, na.rm = TRUE),
    frac_hyper              = frac_hyper,
    frac_hypo               = frac_hypo,
    directional_consistency = dir_consistency,
    combined_score          = combined$combined_score,
    P.Value                 = combined$p_value,
    combine_method          = combine_method,
    weight_method           = weight_method,
    stringsAsFactors        = FALSE
  )
}


# Combine CpG-level p-values using ACAT, Stouffer, or Fisher
#
# Args:
#   p_values     numeric vector of CpG p-values
#   effect_sizes numeric vector of CpG Δβ (for direction + fallback Z)
#   method       "acat" | "stouffer" | "fisher"
#   weights      numeric weights (used by stouffer; ignored by acat/fisher for p)
#   signed_z     pre-computed signed Z from run_dmc_weight (used by stouffer)
#
# Returns: list(p_value, combined_score)
.combine_pvalues <- function(p_values,
                             effect_sizes,
                             method    = c("acat", "stouffer", "fisher"),
                             weights   = NULL,
                             signed_z  = NULL) {

  method <- match.arg(method)

  # Filter to valid rows
  keep <- is.finite(p_values) & p_values >= 0 & p_values <= 1 &
    is.finite(effect_sizes)
  if (!is.null(signed_z)) keep <- keep & is.finite(signed_z)

  p_values     <- p_values[keep]
  effect_sizes <- effect_sizes[keep]

  if (length(p_values) == 0L) {
    return(list(p_value = NA_real_, combined_score = NA_real_))
  }

  # Numeric floor to avoid log(0) or qnorm(0)
  p_values <- pmax(p_values, .Machine$double.xmin)

  # Weights (used by Stouffer and beta_diff aggregation)
  if (is.null(weights)) {
    weights <- rep(1, length(p_values))
  } else {
    weights <- weights[keep]
    weights[!is.finite(weights) | weights <= 0] <- 1
  }

  # ── ACAT ──────────────────────────────────────────────────────────────────
  # Liu & Xie (2020): T = mean(tan((0.5 - p) * pi))
  # p_combined = 0.5 - atan(T) / pi
  # Robust to arbitrary correlation among CpGs.
  # Undirectional — combined_score uses sign of weighted mean Δβ for reporting.
  if (method == "acat") {
    p_clamp     <- pmax(pmin(p_values, 1 - 1e-15), 1e-15)
    cauchy_stat <- mean(tan((0.5 - p_clamp) * pi))
    p_value     <- 0.5 - atan(cauchy_stat) / pi
    p_value     <- pmax(p_value, .Machine$double.xmin)
    # combined_score: signed Cauchy stat (positive = hypermethylated direction)
    direction       <- sign(stats::weighted.mean(effect_sizes, w = weights,
                                                 na.rm = TRUE))
    combined_score  <- direction * abs(cauchy_stat)
    return(list(p_value = p_value, combined_score = combined_score))
  }

  # ── Stouffer ──────────────────────────────────────────────────────────────
  # Directional weighted Z combination.
  # Uses pre-computed signed_z from run_dmc_weight when available.
  # FIX Bug 6: signed_z from run_dmc_weight already reflects the M-value fit;
  # weights scale the contribution of each CpG in the combination.
  # The formula sum(w*z)/sqrt(sum(w²)) is correct for independent Zs.
  # For correlated Zs this is anticonservative (same as Fisher), but less so
  # because opposite-direction CpGs partially cancel.
  if (method == "stouffer") {
    if (!is.null(signed_z)) {
      sz <- signed_z[keep]
      sz[!is.finite(sz)] <- 0   # failsafe for any residual Inf
    } else {
      # Fallback: recompute from p-values (cap at ±37)
      z_raw <- stats::qnorm(p_values / 2, lower.tail = FALSE)
      sz    <- sign(effect_sizes) * pmin(z_raw, 37)
    }
    combined_score <- sum(weights * sz) / sqrt(sum(weights^2))
    p_value        <- 2 * stats::pnorm(abs(combined_score), lower.tail = FALSE)
    return(list(p_value = p_value, combined_score = combined_score))
  }

  # ── Fisher ────────────────────────────────────────────────────────────────
  # Undirectional. Assumes independence — anticonservative for correlated CpGs.
  # combined_score: signed sqrt(chi²) for reporting direction only.
  fisher_stat <- -2 * sum(log(p_values))
  p_value     <- stats::pchisq(fisher_stat,
                                df         = 2L * length(p_values),
                                lower.tail = FALSE)
  direction      <- sign(stats::weighted.mean(effect_sizes, w = weights,
                                              na.rm = TRUE))
  combined_score <- direction * sqrt(fisher_stat)
  list(p_value = p_value, combined_score = combined_score)
}


# Return per-CpG weights for aggregation
.get_cpg_weights <- function(df, weight_method) {
  if (identical(weight_method, "beta_diff")) {
    return(pmax(abs(df$beta_diff), 1e-6))
  }
  if (identical(weight_method, "precision")) {
    if (!"precision_weight" %in% colnames(df)) {
      stop("precision_weight column required for weight_method = 'precision'. ",
           "Run run_dmc_weight() with weight_method = 'precision'.")
    }
    w <- df$precision_weight
    w[!is.finite(w) | w <= 0] <- 1
    return(w)
  }
  rep(1, nrow(df))
}


# Handle deprecated weight_by_beta argument
# Kept for backward compatibility; emits a warning and maps to weight_method
.normalize_weight_method <- function(weight_method, weight_by_beta = NULL) {
  if (!is.null(weight_by_beta)) {
    if (!is.logical(weight_by_beta) || length(weight_by_beta) != 1L ||
        is.na(weight_by_beta)) {
      stop("weight_by_beta must be a single TRUE/FALSE value.")
    }
    warning(
      "`weight_by_beta` is deprecated. ",
      "Use `weight_method = 'beta_diff'` or `'none'` instead.",
      call. = FALSE
    )
    return(if (isTRUE(weight_by_beta)) "beta_diff" else "none")
  }
  match.arg(weight_method)
}