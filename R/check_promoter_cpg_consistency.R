# =============================================================================
# Promoter CpG Consistency — Step 4a + 4b
#
# Logic:
#   A promoter is "consistent" at a given cutoff if metric <= cutoff in at
#   least prop_threshold of samples.
#
#   Equivalently: the empirical prop_threshold-quantile of the per-sample
#   metric values (metric_q, type=1) satisfies metric_q <= cutoff.
#   This duality means we can:
#     - precompute metric_q once per promoter (one group_by pass)
#     - evaluate any cutoff without re-scanning promoter_beta
#
# Assumptions:
#   - Input promoters have >= 2 CpGs (filtered upstream).
#   - Methylation beta values are in [0, 1], so SD/MAD/range are also in [0, 1].
# =============================================================================


# -----------------------------------------------------------------------------
#' Check Promoter CpG Consistency Across Samples
#'
#' For each promoter, evaluates a dispersion metric (SD, MAD, or range) across
#' CpGs within each sample. A promoter is "consistent" at a given cutoff when
#' \code{metric <= cutoff} in at least \code{prop_threshold} of samples.
#'
#' Internally stores \code{metric_q} — the empirical \code{prop_threshold}
#' quantile (type 1) of per-sample metric values — so consistency at any
#' cutoff reduces to \code{metric_q <= cutoff}, avoiding repeated group-by
#' scans.
#'
#' @param promoter_beta Data frame with columns: \code{promoterId},
#'   \code{sample}, \code{num_cpgs}, and at least one of \code{sd} /
#'   \code{mad} / \code{range}.
#'   Typically \code{promoter_beta_sample_long} from
#'   \code{aggregate_beta_values()}.
#' @param metric Dispersion metric. One of \code{"sd"}, \code{"mad"},
#'   \code{"range"} (default: \code{"sd"}).
#' @param cutoffs Numeric vector of thresholds
#'   (default: \code{c(0.1, 0.2, 0.3, 0.4, 0.5)}).
#' @param prop_threshold Minimum proportion of samples that must satisfy
#'   \code{metric <= cutoff} (default: \code{0.75}).
#' @param filename Output filename without extension.
#' @param output_dir Output directory (default: \code{"plots"}).
#' @param width,height Plot dimensions in mm (default: 350 × 250).
#' @param dpi PNG resolution (default: 500).
#' @param formats Output formats (default: \code{c("png", "pdf")}).
#'
#' @return Invisibly, a named list:
#'   \describe{
#'     \item{promoter_summary}{Per-promoter data frame with \code{promoterId},
#'       \code{num_cpgs}, \code{n_samples}, \code{metric_q}}
#'     \item{summary}{Per-cutoff consistency counts and percentages}
#'     \item{cutoff_knee}{Suggested knee-point cutoff from the ECDF curve,
#'       or \code{NA} if all metric_q values are zero}
#'     \item{prop_threshold}{Proportion used}
#'   }
#' @export
check_promoter_cpg_consistency <- function(
    promoter_beta,
    metric        = c("sd", "mad", "range"),
    cutoffs       = c(0.1, 0.2, 0.3, 0.4, 0.5),
    prop_threshold = 0.75,
    filename      = "promoter_cpg_consistency",
    output_dir    = "plots",
    width         = 350,
    height        = 250,
    dpi           = 500,
    formats       = c("png", "pdf")) {

  metric <- match.arg(metric)

  # --- Input validation -------------------------------------------------------
  stopifnot(
    "prop_threshold must be in [0, 1]" =
      is.numeric(prop_threshold) && prop_threshold >= 0 && prop_threshold <= 1,
    "promoter_beta has no rows" = nrow(promoter_beta) > 0
  )
  if (!metric %in% colnames(promoter_beta)) {
    stop(sprintf("promoter_beta must contain a '%s' column.", metric))
  }

  # --- Labels -----------------------------------------------------------------
  metric_label <- toupper(metric)   # "SD" / "MAD" / "RANGE"
  metric_desc  <- switch(metric,
    sd    = "SD of CpG beta values within each promoter region (per sample)",
    mad   = "MAD of CpG beta values within each promoter region (per sample)",
    range = "range (max \u2212 min) of CpG beta values  within each promoter region (per sample)"
  )
  pct_label <- sprintf("%g%%", prop_threshold * 100)

  # --- Step 1: per-promoter summary (single group_by pass) -------------------
  #
  # metric_q = type-1 quantile at prop_threshold:
  #   the smallest observed value such that the empirical CDF >= prop_threshold.
  #   Consistency rule: metric_q <= cutoff
  #   <=> at least prop_threshold of samples have metric <= cutoff.
  #
  # With >= 2 CpGs per promoter (filtered upstream), SD/MAD/range are
  # well-defined but may still be 0 (e.g., all CpGs share the same beta).
  # Promoters with all-zero metric get metric_q = 0 → always pass any cutoff.
  #
  # quantile(na.rm = TRUE) on an all-NA vector returns NA (not Inf).
  # Such promoters are excluded from the ECDF curve but counted in totals.
  #
  # FIX: group_by promoterId only. num_cpgs should be constant per promoter
  # (filtered upstream), but grouping by it risks splitting if there are
  # inconsistencies. We take the first observed num_cpgs value instead.

  promoter_summary <- promoter_beta |>
    dplyr::group_by(.data$promoterId) |>
    dplyr::summarise(
      num_cpgs  = dplyr::first(.data$num_cpgs),
      n_samples = dplyr::n_distinct(.data$sample),
      metric_q  = stats::quantile(
        .data[[metric]],
        probs  = prop_threshold,
        na.rm  = TRUE,
        type   = 1,
        names  = FALSE
      ),
      .groups = "drop"
    )

  # Report NA metric_q (all-NA metric values for that promoter)
  n_na <- sum(is.na(promoter_summary$metric_q))
  if (n_na > 0) {
    message(sprintf(
      "  Note: %d promoter(s) have NA metric_q (all %s values NA); ",
      n_na, metric_label
    ), "they are excluded from the consistency curve but counted in totals.")
  }

  # --- Step 2: summary table across cutoffs -----------------------------------
  #
  # Because metric_q is the type-1 quantile, the rule
  #   mean(metric <= cutoff) >= prop_threshold
  # is exactly equivalent to metric_q <= cutoff.
  # No re-scan of promoter_beta needed.

  n_total <- nrow(promoter_summary)

  summary_df <- do.call(rbind, lapply(cutoffs, function(co) {
    n_pass <- sum(promoter_summary$metric_q <= co, na.rm = TRUE)
    data.frame(
      cutoff         = co,
      n_consistent   = n_pass,
      n_inconsistent = n_total - n_pass,
      n_total        = n_total,
      pct_consistent = round(100 * n_pass / n_total, 1)
    )
  }))

  # --- Console report ---------------------------------------------------------
  message(sprintf(
    "\n--- Promoter CpG Consistency (%s, prop_threshold = %s) ---",
    metric_label, pct_label
  ))
  message(sprintf("Total promoters: %d", n_total))
  for (i in seq_len(nrow(summary_df))) {
    message(sprintf(
      "  %s: at least %s of samples have %s \u2264 %.2f : %d / %d (%.1f%%)",
      metric_label, pct_label, metric_label,
      summary_df$cutoff[i],
      summary_df$n_consistent[i], n_total,
      summary_df$pct_consistent[i]
    ))
  }

  # --- Output directory -------------------------------------------------------
  if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

  utils::write.csv(
    summary_df,
    file.path(output_dir, paste0(filename, ".csv")),
    row.names = FALSE
  )
  utils::write.csv(
    promoter_summary,
    file.path(output_dir, paste0(filename, "_per_promoter.csv")),
    row.names = FALSE
  )
  message("Saved: ", paste0(filename, ".csv"),
          " + ", paste0(filename, "_per_promoter.csv"))

  # --- Plot 1: stacked bar — consistent vs inconsistent per cutoff ------------
  bar_data <- tidyr::pivot_longer(
    summary_df,
    cols      = c("n_consistent", "n_inconsistent"),
    names_to  = "status",
    values_to = "count"
  )
  bar_data$status <- factor(
    bar_data$status,
    levels = c("n_consistent", "n_inconsistent"),
    labels = c("Consistent", "Inconsistent")
  )
  bar_data$cutoff_label <- factor(
    sprintf("\u2264 %.2f", bar_data$cutoff),
    levels = sprintf("\u2264 %.2f", cutoffs)
  )

  p1 <- ggplot2::ggplot(
    bar_data,
    ggplot2::aes(x = .data$cutoff_label, y = .data$count, fill = .data$status)
  ) +
    ggplot2::geom_col(position = "stack") +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$count),
      position = ggplot2::position_stack(vjust = 0.5),
      size = 7
    ) +
    ggplot2::scale_fill_manual(
      values = c("Consistent" = "#00A087FF", "Inconsistent" = "#E64B35FF"),
      name   = NULL
    ) +
    ggplot2::labs(
      title    = sprintf("Promoter CpG Consistency \u2014 %s", metric_label),
      subtitle = sprintf(
        "Consistent = %s of samples have %s \u2264 cutoff \n %s",
        pct_label, metric_label, metric_desc
      ),
      x = sprintf("%s cutoff", metric_label),
      y = "Number of promoters"
    ) +
    theme_custom()

  save_plot(p1, paste0(filename, "_barplot"),
            output_dir, width, height, dpi, formats)

  # --- Plot 2: histogram of metric_q ------------------------------------------
  # Shows the distribution of "minimum cutoff needed per promoter".
  # Promoters piling up near 0 = most CpGs have low dispersion (consistent).
  # Long right tail = heterogeneous promoters with variable methylation.

  finite_q <- promoter_summary$metric_q[is.finite(promoter_summary$metric_q)]

  p2 <- ggplot2::ggplot(
    data.frame(metric_q = finite_q),
    ggplot2::aes(x = .data$metric_q)
  ) +
    ggplot2::geom_histogram(
      breaks    = seq(0, max(finite_q, 1), by = 0.02),
      fill      = "#3C5488FF",
      color     = "white",
      linewidth = 0.2
    ) +
    ggplot2::geom_vline(
      xintercept = cutoffs,
      linetype   = "dashed",
      color      = "#E64B35FF",
      alpha      = 0.6
    ) +
    ggplot2::scale_x_continuous(breaks = seq(0, 1, by = 0.1)) +
    ggplot2::labs(
      title    = sprintf("Distribution of per-promoter %s threshold", metric_label),
      subtitle = sprintf(
        "metric_q = smallest cutoff at which promoter passes at %s of samples",
        pct_label
      ),
      x = sprintf("%s threshold (metric_q)", metric_label),
      y = "Number of promoters"
    ) +
    theme_custom()

  save_plot(p2, paste0(filename, "_distribution"),
            output_dir, width, height, dpi, formats)

  # --- Plot 3: ECDF curve with Kneedle knee detection -------------------------
  #
  # The ECDF of metric_q gives % consistent promoters as a function of cutoff.
  # Kneedle algorithm (Satopää et al. 2011, simplified): normalize both axes
  # to [0,1], find the point on the curve maximally above the chord from
  # (0,0) to (1,1).
  #
  # For right-skewed distributions (typical of methylation dispersion),
  # the ECDF is concave and typically lies above the chord. However, this
  # is NOT guaranteed for all distributions — e.g., uniform or left-skewed
  # data may cross the chord. The knee point is still the point of maximum
  # curvature gain but may be less meaningful in non-concave cases.

  if (length(finite_q) == 0) {
    warning("No finite metric_q values; skipping ECDF curve plot.")
    knee_x <- NA_real_
  } else {
    x_max <- max(finite_q)

    if (x_max == 0) {
      # All promoters have metric_q = 0 → all consistent at any cutoff > 0
      message("  All metric_q values are 0; all promoters are perfectly consistent.")
      message("  Skipping ECDF knee detection (no meaningful cutoff to choose).")
      knee_x <- 0
    } else {
      # Extend x_grid to cover both data range and user-specified cutoffs
      x_upper <- max(x_max, max(cutoffs))
      x_grid  <- seq(0, x_upper, length.out = 500)

      ecdf_fn <- stats::ecdf(finite_q)
      y_grid  <- ecdf_fn(x_grid) * 100  # % consistent

      # Kneedle: normalize both axes so chord = identity line
      x_norm   <- x_grid / x_upper
      y_norm   <- y_grid / 100
      knee_idx <- which.max(y_norm - x_norm)
      knee_x   <- x_grid[knee_idx]
      knee_y   <- y_grid[knee_idx]

      curve_df   <- data.frame(cutoff = x_grid, pct_consistent = y_grid)
      cutoff_pts <- data.frame(
        cutoff         = cutoffs,
        pct_consistent = ecdf_fn(cutoffs) * 100,
        label          = sprintf("%.0f%%", ecdf_fn(cutoffs) * 100)
      )
      knee_vjust <- if (knee_y > 50) 1.8 else -0.8

      p3 <- ggplot2::ggplot(curve_df,
        ggplot2::aes(x = .data$cutoff, y = .data$pct_consistent)) +
        ggplot2::geom_line(color = "#3C5488FF", linewidth = 0.8) +
        ggplot2::geom_vline(xintercept = knee_x, linetype = "dashed",
                            color = "#E64B35FF", linewidth = 0.6) +
        ggplot2::geom_point(
          data  = data.frame(cutoff = knee_x, pct_consistent = knee_y),
          color = "#E64B35FF", size = 3
        ) +
        ggplot2::annotate("text",
          x = knee_x, y = knee_y,
          label  = sprintf("Knee: %.3f\n(%.1f%%)", knee_x, knee_y),
          color  = "#E64B35FF", size = 7, hjust = -0.1, vjust = knee_vjust
        ) +
        ggplot2::geom_point(
          data = cutoff_pts,
          ggplot2::aes(x = .data$cutoff, y = .data$pct_consistent),
          shape = 21, fill = "#3C5488FF", color = "#3C5488FF",
          size = 2.5, alpha = 0.8
        ) +
        ggplot2::geom_text(
          data = cutoff_pts,
          ggplot2::aes(x = .data$cutoff, y = .data$pct_consistent,
                       label = .data$label),
          vjust = -0.8, size = 7, color = "#3C5488FF"
        ) +
        ggplot2::scale_x_continuous(
          breaks = seq(0, ceiling(x_upper * 10) / 10, by = 0.1),
          limits = c(0, NA)
        ) +
        ggplot2::scale_y_continuous(
          limits = c(0, 108), breaks = seq(0, 100, by = 10),
          labels = function(x) paste0(x, "%")
        ) +
        ggplot2::labs(
          title    = sprintf("Consistency curve \u2014 %s", metric_label),
          subtitle = "Knee = suggested cutoff (max gain in consistency per unit increase)",
          x        = sprintf("%s cutoff", metric_label),
          y        = "% consistent promoters"
        ) +
        theme_custom()

      save_plot(p3, paste0(filename, "_curve"),
                output_dir, width, height, dpi, formats)

      # Console summary of knee
      n_at_knee <- sum(promoter_summary$metric_q <= knee_x, na.rm = TRUE)
      message(sprintf(
        "  Knee cutoff: %.3f  |  %.1f%% consistent  |  %d / %d promoters",
        knee_x, knee_y, n_at_knee, n_total
      ))
    }
  }

  invisible(list(
    promoter_summary = promoter_summary,
    summary          = summary_df,
    cutoff_knee      = knee_x,
    prop_threshold   = prop_threshold
  ))
}


# -----------------------------------------------------------------------------
#' Check CpG Consistency for SD, MAD, and Range (Step 4a)
#'
#' Runs \code{check_promoter_cpg_consistency} for all three dispersion metrics.
#'
#' @param promoter_beta Long-format promoter beta data frame.
#' @param output_dir Output directory.
#' @param cutoffs Numeric vector of thresholds (default: \code{c(0.1,...,0.5)}).
#' @param prop_threshold Minimum proportion of samples (default: \code{0.75}).
#' @param width,height Plot dimensions in mm (default: 350 × 250).
#' @param dpi PNG resolution (default: 500).
#' @param formats Output formats (default: \code{c("png", "pdf")}).
#' @return Invisibly, a list with \code{sd_check}, \code{mad_check},
#'   \code{range_check}.
#' @noRd
check_consistency_step <- function(
    promoter_beta,
    output_dir,
    cutoffs        = c(0.1, 0.2, 0.3, 0.4, 0.5),
    prop_threshold = 0.75,
    width          = 350,
    height         = 250,
    dpi            = 500,
    formats        = c("png", "pdf")) {

  message("\n4a. Checking CpG consistency thresholds...")

  run_check <- function(metric) {
    check_promoter_cpg_consistency(
      promoter_beta  = promoter_beta,
      metric         = metric,
      cutoffs        = cutoffs,
      prop_threshold = prop_threshold,
      filename       = paste0("promoter_cpg_consistency_", metric),
      output_dir     = output_dir,
      width = width, height = height, dpi = dpi, formats = formats
    )
  }

  invisible(list(
    sd_check    = run_check("sd"),
    mad_check   = run_check("mad"),
    range_check = run_check("range")
  ))
}
