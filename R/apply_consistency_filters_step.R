#' Apply Consistency Filters and Re-plot (Step 4b)
#'
#' For each metric: retains promoters where \code{metric_q <= cutoff}
#' (equivalently: \code{metric <= cutoff} in at least \code{prop_threshold}
#' of samples). If \code{cutoff = 0}, the knee-point from Step 4a is used.
#'
#' Uses the precomputed \code{metric_q} from the consistency check — no
#' re-scan of \code{promoter_beta} is needed.
#'
#' @param consistency Output of \code{check_consistency_step}.
#' @param promoter_beta Long-format promoter beta data frame.
#' @param cpg_map CpG-to-promoter mapping (needed for island/distribution
#'   plots; default: \code{NULL}).
#' @param sd_cutoff_on,mad_cutoff_on,range_cutoff_on Logical switches
#'   (default: \code{TRUE}).
#' @param sd_cutoff,mad_cutoff,range_cutoff Thresholds; \code{0} = use
#'   knee point (default: \code{0}).
#' @param prop_threshold Must match the value used in Step 4a (default:
#'   \code{0.75}); a warning is issued on mismatch.
#' @param save_csv,save_rds Whether to persist filtered subsets (default:
#'   \code{TRUE}).
#' @param run_beta_distribution_after_filtered Regenerate beta distribution
#'   plots for each filtered set (default: \code{FALSE}).
#' @param run_mapping_island_plots_filtered Generate CpG island pie chart
#'   for each filtered set (default: \code{FALSE}).
#' @param run_mapping_distribution_plots_filtered Generate CpG/promoter
#'   distribution plots for each filtered set (default: \code{FALSE}).
#' @param output_dir Output directory.
#' @param stat_types Stat types to plot (default: all seven).
#' @return Invisibly, a named list with \code{sd}, \code{mad}, \code{range};
#'   each element is \code{list(subset, cutoff)} or \code{NULL} if skipped.
#' @noRd
apply_consistency_filters_step <- function(
    consistency,
    promoter_beta,
    cpg_map        = NULL,
    sd_cutoff_on   = TRUE,
    mad_cutoff_on  = TRUE,
    range_cutoff_on = TRUE,
    sd_cutoff      = 0,
    mad_cutoff     = 0,
    range_cutoff   = 0,
    prop_threshold = 0.75,
    save_csv       = TRUE,
    save_rds       = TRUE,
    run_beta_distribution_after_filtered    = FALSE,
    run_mapping_island_plots_filtered       = FALSE,
    run_mapping_distribution_plots_filtered = FALSE,
    output_dir,
    stat_types = c("mean", "median", "biweight", "sd", "range", "iqr", "mad")) {

  message("\n4b. Applying consistency filters...")

  # ---------------------------------------------------------------------------
  # Inner helper: filter promoters by one metric and save/plot outputs
  # ---------------------------------------------------------------------------
  filter_one <- function(check, cutoff, cutoff_on, metric_name, suffix) {

    if (!cutoff_on) return(NULL)

    # Warn if prop_threshold was changed between steps
    if (!is.null(check$prop_threshold) &&
        !isTRUE(all.equal(check$prop_threshold, prop_threshold))) {
      warning(sprintf(
        "prop_threshold mismatch for %s: Step 4a used %.3f, Step 4b uses %.3f.",
        metric_name, check$prop_threshold, prop_threshold
      ), call. = FALSE)
    }

    if (cutoff == 0) {
      cutoff <- check$cutoff_knee
      if (is.na(cutoff)) {
        message(sprintf(
          "  Knee cutoff for %s is NA (no finite metric_q values); skipping filter.",
          metric_name
        ))
        return(NULL)
      }
      message(sprintf("  Using knee-point cutoff for %s: %.3f",
                      metric_name, cutoff))
    }
    if (cutoff <= 0) return(NULL)

    message(sprintf("\nApplying %s filter: metric_q \u2264 %.3f (prop_threshold = %s)",
                    metric_name, cutoff,
                    sprintf("%g%%", prop_threshold * 100)))

    # Use precomputed metric_q — no re-scan of promoter_beta
    pass_ids <- check$promoter_summary |>
      dplyr::filter(.data$metric_q <= cutoff) |>
      dplyr::pull(.data$promoterId)

    n_total <- nrow(check$promoter_summary)
    message(sprintf("  Promoters passing: %d / %d (%.1f%%)",
                    length(pass_ids), n_total,
                    100 * length(pass_ids) / n_total))

    subset_filtered <- dplyr::filter(
      promoter_beta, .data$promoterId %in% pass_ids
    )

    # Persist filtered subset
    if (save_csv) {
      p <- file.path(output_dir, paste0("promoter_beta_", suffix, "_filtered.csv"))
      utils::write.csv(subset_filtered, p, row.names = FALSE)
      message("  Saved: ", basename(p))
    }
    if (save_rds) {
      p <- file.path(output_dir, paste0("promoter_beta_", suffix, "_filtered.RDS"))
      saveRDS(subset_filtered, p)
      message("  Saved: ", basename(p))
    }

    # Re-plot beta distributions for filtered set
    if (run_beta_distribution_after_filtered) {
      sfx <- paste0("_after_", suffix, "_filtered")
      for (stat in stat_types) {
        create_beta_distribution_plot(subset_filtered, stat,
          paste0("dis_beta_", stat, sfx), output_dir)
        create_beta_distribution_by_cpgs(
          promoter_beta = subset_filtered,
          stat_type     = stat,
          filename      = paste0("dis_beta_by_cpgs_", stat, sfx),
          output_dir    = output_dir
        )
        create_sample_boxplot(subset_filtered, stat,
          paste0("beta_by_sample_", stat, sfx), output_dir)
      }
    }

    # CpG map plots for filtered set
    if (!is.null(cpg_map) &&
        (run_mapping_island_plots_filtered || run_mapping_distribution_plots_filtered)) {
      cpg_map_filtered <- dplyr::filter(cpg_map, .data$promoterId %in% pass_ids)
      sfx <- paste0("_after_", suffix, "_filtered")
      if (run_mapping_island_plots_filtered)
        create_mapping_island_plots(cpg_map_filtered, output_dir, suffix = sfx)
      if (run_mapping_distribution_plots_filtered)
        create_mapping_distribution_plots(cpg_map_filtered, output_dir, suffix = sfx)
    }

    list(subset = subset_filtered, cutoff = cutoff)
  }

  # Run for each metric
  invisible(list(
    sd    = filter_one(consistency$sd_check,    sd_cutoff,    sd_cutoff_on,    "SD",    "sd"),
    mad   = filter_one(consistency$mad_check,   mad_cutoff,   mad_cutoff_on,   "MAD",   "mad"),
    range = filter_one(consistency$range_check, range_cutoff, range_cutoff_on, "Range", "range")
  ))
}