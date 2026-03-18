#' @noRd
safe_biweight <- function(x) {
  x_clean <- x[!is.na(x)]
  if (length(x_clean) <= 3 || mad(x_clean) == 0) return(median(x_clean, na.rm = TRUE))
  affy::tukey.biweight(x_clean)
}

#' @noRd
safe_sd <- function(x) {
  x_clean <- x[!is.na(x)]
  if (length(x_clean) <= 1) return(0)
  sd(x_clean)
}

#' Aggregate Beta Values to Promoter Level
#'
#' Computes per-sample and per-group beta value statistics at the promoter level,
#' classifies each promoter into methylation states (UMR/LMR/FMR), and saves
#' results to CSV and RDS files.
#'
#' @param bval Matrix of beta values (CpGs x samples)
#' @param cpg_map Data frame with CpG-to-promoter mapping
#' @param phenotype Data frame with sample phenotype information
#' @param output_dir Output directory (default: \code{"results"}).
#' @param save_csv Logical; save results as CSV (default: \code{TRUE}).
#' @param save_rds Logical; save results as RDS (default: \code{TRUE}).
#' @return List containing promoter_beta_sample_wide, promoter_beta_sample_long,
#'   promoter_beta_group_long, and promoter_beta_group_wide
#' @export
aggregate_beta_values <- function(bval, cpg_map, phenotype,
                                  output_dir = "results",
                                  save_csv = TRUE,
                                  save_rds = TRUE) {

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  message("\n", strrep("=", 60))
  message("BETA VALUE AGGREGATION TO PROMOTER LEVEL")
  message(strrep("=", 60))

  # Add sample IDs to phenotype
  phenotype <- phenotype |>
    tibble::rownames_to_column("sample")

  # ── Step 1: Map CpGs to promoters ─────────────────────────────────────────
  message("\n[1/4] Joining beta values with CpG-promoter mapping...")
  bval_mapped <- bval |>
    as.data.frame() |>
    tibble::rownames_to_column("cpgName") |>
    dplyr::inner_join(cpg_map, by = "cpgName")

  sample_cols <- intersect(phenotype$sample, colnames(bval_mapped))

  message(sprintf("  CpGs mapped to promoters : %d", nrow(bval_mapped)))
  message(sprintf("  Samples matched          : %d", length(sample_cols)))

  if (length(sample_cols) == 0) {
    stop("No matching sample columns found between bval and phenotype")
  }

  cpgs_per_promoter <- bval_mapped |>
    dplyr::group_by(.data$promoterId) |>
    dplyr::summarise(num_cpgs = dplyr::n_distinct(.data$cpgName), .groups = "drop")

  # ── Step 2: Per-sample statistics per promoter (wide) ─────────────────────
  message("\n[2/4] Computing beta value statistics per promoter per sample (wide)...")

  promoter_beta_sample_wide <- bval_mapped |>
    dplyr::select(.data$promoterId, dplyr::all_of(sample_cols)) |>
    dplyr::group_by(.data$promoterId) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(sample_cols),
        list(
          min      = ~min(.x, na.rm = TRUE),
          max      = ~max(.x, na.rm = TRUE),
          range    = ~(max(.x, na.rm = TRUE) - min(.x, na.rm = TRUE)),
          iqr      = ~IQR(.x, na.rm = TRUE),
          mad      = ~mad(.x, na.rm = TRUE),
          sd       = ~safe_sd(.x),
          mean     = ~mean(.x, na.rm = TRUE),
          median   = ~median(.x, na.rm = TRUE),
          biweight = ~safe_biweight(.x)
        ),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    ) |>
    dplyr::left_join(cpgs_per_promoter, by = "promoterId")

  message(sprintf("  Promoters aggregated: %d", nrow(promoter_beta_sample_wide)))

  # Long format per sample
  promoter_beta_sample_long <- promoter_beta_sample_wide |>
    tidyr::pivot_longer(
      cols = -c(promoterId, num_cpgs),
      names_to = c("sample", ".value"),
      names_pattern = "^(.+)_(min|max|range|iqr|mad|sd|mean|median|biweight)$"
    ) |>
    dplyr::left_join(phenotype, by = "sample")

  # ── Step 3: Per-group statistics per promoter (long) ───────────────────────────────────
  message("\n[3/4] Computing beta value statistics per promoter per group (long)...")

  promoter_beta_group_long <- bval_mapped |>
    dplyr::select(.data$promoterId, dplyr::all_of(sample_cols)) |>
    tidyr::pivot_longer(cols = -promoterId, names_to = "sample", values_to = "beta_value") |>
    dplyr::left_join(phenotype, by = "sample") |>
    dplyr::filter(!is.na(.data$group)) |>
    dplyr::group_by(.data$promoterId, .data$group) |>
    dplyr::summarise(
      min      = min(.data$beta_value, na.rm = TRUE),
      max      = max(.data$beta_value, na.rm = TRUE),
      range    = max(.data$beta_value, na.rm = TRUE) - min(.data$beta_value, na.rm = TRUE),
      iqr      = IQR(.data$beta_value, na.rm = TRUE),
      mad      = mad(.data$beta_value, na.rm = TRUE),
      sd       = safe_sd(.data$beta_value),
      mean     = mean(.data$beta_value, na.rm = TRUE),
      median   = median(.data$beta_value, na.rm = TRUE),
      biweight = safe_biweight(.data$beta_value),
      n_obs    = dplyr::n(),
      .groups  = "drop"
    ) |>
    dplyr::left_join(cpgs_per_promoter, by = "promoterId")

  # Wide format per group
  promoter_beta_group_wide <- promoter_beta_group_long |>
    tidyr::pivot_wider(
      id_cols = c(promoterId, num_cpgs),
      names_from = group,
      values_from = c(min, max, range, iqr, mad, sd, mean, median, biweight),
      names_sep = "_"
    )

  # ── Step 4: Save outputs ───────────────────────────────────────────────────
  result <- list(
    promoter_beta_sample_wide = promoter_beta_sample_wide,
    promoter_beta_sample_long = promoter_beta_sample_long,
    promoter_beta_group_long = promoter_beta_group_long,
    promoter_beta_group_wide = promoter_beta_group_wide
  )

  if (save_csv || save_rds) {
    message("\n[4/4] Saving results...")
    message(sprintf("  Saved to: %s", output_dir))
  }

  if (save_csv) {
    utils::write.csv(promoter_beta_sample_wide,
                     file.path(output_dir, "promoter_beta_sample_wide.csv"),
                     row.names = FALSE)
    utils::write.csv(promoter_beta_sample_long,
                     file.path(output_dir, "promoter_beta_sample_long.csv"),
                     row.names = FALSE)
    utils::write.csv(promoter_beta_group_long,
                     file.path(output_dir, "promoter_beta_group_long.csv"),
                     row.names = FALSE)
    utils::write.csv(promoter_beta_group_wide,
                     file.path(output_dir, "promoter_beta_group_wide.csv"),
                     row.names = FALSE)
    message(sprintf("    promoter_beta_sample_wide.csv  (%d promoters x %d samples)",
                    nrow(promoter_beta_sample_wide), length(sample_cols)))
    message(sprintf("    promoter_beta_sample_long.csv  (%d rows)",
                    nrow(promoter_beta_sample_long)))
    message(sprintf("    promoter_beta_group_long.csv   (%d promoter-group rows)",
                    nrow(promoter_beta_group_long)))
    message(sprintf("    promoter_beta_group_wide.csv   (%d promoters)",
                    nrow(promoter_beta_group_wide)))
  }

  if (save_rds) {
    saveRDS(result, file.path(output_dir, "promoter_beta_aggregated.RDS"))
    message("    promoter_beta_aggregated.RDS")
  }

  message("\n", strrep("=", 60))
  message("AGGREGATION COMPLETE")
  message(sprintf("  Promoters : %d", nrow(promoter_beta_sample_wide)))
  message(sprintf("  Samples   : %d", length(sample_cols)))
  message(sprintf("  Groups    : %s", paste(unique(phenotype$group), collapse = ", ")))
  message(strrep("=", 60))

  invisible(result)
}

