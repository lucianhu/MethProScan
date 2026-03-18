#' Run Differentially Methylated CpG (DMC) Analysis
#'
#' @param mset SummarizedExperiment with methylation data
#' @param annotation Optional annotation data frame (NULL = extract from mset)
#' @param beta_cutoff Beta difference threshold (default: 0.2)
#' @param fdr_cutoff FDR threshold (default: 0.05)
#' @param reference_level Reference group name (default: "LOW")
#' @param comparison_level Comparison group name (default: "HIGH")
#' @param output_dir Output directory (default: \code{"results"}).
#' @param include_array_type Logical; include array type as covariate
#'   (default: FALSE)
#' @param array_levels Character vector of array type levels when
#'   include_array_type = TRUE (default: NULL, auto-detect)
#' @param plot_ma Create MA plot (default: TRUE)
#' @param plot_volcano Create volcano plot (default: TRUE)
#' @param plot_top_cpgs Plot top 10 CpGs (default: TRUE)
#'
#' @return List with se_dmc (SummarizedExperiment) and dmc_results (data frame)
#' @importFrom stats median
#' @export
dmc_analysis <- function(mset,
                         annotation = NULL,
                         beta_cutoff = 0.2,
                         fdr_cutoff = 0.05,
                         reference_level = "LOW",
                         comparison_level = "HIGH",
                         output_dir = "results",
                         include_array_type = FALSE,
                         array_levels = NULL,
                         plot_ma = TRUE,
                         plot_volcano = TRUE,
                         plot_top_cpgs = TRUE) {

  # Setup
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  prefix <- paste0("DMC_", comparison_level, "_vs_", reference_level)

  # Run DMC analysis
  message("Running DMC Analysis...")
  dmc_results <- run_dmc(mset,
                         reference_level = reference_level,
                         comparison_level = comparison_level,
                         include_array_type = include_array_type,
                         array_levels = array_levels)

  # Convert to data frame with CpG names
  dmc_results <- dmc_results |>
    dplyr::filter(!is.na(.data$beta_diff), !is.na(.data$adj.P.Val)) |>
    dplyr::arrange(.data$adj.P.Val, dplyr::desc(abs(.data$beta_diff))) |>
    tibble::rownames_to_column("cpgName")

  # Add regulation status
  dmc_results <- dmc_results |>
    dplyr::mutate(
      regulation = dplyr::case_when(
        .data$beta_diff > beta_cutoff &
          .data$adj.P.Val < fdr_cutoff ~ "Hypermethylated",
        .data$beta_diff < -beta_cutoff &
          .data$adj.P.Val < fdr_cutoff ~ "Hypomethylated",
        TRUE ~ "Non-significant"
      )
    )

  # Count results
  num_hyper <- sum(dmc_results$regulation == "Hypermethylated")
  num_hypo <- sum(dmc_results$regulation == "Hypomethylated")
  num_sig <- sum(dmc_results$adj.P.Val < fdr_cutoff)

  message(sprintf(
    "Results: %d Hypermethylated | %d Hypomethylated | %d Total (FDR < %.3f):",
    num_hyper, num_hypo, num_sig, fdr_cutoff
  ))

  if (num_sig > 0) {
    sig_beta_diff <- dmc_results$beta_diff[dmc_results$adj.P.Val < fdr_cutoff]
    message(sprintf("  Median |beta difference|: %.3f",
                    median(abs(sig_beta_diff), na.rm = TRUE)))
    message(sprintf("  Range beta difference: %.3f to %.3f",
                    min(sig_beta_diff, na.rm = TRUE),
                    max(sig_beta_diff, na.rm = TRUE)))
  }

  # Get annotation
  message("Adding annotations...")
  if (is.null(annotation)) {
    annotation <- minfi::getAnnotation(mset) |>
      as.data.frame() |>
      dplyr::select(Name, chr, UCSC_RefGene_Name, UCSC_RefGene_Group,
                    Relation_to_Island, Regulatory_Feature_Group) |>
      dplyr::rename(
        cpgName = Name,
        geneName = UCSC_RefGene_Name,
        geneGroup = UCSC_RefGene_Group,
        cpg_relation = Relation_to_Island,
        regulatory_feature = Regulatory_Feature_Group
      )
  }

  # Merge annotations
  dmc_results <- dmc_results |>
    dplyr::left_join(annotation, by = "cpgName")

  # Save results
  message("Saving results...")
  utils::write.csv(
    dmc_results,
    file.path(output_dir, paste0(prefix, "_all_results.csv")),
    row.names = FALSE
  )

  # Plot top CpGs
  if (plot_top_cpgs && num_sig >= 10) {
    message("Plotting top 10 CpGs...")
    png_file <- file.path(output_dir, paste0(prefix, "_top10_cpgs.png"))
    grDevices::png(png_file, width = 14, height = 8, units = "in", res = 300)
    graphics::par(mfrow = c(2, 5), mar = c(4, 4, 3, 1))
    bval <- minfi::getBeta(mset)
    group_info <- SummarizedExperiment::colData(mset)$group
    for (i in seq_len(min(10, num_sig))) {
      minfi::plotCpg(
        bval,
        cpg = dmc_results$cpgName[i],
        pheno = group_info,
        type = "categorical",
        measure = "beta",
        ylab = "Beta values"
      )
    }
    grDevices::dev.off()
    message("Top CpGs plot saved.")
  } else if (plot_top_cpgs && num_sig < 10) {
    message(sprintf(
      "Only %d significant CpGs found. Skipping top CpGs plot.", num_sig
    ))
  }

  # Create SummarizedExperiment
  message("Creating SummarizedExperiment...")
  row_data <- dmc_results |>
    tibble::column_to_rownames("cpgName")

  se_dmc <- mset[rownames(row_data), ]
  SummarizedExperiment::rowData(se_dmc) <- row_data
  SummarizedExperiment::metadata(se_dmc) <- list(
    dmc_analysis = list(
      comparison = paste(comparison_level, "vs", reference_level),
      beta_cutoff = beta_cutoff,
      fdr_cutoff = fdr_cutoff,
      n_hypermethylated = num_hyper,
      n_hypomethylated = num_hypo,
      n_significant = num_sig,
      analysis_date = Sys.Date()
    )
  )

  message(sprintf("Created SummarizedExperiment: %d CpGs x %d samples",
                  nrow(se_dmc), ncol(se_dmc)))

  saveRDS(se_dmc, file.path(output_dir, paste0(prefix, ".RDS")))

  # MA plot
  if (plot_ma) {
    message("Creating MA plot...")
    create_ma_plot(
      results = dmc_results,
      filename = paste0(prefix, "_MA"),
      lfc_col = "beta_diff",
      avg_col = "AveExpr",
      lfc_cutoff = beta_cutoff,
      fdr_cutoff = fdr_cutoff,
      ylab = bquote("Beta Difference (" * Delta * beta * ")"),
      output_dir = output_dir
    )
  }

  # Volcano plot
  if (plot_volcano) {
    message("Creating volcano plot...")
    create_volcano_plot(
      results = dmc_results,
      title = paste("DMCs:", comparison_level, "vs", reference_level),
      label_col = "cpgName",
      filename = paste0(prefix, "_volcano"),
      lfc_col = "beta_diff",
      padj_col = "adj.P.Val",
      lfc_cutoff = beta_cutoff,
      fdr_cutoff = fdr_cutoff,
      xlab = bquote("Beta Difference (" * Delta * beta * ")"),
      output_dir = output_dir
    )
  }

  # Summary file
  summary_text <- c(
    "=== DMC Analysis Summary ===",
    "",
    paste("Comparison:", comparison_level, "vs", reference_level),
    paste("Analysis date:", Sys.Date()),
    "",
    "Thresholds:",
    paste("  |Beta difference| >", beta_cutoff),
    paste("  FDR <", fdr_cutoff),
    "",
    "Results:",
    paste("  Total CpGs analyzed:", nrow(dmc_results)),
    paste("  Significant CpGs (FDR <", fdr_cutoff, "):", num_sig),
    paste("    - Hypermethylated:", num_hyper),
    paste("    - Hypomethylated:", num_hypo),
    ""
  )

  if (num_sig > 0) {
    sig_beta_diff <- dmc_results$beta_diff[dmc_results$adj.P.Val < fdr_cutoff]
    summary_text <- c(
      summary_text,
      paste("Effect sizes (significant CpGs, FDR <", fdr_cutoff, "):"),
      sprintf("  Median |beta diff|: %.3f",
              median(abs(sig_beta_diff), na.rm = TRUE)),
      sprintf("  Mean |beta diff|: %.3f",
              mean(abs(sig_beta_diff), na.rm = TRUE)),
      sprintf("  Range: %.3f to %.3f",
              min(sig_beta_diff, na.rm = TRUE),
              max(sig_beta_diff, na.rm = TRUE))
    )
  }

  writeLines(
    summary_text,
    file.path(output_dir, paste0(prefix, "_summary.txt"))
  )

  message("DMC Analysis complete!")

  invisible(list(
    se_dmc = se_dmc,
    dmc_results = dmc_results,
    summary = list(
      n_total = nrow(dmc_results),
      n_significant = num_sig,
      n_hypermethylated = num_hyper,
      n_hypomethylated = num_hypo
    )
  ))
}
