#' Run Differentially Methylated CpG (DMC) Analysis
#'
#' @param mset SummarizedExperiment with methylation data
#' @param annotation Optional annotation data frame (NULL = extract from mset)
#' @param lfc_cutoff Log fold-change cutoff (default: 0.2)
#' @param p_adjust Adjusted p-value threshold (default: 0.05)
#' @param reference_level Reference group name (default: "LOW")
#' @param comparison_level Comparison group name (default: "HIGH")
#' @param output_dir Output directory (default: "results")
#' @param plot_ma Create MA plot (default: TRUE)
#' @param plot_volcano Create volcano plot (default: TRUE)
#' @param plot_top_cpgs Plot top 10 CpGs (default: TRUE)
#'
#' @return List with se_dmc (SummarizedExperiment) and dmc_results (data frame)
#' @export
dmc_analysis <- function(mset,
                         annotation = NULL,
                         lfc_cutoff = 0.2,
                         p_adjust = 0.05,
                         reference_level = "LOW",
                         comparison_level = "HIGH",
                         output_dir = "results",
                         plot_ma = TRUE,
                         plot_volcano = TRUE,
                         plot_top_cpgs = TRUE) {

  # Setup
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  prefix <- paste0("DMC_", comparison_level, "_vs_", reference_level)
  
  # Run DMC analysis
  message("Running DMC Analysis...")
  dmc_results <- run_dmc(mset, reference_level, comparison_level) %>%
    dplyr::filter(!is.na(logFC), !is.na(adj.P.Val)) %>%
    dplyr::arrange(adj.P.Val, desc(abs(logFC))) %>%
    tibble::rownames_to_column("cpgName")
  
  # Add regulation status
  dmc_results <- dmc_results %>%
    dplyr::mutate(
      regulation = dplyr::case_when(
        logFC > lfc_cutoff & adj.P.Val < p_adjust ~ "Upregulated",
        logFC < -lfc_cutoff & adj.P.Val < p_adjust ~ "Downregulated",
        TRUE ~ "Non-significant"
      )
    )
  
  # Count results
  num_up <- sum(dmc_results$regulation == "Upregulated")
  num_down <- sum(dmc_results$regulation == "Downregulated")
  num_sig <- sum(dmc_results$adj.P.Val < p_adjust)
  
  message(sprintf("Results: %d Up | %d Down | %d Significant", 
                  num_up, num_down, num_sig))
  
  # Get annotation
  message("Adding annotations...")
  if (is.null(annotation)) {
    annotation <- minfi::getAnnotation(mset) %>% 
      as.data.frame() %>%
      dplyr::select(Name, chr, UCSC_RefGene_Name, UCSC_RefGene_Group,
                    Relation_to_Island, Regulatory_Feature_Group) %>%
      dplyr::rename(
        cpgName = Name,
        chr = chr,
        geneName = UCSC_RefGene_Name,
        geneGroup = UCSC_RefGene_Group, 
        cpg_relation = Relation_to_Island,
        regulatory_feature = Regulatory_Feature_Group
      )
  }
  # Merge annotations
  dmc_results <- dmc_results %>%
    dplyr::left_join(annotation, by = "cpgName")
  
  # Save results
  utils::write.csv(dmc_results, 
                   file.path(output_dir, paste0(prefix, "_all_results.csv")),
                   row.names = FALSE)
  
  dmc_results %>%
    dplyr::filter(adj.P.Val < p_adjust) %>%
    utils::write.csv(file.path(output_dir, paste0(prefix, "_significant.csv")),
                     row.names = FALSE)
  
  # Plot top CpGs
  if (plot_top_cpgs && nrow(dmc_results) >= 10) {
    message("Plotting top 10 CpGs...")
    png_file <- file.path(output_dir, paste0(prefix, "_top10_cpgs.png"))
    grDevices::png(png_file, width = 14, height = 8, units = "in", res = 300)
    graphics::par(mfrow = c(2, 5), ps = 12)
    bval <- minfi::getBeta(mset)
    for (i in 1:10) {
      minfi::plotCpg(
        bval, 
        cpg = dmc_results$cpgName[i],
        pheno = SummarizedExperiment::colData(mset)$group,
        type = "categorical",
        measure = "beta",
        ylab = "Beta values"
      )
    }
    grDevices::dev.off()
    message("Top CpGs plot saved.")
  }
  
  # Create SummarizedExperiment
  message("Creating SummarizedExperiment...")
  row_data <- dmc_results %>%
    tibble::column_to_rownames("cpgName")
  
  se_dmc <- mset[rownames(row_data), ]
  SummarizedExperiment::rowData(se_dmc) <- row_data
  SummarizedExperiment::metadata(se_dmc) <- list(
    dmc_analysis = list(
        comparison = paste(comparison_level, "vs", reference_level),
        lfc_cutoff = lfc_cutoff,
        p_adjust_cutoff = p_adjust,
        n_upregulated = num_up,
        n_downregulated = num_down,
        n_significant = num_sig,
        analysis_date = Sys.Date()
    )
  )
  
  message(sprintf("Created: %d CpGs x %d samples", nrow(se_dmc), ncol(se_dmc)))
  
  # Save SummarizedExperiment
  saveRDS(se_dmc, file.path(output_dir, paste0(prefix, ".RDS")))
  
  # MA plot
  if (plot_ma) {
    message("Creating MA plot...")
    create_ma_plot(
      results = dmc_results,
      output_dir = output_dir,
      prefix = paste0(prefix, "_MA"),
      lfc_cutoff = lfc_cutoff,
      p_adjust = p_adjust
    )
  }

  # Volcano plot
  if (plot_volcano) {
    message("Creating volcano plot...")
    create_volcano_plot(
      results = dmc_results,
      title = "Differentially Methylated CpGs",
      label_col = "cpgName",
      prefix = paste0(prefix, "_volcano"),
      log2FoldChange = "logFC",
      padj = "adj.P.Val",
      lfc_cutoff = lfc_cutoff,
      p_adjust = p_adjust,
      output_dir = output_dir
    )
  }
  
  # Summary file
  writeLines(
    c("=== DMC Analysis Summary ===",
      paste("Comparison:", comparison_level, "vs", reference_level),
      paste("Criteria: |logFC| >=", lfc_cutoff, ", padj <", p_adjust),
      "",
      paste("Total CpGs:", nrow(dmc_results)),
      paste("Significant:", num_sig),
      paste("Upregulated:", num_up),
      paste("Downregulated:", num_down)),
    file.path(output_dir, paste0(prefix, "_summary.txt"))
  )
  
  message("DMC Analysis complete!")
  
  return(list(
    se_dmc = se_dmc,
    dmc_results = dmc_results
  ))
}

# mset <- readRDS("C:/phD_data/dna_methylation/methylation_results/epicv1_epicv2_merged/EPICv2_EPICv1_merged_ratioSet.RDS")
# diff_dmc <- dmc_analysis(mset,
#                          annotation = NULL,
#                          lfc_cutoff = 0.2,
#                          p_adjust = 0.05,
#                          reference_level = "LOW",
#                          comparison_level = "HIGH",
#                          output_dir = "C:/phD_data/dna_methylation/methylation_results/dmc_analysis")
