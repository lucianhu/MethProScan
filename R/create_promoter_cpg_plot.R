# Function to plot CpGs for a specific promoter
plot_promoter_cpgs <- function(promoter_id, 
                               cpg_map, 
                               mset, 
                               pheno,
                               n_cpgs = 10,
                               output_dir = "plots") {
  
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Get CpGs for this promoter
  cpg_list <- cpg_map$cpgName[cpg_map$promoterEnsemblId == promoter_id]
  gene_name <- unique(cpg_map$geneName[cpg_map$promoterEnsemblId == promoter_id])
  
  if (length(cpg_list) == 0) {
    message("No CpGs found for promoter: ", promoter_id)
    return(NULL)
  }
  
  n_plot <- min(n_cpgs, length(cpg_list))
  message(sprintf("Plotting %d CpGs for %s (%s)...", n_plot, gene_name, promoter_id))
  
  # Create plot
  png_file <- file.path(output_dir, paste0(gene_name, "_", promoter_id, "_cpgs.png"))
  grDevices::png(png_file, width = 14, height = 8, units = "in", res = 300)
  graphics::par(mfrow = c(2, 3), ps = 18)
  
  bval <- minfi::getBeta(mset)
  
  for (i in 1:n_plot) {
    minfi::plotCpg(
      bval,
      cpg = cpg_list[i],
      pheno = pheno$group,
      type = "categorical",
      measure = "beta",
      ylab = "Beta values"
    )
  }
  
  grDevices::dev.off()
  message("Plot saved: ", png_file)
  
  return(cpg_list)
}

# # Example: Plot PDE4D promoters
# pde4d_promoters <- custom_df %>%
#   dplyr::filter(geneName == "PDE4D", padj < 0.05) %>%
#   dplyr::arrange(padj) %>%
#   dplyr::pull(promoterEnsemblId)

# # Plot each significant PDE4D promoter
# for (promoter in pde4d_promoters) {
#   plot_promoter_cpgs(
#     promoter_id = promoter,
#     cpg_map = cpg_promoter_map,
#     mset = mset,
#     pheno = pheno,
#     n_cpgs = 10,
#     output_dir = "C:/phD_data/dna_methylation/methylation_results/dmr_analysis/promoter_plots"
#   )
# }

