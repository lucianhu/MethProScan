#' Draw MA Plot from Limma Results
#'
#' @param results Data frame with logFC, AveExpr, and adj.P.Val columns
#' @param output_dir Output directory (default: "results")
#' @param prefix File prefix (default: "limma")
#' @param lfc_cutoff Log fold change threshold (default: 0.2)
#' @param p_adjust Adjusted p-value threshold (default: 0.05)
#' @param title Plot title (default: "MA Plot")
#' @param width Plot width in inches (default: 8)
#' @param height Plot height in inches (default: 6)
#' @param dpi PNG resolution (default: 300)
#'
#' @return ggplot object
#' @export
create_ma_plot <- function(results,
                         output_dir = "results",
                         prefix = "limma",
                         lfc_cutoff = 0.2,
                         p_adjust = 0.05,
                         title = "MA Plot",
                         width = 8,
                         height = 6,
                         dpi = 300) {  
 
  # Create regulation column if it doesn't exist
  if (!"regulation" %in% colnames(results)) {
    results$regulation <- ifelse(
      results$adj.P.Val < p_adjust & abs(results$logFC) > lfc_cutoff,
      ifelse(results$logFC > 0, "Upregulated", "Downregulated"),
      "Non-significant"
    )
  }
  
  # Create plot
  p <- ggplot2::ggplot(results, ggplot2::aes(x = AveExpr, y = logFC, color = regulation)) +
    ggplot2::geom_point(alpha = 0.5, size = 1.5) +
    ggplot2::scale_color_manual(values = c(
      Downregulated = "#4DBBD5FF",
      `Non-significant` = "#95A5A6", 
      Upregulated = "#E64B35FF"
    )) +
    ggplot2::geom_hline(yintercept = c(-lfc_cutoff, lfc_cutoff), 
               linetype = "dashed", color = "black") +
    ggplot2::labs(title = title, x = "Average Expression (log2)", 
         y = "log2 Fold Change", color = "Regulation") +
    theme_custom() + 
    ggplot2::theme(legend.position = "right") 
  
  # Save plot
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  pdf_file <- file.path(output_dir, paste0(prefix, "_MA_plot.pdf"))
  png_file <- file.path(output_dir, paste0(prefix, "_MA_plot.png"))
  
  ggplot2::ggsave(pdf_file, p, width = width, height = height)
  ggplot2::ggsave(png_file, p, width = width, height = height, dpi = dpi)
  
  message("MA plots saved.")
  
  return(p)
}