#' Draw MA Plot from Limma Results
#'
#' @param results Data frame with differential methylation results
#' @param filename Output filename without extension (default: \code{"ma_plot"}).
#' @param output_dir Output directory (default: \code{"results"}).
#' @param lfc_col Column name for beta difference / fold change (default: "beta_diff")
#' @param avg_col Column name for average expression (default: "AveExpr")
#' @param padj_col Column name for adjusted p-value (default: "adj.P.Val")
#' @param lfc_cutoff Beta difference threshold for significance (default: 0.2)
#' @param fdr_cutoff FDR threshold for significance (default: 0.05)
#' @param ylab Y-axis label (default: log2 Fold Change expression)
#' @param title Plot title (default: "MA Plot")
#' @param width Plot width in mm (default: 290).
#' @param height Plot height in mm (default: 200).
#' @param dpi Resolution in DPI for PNG output (default: 500).
#' @param formats Vector of output formats (default: \code{c("png", "pdf")}).
#' @return ggplot object, invisibly
#' @importFrom rlang .data
#' @export
create_ma_plot <- function(results,
                           filename = "ma_plot",
                           output_dir = "results",
                           lfc_col = "beta_diff",
                           avg_col = "AveExpr",
                           padj_col = "adj.P.Val",
                           lfc_cutoff = 0.2,
                           fdr_cutoff = 0.05,
                           ylab = bquote(~Log[2] ~ "Fold Change"),
                           title = "MA Plot",
                           width = 290,
                           height = 200,
                           dpi = 500,
                           formats = c("png", "pdf")) {

  # Create regulation column if not already present
  if (!"regulation" %in% colnames(results)) {
    results$regulation <- ifelse(
      results[[padj_col]] < fdr_cutoff & abs(results[[lfc_col]]) > lfc_cutoff,
      ifelse(results[[lfc_col]] > 0, "Hypermethylated", "Hypomethylated"),
      "Non-significant"
    )
  }

  p <- ggplot2::ggplot(
    results,
    ggplot2::aes(x = .data[[avg_col]], y = .data[[lfc_col]], color = .data$regulation)
  ) +
    ggplot2::geom_point(alpha = 0.5, size = 1.5) +
    ggplot2::scale_color_manual(values = c(
      Hypomethylated = "#4DBBD5FF",
      `Non-significant` = "#95A5A6",
      Hypermethylated = "#E64B35FF"
    )) +
    ggplot2::geom_hline(
      yintercept = c(-lfc_cutoff, lfc_cutoff),
      linetype = "dashed", color = "black"
    ) +
    ggplot2::labs(
      title = title,
      x = "Average Expression (log2)",
      y = ylab,
      color = "Regulation"
    ) +
    theme_custom() +
    ggplot2::theme(legend.position = "right")

  save_plot(
    plot = p, filename = filename, output_dir = output_dir,
    width = width, height = height, dpi = dpi, formats = formats
  )

  invisible(p)
}
