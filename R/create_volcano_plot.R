#' Create Volcano Plot from Differential Expression Results
#'
#' @param results Data frame with log2FoldChange, padj columns
#' @param title Plot title (default: "Differential Analysis")
#' @param selected_ids Feature names to highlight (NULL = auto-select top features)
#' @param label_col Column name for feature labels (default: "cpgName")
#' @param filename Output filename without extension (default: \code{"volcano_plot"}).
#' @param lfc_col Column name for log fold change (default: "beta_diff")
#' @param padj_col Column name for adjusted p-values (default: "adj.P.Val")
#' @param lfc_cutoff Log2 fold change cutoff (default: 0.2)
#' @param fdr_cutoff FDR threshold (default: 0.05)
#' @param output_dir Output directory (default: \code{"results"}).
#' @param pointSize Point size for plot (default: 0.5)
#' @param max_labels Max features to auto-label per direction (default: 5)
#' @param width Plot width in mm (default: 290).
#' @param height Plot height in mm (default: 200).
#' @param dpi Resolution in DPI for PNG output (default: 500).
#' @param formats Vector of output formats (default: \code{c("png", "pdf")}).
#' @param xlim X-axis limits (NULL = auto)
#' @param ylim Y-axis limits (NULL = auto, must be ≥ 0)
#' @param xlab X-axis label (default: log2 Fold Change)
#' @param ylab Y-axis label (default: -log10 adjusted P-value)
#'
#' @return ggplot object, invisibly
#' @export
create_volcano_plot <- function(results,
                                title = "Differential Analysis",
                                selected_ids = NULL,
                                label_col = "cpgName",
                                filename = "volcano_plot",
                                lfc_col = "beta_diff",
                                padj_col = "adj.P.Val",
                                lfc_cutoff = 0.2,
                                fdr_cutoff = 0.05,
                                output_dir = "results",
                                pointSize = 0.5,
                                max_labels = 5,
                                width = 290,
                                height = 200,
                                dpi = 500,
                                formats = c("png", "pdf"),
                                xlim = NULL,
                                ylim = NULL,
                                xlab = bquote(~Log[2] ~ "Fold Change"),
                                ylab = bquote(~-Log[10] ~ italic(P[adj]))) {
  
  # Check EnhancedVolcano
  if (!requireNamespace("EnhancedVolcano", quietly = TRUE)) {
    stop(
      "Package 'EnhancedVolcano' is required for volcano plot generation.\n",
      "Install: BiocManager::install('EnhancedVolcano')",
      call. = FALSE
    )
  }
  
  # Validate columns
  missing <- setdiff(c(lfc_col, padj_col, label_col), colnames(results))
  if (length(missing) > 0) stop("Missing columns: ", paste(missing, collapse = ", "))
  
  # Validate parameters
  if (max_labels < 0) stop("max_labels must be non-negative")
  if (!is.null(xlim) && (length(xlim) != 2 || xlim[1] >= xlim[2])) {
    stop("xlim must be c(min, max) with min < max")
  }
  if (!is.null(ylim)) {
    if (length(ylim) != 2 || ylim[1] >= ylim[2]) stop("ylim must be c(min, max)")
    if (ylim[1] < 0) { message("Note: ylim[1] adjusted to 0"); ylim[1] <- 0 }
  }
  
  # Extract columns
  lfc <- results[[lfc_col]]
  pval <- results[[padj_col]]
  labels <- results[[label_col]]
  
  # Add regulation status
  if (!"regulation" %in% colnames(results)) {
    results$regulation <- ifelse(pval < fdr_cutoff & abs(lfc) > lfc_cutoff,
                                  ifelse(lfc > 0, "Hypermethylated", "Hypomethylated"),
                                  "Non-significant")
  }
  
  # Color mapping
  keyvals <- stats::setNames(
    ifelse(results$regulation == "Hypermethylated", "#E64B35FF",
           ifelse(results$regulation == "Hypomethylated", "#4DBBD5FF", "#95A5A6")),
    results$regulation
  )
  
  # Auto-select features
  if (is.null(selected_ids)) {
    selected_ids <- if (max_labels > 0) {
      sig <- pval < fdr_cutoff & abs(lfc) > lfc_cutoff & !is.na(pval)
      c(
        if (any(sig & lfc < 0)) utils::head(labels[sig & lfc < 0][order(pval[sig & lfc < 0])], max_labels) else character(0),
        if (any(sig & lfc > 0)) utils::head(labels[sig & lfc > 0][order(pval[sig & lfc > 0])], max_labels) else character(0)
      )
    } else character(0)
  }
  
  # Auto axis limits
  if (is.null(xlim)) {
    x_range <- range(lfc, na.rm = TRUE)
    xlim <- c(min(x_range[1] - 2, -lfc_cutoff - 2), max(x_range[2] + 2, lfc_cutoff + 2))
  }
  if (is.null(ylim)) {
    y_max <- max(-log10(pval[pval > 0]), na.rm = TRUE)
    ylim <- c(0, min(15, max(y_max + 1, -log10(fdr_cutoff) + 1)))
  }
  
  # Create plot
  p <- EnhancedVolcano::EnhancedVolcano(
    results,
    lab = labels,
    x = lfc_col,
    y = padj_col,
    selectLab = selected_ids,
    title = title,
    subtitle = bquote('Cutoff: |' * .(gsub("_", " ", lfc_col)) * '| >' ~ .(lfc_cutoff) ~ 
                      ', ' ~ italic(P[adj]) ~ '<' ~ .(fdr_cutoff)),
    pCutoff = fdr_cutoff,
    FCcutoff = lfc_cutoff,
    pointSize = 0.5,
    labSize = 7,
    labCol = 'black',
    titleLabSize = 25,
    subtitleLabSize = 25,
    axisLabSize = 25,
    captionLabSize = 25,
    legendLabSize = 25,
    legendIconSize = 7.0,
    ylab = ylab,
    xlab = xlab,
    colAlpha = 0.8,
    border = 'full',
    borderWidth = 1.5,
    gridlines.major = FALSE,
    gridlines.minor = FALSE,
    legendPosition = 'right',
    drawConnectors = TRUE,
    widthConnectors = 2.0,
    colConnectors = 'black',
    arrowheads = TRUE,
    max.overlaps = 100,
    colCustom = keyvals,
    xlim = xlim,
    ylim = ylim
  )
  
  save_plot(
    plot = p, filename = filename, output_dir = output_dir,
    width = width, height = height, dpi = dpi, formats = formats
  )

  invisible(p)
}