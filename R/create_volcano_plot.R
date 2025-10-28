#' Create Volcano Plot from Differential Expression Results
#'
#' @param results Data frame with log2FoldChange, padj columns
#' @param title Plot title (default: "Differential Analysis")
#' @param selected_ids Feature names to highlight (NULL = auto-select top features)
#' @param label_col Column name for feature labels (default: "cpgName")
#' @param prefix Output filename prefix (default: "volcano_plot")
#' @param log2FoldChange Column name for log2 fold change (default: "logFC")
#' @param padj Column name for adjusted p-values (default: "adj.P.Val")
#' @param lfc_cutoff Log2 fold change cutoff (default: 0.2)
#' @param p_adjust Adjusted p-value cutoff (default: 0.05)
#' @param output_dir Output directory (default: "results")
#' @param max_labels Max features to auto-label per direction (default: 5)
#' @param plot_width Plot width in inches (default: 10)
#' @param plot_height Plot height in inches (default: 8)
#' @param xlim X-axis limits (NULL = auto)
#' @param ylim Y-axis limits (NULL = auto, must be ≥ 0)
#' @param save_pdf Save PDF (default: TRUE)
#' @param save_png Save PNG (default: TRUE)
#' @param save_svg Save SVG (default: TRUE)
#'
#' @return ggplot object
#' @export
create_volcano_plot <- function(results,
                                title = "Differential Analysis",
                                selected_ids = NULL,
                                label_col = "cpgName",
                                prefix = "volcano_plot",
                                log2FoldChange = "logFC",
                                padj = "adj.P.Val",
                                lfc_cutoff = 0.2,
                                p_adjust = 0.05,
                                output_dir = "results",
                                max_labels = 5,
                                plot_width = 10,
                                plot_height = 8,
                                xlim = NULL,
                                ylim = NULL,
                                save_pdf = TRUE,
                                save_png = TRUE,
                                save_svg = TRUE) {                             
  
  # Check EnhancedVolcano
  if (!requireNamespace("EnhancedVolcano", quietly = TRUE)) {
    stop(
      "Package 'EnhancedVolcano' is required for volcano plot generation.\n",
      "Install: BiocManager::install('EnhancedVolcano')",
      call. = FALSE
    )
  }
  
  # Validate required columns
  required_cols <- c(log2FoldChange, padj, label_col)
  missing <- setdiff(required_cols, colnames(results))
  if (length(missing) > 0) stop("Missing columns: ", paste(missing, collapse = ", "))
  
  # Validate parameters
  if (max_labels < 0) stop("max_labels must be non-negative")
  if (!is.null(xlim) && (length(xlim) != 2 || xlim[1] >= xlim[2])) {
    stop("xlim must be c(min, max) with min < max")
  }
  if (!is.null(ylim)) {
    if (length(ylim) != 2 || ylim[1] >= ylim[2]) stop("ylim must be c(min, max) with min < max")
    if (ylim[1] < 0) {
      message("Note: ylim[1] adjusted to 0")
      ylim[1] <- 0
    }
  }
  
  # Extract columns
  lfc <- results[[log2FoldChange]]
  pval <- results[[padj]]
  labels <- results[[label_col]]
  
  # Assign regulation status
  if (!"regulation" %in% colnames(results)) {
    results$regulation <- ifelse(
      pval < p_adjust & abs(lfc) > lfc_cutoff,
      ifelse(lfc > 0, "Upregulated", "Downregulated"),
      "Non-significant"
    )
  }
  
  # Create color mapping
  keyvals <- stats::setNames(
    ifelse(results$regulation == "Upregulated", "#E64B35FF",
           ifelse(results$regulation == "Downregulated", "#4DBBD5FF", "#95A5A6")),
    results$regulation
  )
  
  # Auto-select features
  if (is.null(selected_ids) && max_labels > 0) {
    sig <- pval < p_adjust & abs(lfc) > lfc_cutoff & !is.na(pval)
    
    top_down <- if (any(sig & lfc < 0)) {
      utils::head(labels[sig & lfc < 0][order(pval[sig & lfc < 0])], max_labels)
    } else character(0)
    
    top_up <- if (any(sig & lfc > 0)) {
      utils::head(labels[sig & lfc > 0][order(pval[sig & lfc > 0])], max_labels)
    } else character(0)
    
    selected_ids <- c(top_down, top_up)
  }
  
  # Calculate axis limits
  if (is.null(xlim)) {
    x_range <- range(lfc, na.rm = TRUE)
    xlim <- c(min(x_range[1] - 2, -lfc_cutoff - 2),
              max(x_range[2] + 2, lfc_cutoff + 2))
  }
  
  if (is.null(ylim)) {
    y_max <- max(-log10(pval[pval > 0]), na.rm = TRUE)
    ylim <- c(0, min(15, max(y_max + 1, -log10(p_adjust) + 1)))
  }
  
  # Create plot
  subtitle <- bquote('Cutoff: |LogFC| >' ~ .(lfc_cutoff) ~ ', ' ~ 
                     italic(P[adj]) ~ '<' ~ .(p_adjust))
  
  p <- EnhancedVolcano::EnhancedVolcano(
    results,
    lab = labels,
    x = log2FoldChange,
    y = padj,
    selectLab = selected_ids,
    title = title,
    subtitle = subtitle,
    pCutoff = p_adjust,
    FCcutoff = lfc_cutoff,
    pointSize = 5,
    labSize = 7,
    labCol = 'black',
    titleLabSize = 25,
    subtitleLabSize = 25,
    axisLabSize = 25,
    captionLabSize = 25,
    legendLabSize = 25,
    legendIconSize = 7.0,
    ylab = bquote(~-Log[10]~italic(P[adj])),
    xlab = bquote(~Log[2]~'Fold Change'),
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
  
  # Save plots
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  if (save_pdf) {
    pdf_file <- file.path(output_dir, paste0(prefix, ".pdf"))
    grDevices::pdf(pdf_file, width = plot_width, height = plot_height)
    print(p)
    grDevices::dev.off()
  }
  
  if (save_png) {
    png_file <- file.path(output_dir, paste0(prefix, ".png"))
    grDevices::png(png_file, width = plot_width, height = plot_height, units = "in", res = 500)
    print(p)
    grDevices::dev.off()
  }
  
  if (save_svg) {
    svg_file <- file.path(output_dir, paste0(prefix, ".svg"))
    grDevices::svg(svg_file, width = plot_width, height = plot_height)
    print(p)
    grDevices::dev.off()
  }

  message("Volcano plots saved.")
  
  return(p)
}