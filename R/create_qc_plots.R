# =====================================================
# QC Plots for Methylation Data Analysis
# =====================================================

#' Save QC Plot Helper Function
#' @param plot_dir Directory to save plots
#' @param filename Filename for the plot
#' @param expr Expression to evaluate for plotting
#' @param width Plot width
#' @param height Plot height
#' @param res Resolution
#' @param units Units for dimensions
#' @return NULL (invisibly)
#' @keywords internal
save_qc_plot <- function(plot_dir, filename, expr, width = 7, height = 5, res = 300, units = "in") {
  dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
  filepath <- file.path(plot_dir, filename)
  if (file.exists(filepath)) try(file.remove(filepath), silent = TRUE)
  grDevices::png(filepath, width = width, height = height, res = res, units = units)
  eval(expr, envir = parent.frame())
  grDevices::dev.off()
  invisible(NULL)
}

#' Clean Matrix for PCA/MDS
#' @param x Matrix to clean
#' @return Cleaned matrix with finite values only
#' @keywords internal
clean_matrix <- function(x) {
  x <- x[apply(x, 1, function(r) all(is.finite(r))), ]
  x <- x[, apply(x, 2, function(c) all(is.finite(c))), drop = FALSE]
  x
}

#' Select Top Variable Features
#' @param x Matrix (features x samples)
#' @param n Number of top variable features to keep
#' @return Filtered matrix
#' @keywords internal
select_top_var <- function(x, n = 5000) {
  n <- min(n, nrow(x))
  vars <- apply(x, 1, stats::var, na.rm = TRUE)
  x[order(vars, decreasing = TRUE)[seq_len(n)], , drop = FALSE]
}

#' Create MDS Plot with Sample Labels
#' @param m_values M-values matrix (rows = samples, columns = features)
#' @param title Plot title
#' @param plot_dir Output directory
#' @param filename Output filename
#' @param group_info Group information list
#' @return NULL (invisibly). MDS plot is saved as PNG file
#' @export
create_mds_plot <- function(m_values, title, plot_dir, filename, group_info) {
  save_qc_plot(plot_dir, filename, quote({
    # Compute MDS first to access coordinates
    mds <- limma::plotMDS(m_values, top = 1000, gene.selection = "common",
                   col = group_info$group_colors, pch = 16, main = title)
    
    # Add sample labels (samples are in columns)
    text(mds$x, mds$y, labels = colnames(m_values), pos = 3, cex = 0.7)
    
    # Add legend if groups exist
    if (group_info$has_groups) {
      legend("topright", legend = group_info$group_levels,
             col = group_info$group_palette, pch = 16, cex = 0.8)
    }
  }), width = 6.5, height = 5)
  
  invisible(NULL)
}

#' Create PCA Plot
#' @param data_matrix Data matrix (features x samples)
#' @param phenotype Phenotype data
#' @param title Plot title
#' @param plot_dir Output directory
#' @param filename Output filename
#' @param group_info Group information list
#' @param top_var_n Number of top variable features to use (default: 5000)
#' @return A data frame containing PCA results with PC1, PC2, PC3, and sample metadata
#' @export
create_pca_plot <- function(data_matrix, phenotype, title, plot_dir, filename, group_info,
                            top_var_n = 5000) {
  # Align phenotype rows to matrix columns (handles clean_matrix column drops)
  phenotype <- as.data.frame(phenotype)[colnames(data_matrix), , drop = FALSE]

  # Filter to top variable features
  data_matrix <- select_top_var(data_matrix, top_var_n)

  # Perform PCA (scale = FALSE: variance filter already selects informative probes)
  pca_result <- stats::prcomp(t(data_matrix), scale = FALSE, center = TRUE)

  n_pcs <- ncol(pca_result$x)

  # Create data frame
  pca_df <- data.frame(
    Sample = colnames(data_matrix),
    PC1 = pca_result$x[, 1],
    PC2 = pca_result$x[, 2],
    PC3 = if (n_pcs >= 3) pca_result$x[, 3] else rep(NA_real_, ncol(data_matrix)),
    Array_Type = if ("array_type" %in% names(phenotype)) phenotype$array_type else "All",
    Group = if (group_info$has_groups) phenotype$group else "All"
  )
  
  var_explained <- round(100 * pca_result$sdev^2 / sum(pca_result$sdev^2), 1)
  
  # Create and save plot directly
  p <- ggplot2::ggplot(pca_df, ggplot2::aes(x = PC1, y = PC2, color = Group, shape = Array_Type)) +
    ggplot2::geom_point(size = 3.5, alpha = 0.8) +
    ggrepel::geom_text_repel(ggplot2::aes(label = Sample), size = 3, max.overlaps = 20) + 
    ggplot2::labs(
      title = title,
      x = paste0("PC1 (", var_explained[1], "% variance)"),
      y = paste0("PC2 (", var_explained[2], "% variance)")
    ) +
    ggplot2::scale_color_manual(values = if (group_info$has_groups) group_info$group_palette else c("All" = "black")) +
    theme_custom() + 
    ggplot2::theme(legend.position = "right")
  
  # Save plot
  ggplot2::ggsave(
    filename = file.path(plot_dir, filename),
    plot = p,
    width = 9,
    height = 6,
    dpi = 500
  )
  
  invisible(pca_df)
}

#' Create 3D PCA Plot
#' @param pca_df PCA data frame
#' @param plot_dir Output directory
#' @param filename Output filename
#' @param title Plot title
#' @return NULL (invisibly). Interactive 3D plot is saved as HTML file
#' @export
create_3d_pca_plot <- function(pca_df, plot_dir, filename, title = "3D PCA Plot") {
  message("Creating 3D PCA plot...")
  tryCatch({
    symbols_list <- c("circle", "square", "diamond", "cross")
    
    p_3d <- plotly::plot_ly(
      data = pca_df,
      x = ~PC1, y = ~PC2, z = ~PC3,
      color = ~Group,
      symbol = ~Array_Type,
      symbols = symbols_list,
      type = "scatter3d",
      mode = "markers+text",
      text = ~Sample,
      marker = list(size = 6)
    ) |>
      plotly::layout(title = title)
    
    # Save interactive HTML (remove old file first to avoid Windows file lock)
    html_path <- file.path(plot_dir, filename)
    if (file.exists(html_path)) try(file.remove(html_path), silent = TRUE)
    htmlwidgets::saveWidget(
      p_3d,
      html_path,
      selfcontained = FALSE
    )
    message("3D PCA plot saved")
  }, error = function(e) {
    message("Warning: Could not create 3D PCA plot - ", e$message)
  })
  
  invisible(NULL)
}

#' Create t-SNE Plot
#' @param data_matrix Data matrix (features x samples)
#' @param phenotype Phenotype data
#' @param title Plot title
#' @param plot_dir Output directory
#' @param filename Output filename
#' @param group_info Group information list
#' @param seed Random seed for reproducibility
#' @param top_var_n Number of top variable features to use (default: 5000)
#' @return NULL (invisibly). t-SNE plot is saved as PNG file
#' @export
create_tsne_plot <- function(data_matrix, phenotype, title, plot_dir, filename, group_info, seed = 42,
                             top_var_n = 5000) {
  # Align phenotype rows to matrix columns
  phenotype <- as.data.frame(phenotype)[colnames(data_matrix), , drop = FALSE]

  # Filter to top variable features
  data_matrix <- select_top_var(data_matrix, top_var_n)

  n_samples <- ncol(data_matrix)
  perplexity_val <- max(1, min(30, floor((n_samples - 1) / 3)))

  set.seed(seed)
  tsne_result <- Rtsne::Rtsne(
    t(data_matrix),
    dims = 2,
    perplexity = perplexity_val,
    check_duplicates = FALSE,
    pca = TRUE,
    theta = 0.5
  )

  tsne_df <- data.frame(
    Sample = colnames(data_matrix),
    tSNE1 = tsne_result$Y[, 1],
    tSNE2 = tsne_result$Y[, 2],
    Array_Type = if ("array_type" %in% names(phenotype)) phenotype$array_type else "All",
    Group = if (group_info$has_groups) phenotype$group else "All"
  )
  
  # Create and save plot
  p <- ggplot2::ggplot(tsne_df, ggplot2::aes(x = tSNE1, y = tSNE2, color = Group, shape = Array_Type)) +
    ggplot2::geom_point(size = 3.5, alpha = 0.8) +
    ggrepel::geom_text_repel(ggplot2::aes(label = Sample), size = 3, max.overlaps = 20) +
    ggplot2::labs(
      title = title,
      x = "t-SNE 1",
      y = "t-SNE 2"
    ) +
    ggplot2::scale_color_manual(values = if (group_info$has_groups) group_info$group_palette else c("All" = "black")) +
    theme_custom() +
    ggplot2::theme(legend.position = "right")
  
  ggplot2::ggsave(
    filename = file.path(plot_dir, filename),
    plot = p,
    width = 9,
    height = 6,
    dpi = 500
  )
  
  invisible(NULL)
}

#' Create UMAP Plot
#' @param data_matrix Data matrix (features x samples)
#' @param phenotype Phenotype data
#' @param title Plot title
#' @param plot_dir Output directory
#' @param filename Output filename
#' @param group_info Group information list
#' @param seed Random seed for reproducibility
#' @param top_var_n Number of top variable features to use (default: 5000)
#' @return NULL (invisibly). UMAP plot is saved as PNG file
#' @export
create_umap_plot <- function(data_matrix, phenotype, title, plot_dir, filename, group_info, seed = 42,
                             top_var_n = 5000) {
  if (!requireNamespace("uwot", quietly = TRUE)) {
    message("Package 'uwot' required for UMAP. Install: install.packages('uwot'). Skipping.")
    return(invisible(NULL))
  }

  # Align phenotype rows to matrix columns
  phenotype <- as.data.frame(phenotype)[colnames(data_matrix), , drop = FALSE]

  # Filter to top variable features
  data_matrix <- select_top_var(data_matrix, top_var_n)

  n_neighbors <- max(2, min(15, ncol(data_matrix) - 1))
  set.seed(seed)
  umap_result <- uwot::umap(
    t(data_matrix),
    n_neighbors = n_neighbors,
    n_components = 2,
    metric = "euclidean"
  )

  umap_df <- data.frame(
    Sample = colnames(data_matrix),
    UMAP1 = umap_result[, 1],
    UMAP2 = umap_result[, 2],
    Array_Type = if ("array_type" %in% names(phenotype)) phenotype$array_type else "All",
    Group = if (group_info$has_groups) phenotype$group else "All"
  )

  p <- ggplot2::ggplot(umap_df, ggplot2::aes(x = UMAP1, y = UMAP2, color = Group, shape = Array_Type)) +
    ggplot2::geom_point(size = 3.5, alpha = 0.8) +
    ggrepel::geom_text_repel(ggplot2::aes(label = Sample), size = 3, max.overlaps = 20) +
    ggplot2::labs(title = title, x = "UMAP 1", y = "UMAP 2") +
    ggplot2::scale_color_manual(
      values = if (group_info$has_groups) group_info$group_palette else c("All" = "black")
    ) +
    theme_custom() +
    ggplot2::theme(legend.position = "right")

  ggplot2::ggsave(
    filename = file.path(plot_dir, filename),
    plot = p,
    width = 9,
    height = 6,
    dpi = 500
  )

  invisible(NULL)
}

# =====================================================
# MAIN QC PLOTTING FUNCTION
# =====================================================

#' Generate and Save QC Plots
#'
#' @param MSet_raw Raw MethylSet
#' @param MSet_norm Normalized MethylSet
#' @param detection_p Matrix of detection p-values
#' @param qc QC metrics from getQC()
#' @param MSet_filtered Filtered MethylSet after QC
#' @param prefix Method prefix
#' @param output_dir Output directory
#' @param sample_qc_threshold Mean detection p-value threshold for samples (default: 0.05)
#' @param probe_pval_threshold Detection p-value threshold (default: 0.01)
#' @export
qc_plots <- function(MSet_raw, 
                    MSet_norm, 
                    detection_p, 
                    qc, 
                    MSet_filtered, 
                    prefix, 
                    output_dir, 
                    sample_qc_threshold = 0.05, 
                    probe_pval_threshold = 0.01) {
  
  # Setup
  phenotype <- minfi::pData(MSet_raw)
  group_info <- setup_group_colors(phenotype)
  
  # Create output directory
  plot_dir <- file.path(output_dir, "qc_plots")
  dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)  
 
  # QC metrics
  save_qc_plot(plot_dir, sprintf("%s_qc_metrics.png", prefix),
            quote(minfi::plotQC(qc)))
  
  # Mean detection p-values
  save_qc_plot(plot_dir, sprintf("%s_mean_detection.png", prefix), quote({
    par(ps = 12, mar = c(7, 4, 4, 2) + 0.1)
    barplot(colMeans(detection_p), las = 2, cex.names = 0.7, 
            ylab = "Mean detection p-values", main = "Sample Quality")
    abline(h = sample_qc_threshold, col = "#DC0000FF", lty = 2, lwd = 2)
    legend("topright", sprintf("Threshold = %.2f", sample_qc_threshold),
           col = "#DC0000FF", lty = 2, lwd = 2, cex = 0.8)
  }))
  
  # Detection p-value distribution
  save_qc_plot(plot_dir, sprintf("%s_detection_dist.png", prefix), quote({
    par(ps = 14, mar = c(10, 4, 4, 2) + 0.1)
    boxplot(as.list(as.data.frame(detection_p)), las = 2, cex.names = 0.7,
            ylab = "Detection p-values", main = "Detection P-value Distribution",
            col = if (group_info$has_groups) group_info$group_colors else "lightblue",
            outline = TRUE, outcol = if (group_info$has_groups) group_info$group_colors else "lightblue",
            outpch = 16, outcex = 0.6)
    abline(h = probe_pval_threshold, col = "#DC0000FF", lty = 2, lwd = 2)
    
    if (group_info$has_groups) {
      legend("topright", 
             legend = c(group_info$group_levels, sprintf("Threshold = %.2f", probe_pval_threshold)),
             col = c(group_info$group_palette, "#DC0000FF"),
             pch = c(rep(15, group_info$n_groups), NA),
             lty = c(rep(NA, group_info$n_groups), 2),
             lwd = c(rep(NA, group_info$n_groups), 2),
             cex = 0.8)
    } else {
      legend("topright", sprintf("Threshold = %.2f", probe_pval_threshold),
             col = "#DC0000FF", lty = 2, lwd = 2, cex = 0.8)
    }
  }), width = 10, height = 7)
  
  # Density plots
  save_qc_plot(plot_dir, sprintf("%s_density_raw.png", prefix), quote({
    if (group_info$has_groups) {
      minfi::densityPlot(minfi::getBeta(MSet_raw), sampGroups = phenotype$group, main = "Raw",
                  legend = TRUE, col = group_info$group_palette)
    } else {
      minfi::densityPlot(minfi::getBeta(MSet_raw), main = "Raw")
    }
  }))

  save_qc_plot(plot_dir, sprintf("%s_density_norm.png", prefix), quote({
    if (group_info$has_groups) {
      minfi::densityPlot(minfi::getBeta(MSet_norm), sampGroups = phenotype$group,
                 main = sprintf("%s Normalized", prefix), legend = TRUE,
                 col = group_info$group_palette)
    } else {
      minfi::densityPlot(minfi::getBeta(MSet_norm), main = sprintf("%s Normalized", prefix))
    }
  }))
  
  # ===== DIMENSIONAL REDUCTION PLOTS =====
     
  # MDS plots
  create_mds_plot(
    m_values = minfi::getM(MSet_norm), 
    title = "Before Filtering", 
    plot_dir = plot_dir, 
    filename = sprintf("%s_mds_before.png", prefix), 
    group_info = group_info
  )
  
  create_mds_plot(
    m_values = minfi::getM(MSet_filtered), 
    title = "After Filtering", 
    plot_dir = plot_dir, 
    filename = sprintf("%s_mds_after.png", prefix), 
    group_info = group_info
  )
  
  # PCA plot
  message("Creating PCA plot...")
  m_values <- minfi::getM(MSet_filtered)
  m_clean <- clean_matrix(m_values)
  pca_df <- create_pca_plot(
    data_matrix = m_clean,
    phenotype = phenotype,
    title = "PCA of Methylation Data",
    plot_dir = plot_dir,
    filename = paste0(prefix, "_pca_plot.png"),
    group_info = group_info
  )
  
  # 5. 3D PCA plot
  create_3d_pca_plot(
    pca_df = pca_df,
    plot_dir = plot_dir,
    filename = paste0(prefix, "_pca_3d.html"),
    title = "3D PCA of Methylation Data"
  ) 
  
  # 6. t-SNE plot
  message("Creating t-SNE plot...")
  create_tsne_plot(
    data_matrix = m_clean,
    phenotype = phenotype,
    title = "t-SNE of Methylation Data",
    plot_dir = plot_dir,
    filename = paste0(prefix, "_tsne_plot.png"),
    group_info = group_info
  )

  # 7. UMAP plot
  message("Creating UMAP plot...")
  create_umap_plot(
    data_matrix = m_clean,
    phenotype = phenotype,
    title = "UMAP of Methylation Data",
    plot_dir = plot_dir,
    filename = paste0(prefix, "_umap_plot.png"),
    group_info = group_info
  )

  message("QC plots saved to: ", plot_dir)
  invisible(NULL)
}

#' Generate QC Plots for Merged Dataset
#'
#' This function generates comprehensive quality control plots for merged methylation
#' datasets, including beta value distributions, MDS, PCA, t-SNE, correlation heatmaps,
#' and feature-specific visualizations.
#'
#' @param beta Matrix of beta values (rows = CpG sites, columns = samples)
#' @param m_values Matrix of M-values (rows = CpG sites, columns = samples)
#' @param phenotype Data frame containing phenotype/metadata for samples
#' @param m_corrected Optional matrix of batch-corrected M-values. Default is NULL
#' @param output_dir Character string specifying the output directory for plots
#' @param prefix Character string for file name prefix
#' @param gr_range Optional GRanges object or data frame containing genomic annotation 
#'   for CpG sites (e.g., CpG islands, promoters, enhancers). Required for heatmap 
#'   annotation. Default is NULL
#' @param percentile_threshold Numeric value between 0 and 1 specifying the percentile 
#'   threshold for selecting most variable features in heatmap. Default is 0.99
#'
#' @return NULL (invisibly). Plots are saved to disk in the specified output directory
#'
#' @details
#' The function creates the following plots:
#' \itemize{
#'   \item Beta value distribution histogram and density plots
#'   \item MDS plots (original and batch-corrected if available)
#'   \item PCA plots with variance explained (2D and 3D interactive)
#'   \item t-SNE plots for dimensionality reduction
#'   \item Sample correlation heatmap
#'   \item Probe-wise variance distribution
#'   \item Heatmap of most variable features (if gr_range provided)
#' }
#'
#' @note
#' \itemize{
#'   \item Requires the following packages: ggplot2, ggrepel, limma, Rtsne, 
#'     ComplexHeatmap, plotly, grid, htmlwidgets, dplyr
#'   \item If phenotype contains a 'group' column, plots will be colored by group
#'   \item If phenotype contains an 'array_type' column, platform differences will be shown
#'   \item Creates a 'qc_plots' subdirectory in output_dir
#' }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' qc_plots_merged(
#'   beta = beta_matrix,
#'   m_values = m_matrix,
#'   phenotype = sample_metadata,
#'   m_corrected = corrected_m_matrix,
#'   output_dir = "./results",
#'   prefix = "merged_analysis",
#'   percentile_threshold = 0.99
#' )
#' }
qc_plots_merged <- function(beta, 
                            m_values, 
                            phenotype,
                            m_corrected = NULL,
                            output_dir, 
                            prefix,
                            gr_range = NULL,
                            percentile_threshold = 0.99) {
  
  # Setup
  group_info <- setup_group_colors(phenotype)
  
  # Create output directory
  plot_dir <- file.path(output_dir, "qc_plots")
  dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
  
  message("\n=== Generating Merged Dataset QC Plots ===")
  
  # Beta value distribution
  message("Creating beta value distribution plots...")
  save_qc_plot(
    plot_dir,
    paste0(prefix, "_beta_distribution.png"),
    quote({
      par(mfrow = c(1, 2))
      hist(beta, breaks = 100, main = "Beta Value Distribution",
           xlab = "Beta values", col = "#4DBBD5FF", border = "#3C5488FF")
      
      if ("array_type" %in% colnames(phenotype)) {
        plot(density(beta[, phenotype$array_type == "EPICv1"], na.rm = TRUE),
             main = "Beta Density by Platform", xlab = "Beta values",
             col = "#3C5488FF", lwd = 2, ylim = c(0, max(density(beta[, phenotype$array_type == "EPICv1"], na.rm = TRUE)$y)))
        lines(density(beta[, phenotype$array_type == "EPICv2"], na.rm = TRUE),
              col = "#4DBBD5FF", lwd = 2)
        legend("topleft", legend = c("EPICv1", "EPICv2"),
               col = c("#3C5488FF", "#4DBBD5FF"), lwd = 2)
      } else {
        plot(density(beta, na.rm = TRUE), main = "Beta Density",
             xlab = "Beta values", col = "#3C5488FF", lwd = 2)
      }
    }),
    width = 10,
    height = 5
  )
  
  # Sample correlation heatmap
  message("Creating correlation heatmap...")
  save_qc_plot(
    plot_dir,
    paste0(prefix, "_correlation_heatmap.png"),
    quote({
      par(mar = c(10, 4, 4, 8), ps = 10)
      sample_cor <- cor(beta, use = "pairwise.complete.obs")
      heatmap(
        sample_cor, 
        main = "Sample Correlation Heatmap",
        col = colorRampPalette(c("#3C5488FF", "white", "#DC0000FF"))(100)
      )
    }),
    width = 12,
    height = 10
  )
  
  # Probe variance plot
  message("Creating probe variance plot...")
  save_qc_plot(
    plot_dir,
    paste0(prefix, "_probe_variance.png"),
    quote({
      probe_vars <- apply(beta, 1, var, na.rm = TRUE)
      plot(
        sort(probe_vars), 
        main = "Probe-wise Variance Distribution",
        xlab = "Probe rank", 
        ylab = "Variance", 
        type = "l", 
        lwd = 2
      )
      abline(
        h = quantile(probe_vars, c(0.5, 0.75, 0.95), na.rm = TRUE),
        col = c("#3C5488FF", "orange", "#DC0000FF"), 
        lty = 2
      )
      legend(
        "topleft",
        legend = c("50th percentile", "75th percentile", "95th percentile"),
        col = c("#3C5488FF", "orange", "#DC0000FF"), 
        lty = 2,
        bty = "n"
      )
    }),
    width = 7,
    height = 5
  )
  
  # ===== BEFORE BATCH CORRECTION PLOTS =====
  message("Creating before batch correction plots...")
  
  # MDS plot - before batch correction
  create_mds_plot(
    m_values = m_values, 
    title = "MDS Plot: Before Batch Correction", 
    plot_dir = plot_dir, 
    filename = paste0(prefix, "_mds_before_batch_corrected.png"), 
    group_info = group_info
  )
  
  # PCA plot - before batch correction
  m_clean <- clean_matrix(m_values)
  pca_df <- create_pca_plot(
    data_matrix = m_clean, 
    phenotype = phenotype, 
    title = "PCA of Methylation Data (Before Batch Correction)", 
    plot_dir = plot_dir, 
    filename = paste0(prefix, "_pca_plot_before_batch_corrected.png"), 
    group_info = group_info
  )
  
  # 3D PCA - before batch correction
  create_3d_pca_plot(
    pca_df = pca_df, 
    plot_dir = plot_dir, 
    filename = paste0(prefix, "_pca_3d_before_batch_corrected.html"),
    title = "3D PCA - Before Batch Correction"
  )
  
  # t-SNE plot - before batch correction
  create_tsne_plot(
    data_matrix = m_clean,
    phenotype = phenotype,
    title = "t-SNE of Methylation Data (Before Batch Correction)",
    plot_dir = plot_dir,
    filename = paste0(prefix, "_tsne_plot_before_batch_corrected.png"),
    group_info = group_info
  )

  # UMAP - before batch correction
  create_umap_plot(
    data_matrix = m_clean,
    phenotype = phenotype,
    title = "UMAP of Methylation Data (Before Batch Correction)",
    plot_dir = plot_dir,
    filename = paste0(prefix, "_umap_plot_before_batch_corrected.png"),
    group_info = group_info
  )

  # ===== BATCH-CORRECTED PLOTS (if applicable) =====
  if (!is.null(m_corrected)) {
    message("Creating batch-corrected plots...")
    
    # Clean corrected matrix
    m_corrected_clean <- clean_matrix(m_corrected)
    
    # MDS plot - batch corrected
    create_mds_plot(
      m_values = m_corrected_clean, 
      title = "MDS Plot: Batch Corrected", 
      plot_dir = plot_dir, 
      filename = paste0(prefix, "_mds_batch_corrected.png"), 
      group_info = group_info
    )
    
    # PCA plot - batch corrected
    pca_df_corrected <- create_pca_plot(
      data_matrix = m_corrected_clean, 
      phenotype = phenotype, 
      title = "PCA of Methylation Data (Batch Corrected)", 
      plot_dir = plot_dir, 
      filename = paste0(prefix, "_pca_plot_batch_corrected.png"), 
      group_info = group_info
    )
    
    # 3D PCA - batch corrected
    create_3d_pca_plot(
      pca_df = pca_df_corrected, 
      plot_dir = plot_dir, 
      filename = paste0(prefix, "_pca_3d_batch_corrected.html"),
      title = "3D PCA - Batch Corrected"
    )
    
    # t-SNE plot - batch corrected
    create_tsne_plot(
      data_matrix = m_corrected_clean,
      phenotype = phenotype,
      title = "t-SNE of Methylation Data (Batch Corrected)",
      plot_dir = plot_dir,
      filename = paste0(prefix, "_tsne_plot_batch_corrected.png"),
      group_info = group_info
    )

    # UMAP - batch corrected
    create_umap_plot(
      data_matrix = m_corrected_clean,
      phenotype = phenotype,
      title = "UMAP of Methylation Data (Batch Corrected)",
      plot_dir = plot_dir,
      filename = paste0(prefix, "_umap_plot_batch_corrected.png"),
      group_info = group_info
    )
  }
  
  # Heatmap of most variable features
  if (!is.null(m_corrected) && !is.null(gr_range)) {
    message("Creating heatmap of variable features...")
    create_heatmap_plot(
      m_corrected = m_corrected,
      phenotype = phenotype,
      gr_range = gr_range,
      output_dir = output_dir,
      prefix = prefix,
      percentile = percentile_threshold,
      has_groups = group_info$has_groups,
      group_palette = group_info$group_palette
    )
  }

  message("QC plots saved to: ", plot_dir)
  invisible(NULL)
}
