#' Create Heatmap Plot of Most Variable Features
#'
#' Creates a heatmap visualization of the most variable methylation features with
#' genomic annotations and sample grouping information.
#'
#' @param m_corrected Matrix of batch-corrected M-values (rows = features, columns = samples)
#' @param phenotype Data frame containing phenotype/metadata for samples
#' @param cpgs_of_interest Optional vector of CpG probe indices. If NULL, automatically
#'   selects based on variance percentile
#' @param gr_range GRanges object or data frame with genomic annotations (CpG islands,
#'   promoters, enhancers) for features
#' @param output_dir Character string specifying output directory
#' @param prefix Character string for file name prefix
#' @param percentile Numeric percentile threshold (0-1) for selecting variable features.
#'   Default is 0.99
#' @param has_groups Logical indicating if samples have group labels. Default is FALSE
#' @param group_palette Named vector of colors for groups. Default is "black"
#' @param width Numeric width of output plots in inches. Default is 12
#' @param height Numeric height of output plots in inches. Default is 10
#' @param png_res Numeric resolution for PNG output in dpi. Default is 300
#'
#' @return Invisible heatmap object from ComplexHeatmap
#'
#' @details
#' The function:
#' \itemize{
#'   \item Centers and scales features (Z-score normalization)
#'   \item Selects most variable features based on percentile threshold
#'   \item Annotates features with genomic context (CpG islands, promoters, enhancers)
#'   \item Annotates samples with group and array type information
#'   \item Saves both PDF and PNG versions of the heatmap
#' }
#'
#' @note Requires ComplexHeatmap, grid, and dplyr packages
#'
#' @keywords internal
create_heatmap_plot <- function(m_corrected, 
                                phenotype, 
                                cpgs_of_interest = NULL, 
                                gr_range, 
                                output_dir, 
                                prefix,
                                percentile = 0.99, 
                                has_groups = FALSE, 
                                group_palette = "black",
                                width = 12, 
                                height = 10, 
                                png_res = 300) {

  # Check ComplexHeatmap
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    stop(
      "Package 'ComplexHeatmap' is required for heatmap generation.\n",
      "Install: BiocManager::install('ComplexHeatmap')",
      call. = FALSE
    )
  }
  
  # Output directory 
  plot_dir <- file.path(output_dir, "qc_plots")

  tryCatch({
    message("Creating heatmap of most variable features...")
    
    # Validate inputs
    if (!is.matrix(m_corrected)) stop("m_corrected must be a matrix")
    if (is.null(gr_range)) stop("gr_range is required for heatmap annotation")
         
    # Center and scale data by row (feature)
    zscore <- t(scale(t(m_corrected), center = TRUE, scale = TRUE))
    message("Zscore matrix: ", nrow(zscore), " x ", ncol(zscore))

    # Select features if not provided
    if (is.null(cpgs_of_interest)) {
      # Calculate the Standard Deviation (SD) for each feature across all samples
      sds <- apply(m_corrected, 1, FUN = stats::sd, na.rm = TRUE)      
     
      # Identify the most variable features
      cpgs_of_interest <- which(sds >= stats::quantile(sds, probs = percentile, na.rm = TRUE))
      message("Number of most variable features: ", length(cpgs_of_interest))
    }

    # Extract the matrix for the top variable features
    matrix_subset <- zscore[cpgs_of_interest, , drop = FALSE]
    gr_range_subset <- gr_range[cpgs_of_interest, , drop = FALSE] %>%
      dplyr::mutate(cpgName = rownames(matrix_subset)) %>%
      dplyr::select(cpgName, Is_CpG_Island, Is_Promoter, Is_Enhancer)

    # Handle NA or NaN values by removing affected rows
    matrix_subset <- matrix_subset[stats::complete.cases(matrix_subset), ]
    
    # Update gr_range_subset to match the filtered matrix
    gr_range_subset <- gr_range_subset[gr_range_subset$cpgName %in% rownames(matrix_subset), ]
    
    total_features <- nrow(matrix_subset)
    caption <- paste0("n = ", total_features)
    
    # Create annotation dataframe for columns (samples)
    annotation_df <- data.frame(
      Group = if (has_groups) phenotype$group else rep("All", ncol(matrix_subset)),
      Array_Type = if ("array_type" %in% names(phenotype)) phenotype$array_type else rep("All", ncol(matrix_subset))
    )

    rownames(annotation_df) <- colnames(matrix_subset)
    
    # Create annotation dataframe for rows (CpG features)
    annotation_row <- data.frame(
      CpG_Island = ifelse(gr_range_subset$Is_CpG_Island == TRUE, "Yes", "No"),
      Promoter = ifelse(gr_range_subset$Is_Promoter == TRUE, "Yes", "No"),
      Enhancer = ifelse(gr_range_subset$Is_Enhancer == TRUE, "Yes", "No"),
      row.names = gr_range_subset$cpgName
    )
    
    # Ensure the order matches matrix_subset
    annotation_row <- annotation_row[rownames(matrix_subset), , drop = FALSE]
    
    # Create annotation colors
    annotation_colors <- list(
      Group = if (has_groups) group_palette else c("All" = "black"),
      Array_Type = c("EPICv1" = "#3C5488FF", "EPICv2" = "#4DBBD5FF", "All" = "#95A5A6"),
      CpG_Island = c("Yes" = "orange", "No" = "#95A5A6"),
      Promoter = c("Yes" = "#E64B35FF", "No" = "#95A5A6"),
      Enhancer = c("Yes" = "#00A087FF", "No" = "#95A5A6")
    )
    
    # Define file paths for both PDF and PNG
    pdf_file <- file.path(plot_dir, paste0(prefix, "_heatmap_variable_features.pdf"))
    png_file <- file.path(plot_dir, paste0(prefix, "_heatmap_variable_features.png"))
    
    # Create the heatmap object
    heatmap_obj <- ComplexHeatmap::pheatmap(
      mat = matrix_subset,
      annotation_col = annotation_df,
      annotation_row = annotation_row,
      annotation_colors = annotation_colors,
      show_rownames = FALSE,
      show_colnames = TRUE,
      scale = "none",
      cluster_rows = TRUE,
      cluster_cols = TRUE,
      clustering_distance_rows = "euclidean",
      clustering_distance_cols = "euclidean",
      clustering_method = "complete",
      fontsize = 14,
      fontsize_col = 14,
      fontsize_row = 14,
      main = paste0("Top ", round((1 - percentile) * 100), "% Most Variable Features"),
      legend = TRUE,
      heatmap_legend_param = list(
        title = "Z-score"
      ),
      treeheight_row = 50,
      treeheight_col = 50
    )

    # Save as PDF
    grDevices::pdf(pdf_file, width = width, height = height)
    grid::grid.newpage()
    ComplexHeatmap::draw(heatmap_obj)
    grid::grid.text(
      caption, 
      x = grid::unit(0.95, "npc"),
      y = grid::unit(0.05, "npc"),
      just = c("right", "bottom"),
      gp = grid::gpar(fontsize = 12)
    )
    grDevices::dev.off()
    message("Heatmap saved to PDF: ", basename(pdf_file))
    
    # Save as PNG
    grDevices::png(png_file, width = width, height = height, units = "in", res = png_res)
    grid::grid.newpage()
    ComplexHeatmap::draw(heatmap_obj)
    grid::grid.text(
      caption, 
      x = grid::unit(0.95, "npc"),
      y = grid::unit(0.05, "npc"),
      just = c("right", "bottom"),
      gp = grid::gpar(fontsize = 12)
    )
    grDevices::dev.off()
    message("Heatmap saved to PNG: ", basename(png_file))
    
    message("Heatmap complete")
    invisible(heatmap_obj)
    
  }, error = function(e) {
    message("Warning: Could not create heatmap - ", e$message)
    invisible(NULL)
  })
}
