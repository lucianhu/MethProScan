#' Create a Pheatmap from a Pre-built Matrix and Annotations
#'
#' Low-level heatmap function. Aligns \code{phenotype} to matrix columns,
#' builds annotation colours, and saves the pheatmap output.
#'
#' @param matrix Numeric matrix (promoters x samples) with row names.
#' @param annotation_row Data frame for row annotations; row names must match
#'   \code{rownames(matrix)}. Supported columns: \code{Regulation},
#'   \code{Relation_to_Island}.
#' @param phenotype Data frame with \code{sample} and \code{group} columns.
#' @param filename Output filename without extension (default: \code{"heatmap"}).
#' @param output_dir Output directory (default: \code{"plots"}).
#' @param base_colors Color palette (default: \code{get_base_colors()}).
#' @param title Plot title (default: \code{NULL}).
#' @param title_legend Legend title shown above the colour scale
#'   (default: \code{"Beta Value"}).
#' @param width Numeric width of output plots in inches. Default is 14
#' @param height Numeric height of output plots in inches. Default is 12
#' @param png_res Numeric resolution for PNG output in dpi. Default is 500
#' @return Invisibly returns a list with \code{raw} pheatmap object.
#' @export
create_heatmap <- function(
  matrix,
  annotation_row,
  phenotype,
  filename = "heatmap",
  output_dir = "plots",
  base_colors = get_base_colors(),
  title = NULL,
  title_legend = "Beta Value",
  width = 14, 
  height = 12, 
  png_res = 500) {
  
  # Check ComplexHeatmap
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    stop(
      "Package 'ComplexHeatmap' is required for heatmap generation.\n",
      "Install: BiocManager::install('ComplexHeatmap')",
      call. = FALSE
    )
  }
  
  # Output directory  
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  # --- Align phenotype -------------------------------------------------------
  phenotype_df <- as.data.frame(phenotype)
  rownames(phenotype_df) <- phenotype_df$sample

  common_samples <- intersect(colnames(matrix), rownames(phenotype_df))
  if (length(common_samples) == 0) {
    stop("No common samples between matrix columns and phenotype$sample.")
  }
  message(sprintf(
    "Common samples: %d / %d", length(common_samples), ncol(matrix)
  ))

  matrix        <- matrix[, common_samples, drop = FALSE]
  phenotype_sub <- phenotype_df[common_samples, , drop = FALSE]

  # --- Annotations -----------------------------------------------------------
  annotation_col <- data.frame(
    Condition = phenotype_sub$group,
    row.names = rownames(phenotype_sub)
  )

  group_levels <- unique(phenotype_sub$group)
  annotation_colors <- list(
    Condition = setNames(
      base_colors[seq_along(group_levels)], group_levels
    )
  )
  if ("Regulation" %in% colnames(annotation_row)) {
    annotation_colors$Regulation <- c(
      "Hypermethylated" = "#E74C3C",
      "Hypomethylated" = "#3498DB",
      "Non-significant" = "grey70"
    )
  }
  if ("Relation_to_Island" %in% colnames(annotation_row)) {
    island_lvls <- unique(annotation_row$Relation_to_Island)
    annotation_colors$Relation_to_Island <- setNames(
      grDevices::colorRampPalette(
        c("#E64B35", "#4DBBD5", "#00A087", "#3C5488",
          "#F39B7F", "#8491B4", "#91D1C2", "#B09C85",
          "#DC0000", "#7E6148", "#00468B", "#ED0000",
          "#42B540", "#0099B4", "#925E9F", "#FDAF91")
      )(length(island_lvls)),
      island_lvls
    )
  }

  message("Creating heatmap...")
  # Define file paths for both PDF and PNG
  pdf_file <- file.path(output_dir, paste0(filename, ".pdf"))
  png_file <- file.path(output_dir, paste0(filename, ".png"))

  # Add caption with number of features
  num_features <- nrow(matrix)
  caption <- paste0("n = ", num_features, " features")
  
  # Determine whether to show row names based on number of features
  show_rownames <- if (num_features > 50) FALSE else TRUE
  
  # Create the heatmap object
  heatmap_obj <- ComplexHeatmap::pheatmap(
    mat = matrix,
    annotation_col = annotation_col,
    annotation_row = annotation_row,
    annotation_colors = annotation_colors,
    show_rownames = show_rownames,
    show_colnames = TRUE,
    scale = "none",
    cluster_rows = TRUE,
    cluster_cols = TRUE,
    clustering_distance_rows = "euclidean",
    clustering_distance_cols = "euclidean",
    clustering_method = "complete",
    fontsize = 10,
    fontsize_row = 10,
    fontsize_col = 10,
    main = title,
    legend = TRUE,
    heatmap_legend_param = list(
      title = title_legend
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
  
  message("Heatmap complete!")
  invisible(heatmap_obj)
}
