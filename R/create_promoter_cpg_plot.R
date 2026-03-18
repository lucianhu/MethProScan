#' Plot CpG Beta Values for a Specific Promoter
#'
#' Creates a multi-panel plot showing beta value distributions for individual CpGs
#' within a specified promoter region, grouped by phenotype. The layout automatically
#' adjusts based on the number of CpGs to plot.
#'
#' @param promoterId Character string specifying the promoter ID to plot
#' @param cpg_map Data frame with CpG-to-promoter mapping containing columns:
#'   cpgName, promoterId, promoterName
#' @param mset MethylSet object containing methylation data
#' @param phenotype Data frame with phenotype information containing a 'group' column
#' @param n_cpgs Integer. Maximum number of CpGs to plot (default: 10)
#' @param output_dir Character string specifying output directory for plots (default: "plots")
#' @param width Plot width in inches (default: 14)
#' @param height Plot height in inches (default: 8)
#' @param dpi Resolution for PNG format (default: 500)
#' @param format Output format: "png" or "pdf" (default: "png")
#' @param base_colors Color palette for groups (default: get_base_colors())
#'
#' @return Character vector of CpG names plotted, or NULL if no CpGs found
#'
#' @details
#' The function creates a multi-panel plot with automatic layout optimization:
#' - 1-3 CpGs: 1 row x n columns
#' - 4-6 CpGs: 2 rows x 3 columns
#' - 7-12 CpGs: 3 rows x 4 columns
#' - 13+ CpGs: 4 rows x 4 columns
#'
#' The output file is named: `<promoterId>_<promoterName>_cpgs.<format>`
#'
#' Additionally creates a heatmap showing all CpGs in the promoter.
#'
#' @examples
#' \dontrun{
#' # Basic usage
#' cpgs <- plot_promoter_cpgs(
#'   promoterId = "ENSP00000123456",
#'   cpg_map = cpg_promoter_map,
#'   mset = mset,
#'   phenotype = phenotype_data
#' )
#'
#' # Custom parameters
#' cpgs <- plot_promoter_cpgs(
#'   promoterId = "ENSP00000123456",
#'   cpg_map = cpg_promoter_map,
#'   mset = mset,
#'   phenotype = phenotype_data,
#'   n_cpgs = 12,
#'   width = 16,
#'   height = 12,
#'   dpi = 500,
#'   format = "pdf",
#'   output_dir = "promoter_plots"
#' )
#' }
#'
#' @export
plot_promoter_cpgs <- function(promoterId,
                               cpg_map,
                               mset,
                               phenotype,
                               n_cpgs = 10,
                               output_dir = "plots",
                               width = 14,
                               height = 8,
                               dpi = 500,
                               format = c("png", "pdf"),
                               base_colors = get_base_colors()) {
  
  # Check ComplexHeatmap
  if (!requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    stop(
      "Package 'ComplexHeatmap' is required for heatmap generation.\n",
      "Install: BiocManager::install('ComplexHeatmap')",
      call. = FALSE
    )
  }

  # Validate format
  format <- match.arg(format)

  # Create output directory
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  # --- plotCpg -------------------------------------------------------

  # Get CpGs for this promoter
  cpg_list <- unique(cpg_map$cpgName[cpg_map$promoterId == promoterId])
  promoterName_raw <- unique(cpg_map$promoterName[cpg_map$promoterId == promoterId])[1]
  promoterName <- if (is.na(promoterName_raw) || promoterName_raw == "") {
    as.character(promoterId)
  } else {
    paste0(promoterName_raw, "_", promoterId)
  }

  # Validate data
  if (length(cpg_list) == 0) {
    message("No CpGs found for promoter: ", promoterId)
    return(NULL)
  }

  # Calculate number of plots
  n_plot <- min(n_cpgs, length(cpg_list))
  message("Plotting single-position (single CpG) methylation value for ", promoterName, " (", promoterId, "): ", n_plot, " CpGs")

  # Determine optimal layout based on number of plots
  if (n_plot <= 3) {
    nrow <- 1
    ncol <- n_plot
  } else if (n_plot <= 6) {
    nrow <- 2
    ncol <- 3
  } else if (n_plot <= 12) {
    nrow <- 3
    ncol <- 4
  } else {
    nrow <- 4
    ncol <- 4
  }

  # Create output file path
  output_file <- file.path(output_dir, paste0(promoterId, "_", promoterName, "_cpgs.", format))

  # Open graphics device
  if (format == "pdf") {
    grDevices::pdf(output_file, width = width, height = height)
  } else {
    grDevices::png(output_file, width = width, height = height,
                   units = "in", res = dpi)
  }

  # Set up multi-panel layout
  graphics::par(mfrow = c(nrow, ncol), ps = 18)

  # Get beta values
  bval <- minfi::getBeta(mset)

  # Plot each CpG
  for (i in 1:n_plot) {
    minfi::plotCpg(
      bval,
      cpg = cpg_list[i],
      pheno = phenotype$group,
      type = "categorical",
      measure = "beta",
      ylab = "Beta Value"
    )
  }

  # Close graphics device
  grDevices::dev.off()
  message("Plot saved: ", output_file)

  # --- Heatmap Cpg -------------------------------------------------------

  # Extract beta values for all CpGs
  matrix_subset <- bval[cpg_list, , drop = FALSE]
  matrix_subset <- matrix_subset[stats::complete.cases(matrix_subset), , drop = FALSE]

  if (nrow(matrix_subset) == 0) {
    warning("No complete cases found for CpGs in promoter ", promoterId)
    return(invisible(cpg_list))
  }

  # Create column annotation (samples)
  annotation_col <- data.frame(
    Condition = phenotype$group,
    row.names = rownames(phenotype)
  )

  # Subset to common samples
  common_samples <- intersect(colnames(matrix_subset), rownames(annotation_col))
  matrix_subset <- matrix_subset[, common_samples, drop = FALSE]
  annotation_col <- annotation_col[common_samples, , drop = FALSE]

  # Create row annotation (CpGs) - only if Relation_to_Island column exists
  annotation_row <- NULL
  annotation_colors <- list(
    Condition = setNames(base_colors[seq_along(unique(phenotype$group))], unique(phenotype$group))
  )
  if ("Relation_to_Island" %in% colnames(cpg_map)) {
    cpg_island_status <- cpg_map |>
      dplyr::filter(.data$cpgName %in% rownames(matrix_subset)) |>
      dplyr::select("cpgName", "Relation_to_Island") |>
      dplyr::distinct() |>
      dplyr::mutate(
        Is_Island = ifelse(grepl("Island", .data$Relation_to_Island, ignore.case = TRUE), "Yes", "No")
      )
    annotation_row <- data.frame(
      CpG_Island = cpg_island_status$Is_Island,
      row.names = cpg_island_status$cpgName
    )
    annotation_row <- annotation_row[rownames(matrix_subset), , drop = FALSE]
    annotation_colors$CpG_Island <- c("Yes" = "#F39C12", "No" = "#95A5A6")
  }

  message("Creating heatmap for ", promoterName, " (", promoterId, "): ",
          length(common_samples), " samples, ", nrow(matrix_subset), " CpGs")

  # Create heatmap file
  heatmap_file <- file.path(output_dir,
                           paste0(promoterId, "_", promoterName, "_heatmap.", format))

  if (format == "pdf") {
    grDevices::pdf(heatmap_file, width = 10, height = max(6, nrow(matrix_subset) * 0.3))
  } else {
    grDevices::png(heatmap_file, width = 10, height = max(6, nrow(matrix_subset) * 0.3),
                   units = "in", res = dpi)
  }

  ComplexHeatmap::pheatmap(
    mat = matrix_subset,
    annotation_col = annotation_col,
    annotation_row = annotation_row,
    annotation_colors = annotation_colors,
    show_rownames = TRUE,
    show_colnames = TRUE,
    scale = "none",
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    fontsize = 14,
    fontsize_col = 14,
    fontsize_row = 14,
    main = paste0(promoterName, " - ", promoterId, " (", nrow(matrix_subset), " CpGs)"),
    legend = TRUE,
    heatmap_legend_param     = list(
      title = "Beta Value"
    )
  )

  grDevices::dev.off()
  message("Heatmap saved: ", heatmap_file)

  invisible(cpg_list)
}
