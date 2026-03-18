#' Create Heatmap for Top DMPs
#'
#' Selects the top significant DMPs, subsets the beta and M-value matrices,
#' builds row annotations, then delegates plotting to
#' \code{\link{create_heatmap}} (once for beta values, once for M-values).
#'
#' @param promoter_beta Wide-format beta matrix (promoterIds x samples).
#'   Typically \code{dmp_analysis_result$wide_beta}.
#' @param promoter_mvals Wide-format M-value matrix (promoterIds x samples).
#'   Typically \code{dmp_analysis_result$wide_mval}.
#' @param dmp_results Data frame from \code{\link{dmp_analysis}} with columns
#'   \code{promoterId}, \code{promoterName}, \code{beta_diff},
#'   \code{adj.P.Val}, \code{regulation_meth}. Optionally
#'   \code{Relation_to_Island}.
#' @param phenotype Data frame with \code{sample} and \code{group} columns.
#'   Typically \code{dmp_analysis_result$sample_info}.
#' @param top_n Number of top significant DMPs to display (default: 50).
#' @param filename Output filename without extension
#'   (default: \code{"top_dmp_heatmap"}).
#' @param output_dir Output directory (default: \code{"plots"}).
#' @param base_colors Color palette (default: \code{get_base_colors()}).
#' @param title Plot title prefix (default: \code{"Top DMP Heatmap"}).
#' @return Invisibly returns a list with \code{bvals} and \code{mvals}
#'   pheatmap results from \code{\link{create_heatmap}}.
#' @seealso \code{\link{create_heatmap}}, \code{\link{dmp_analysis}}
#' @export
create_dmp_heatmap <- function(
  promoter_beta,
  promoter_mvals,
  dmp_results,
  phenotype,
  top_n = 50,
  filename = "top_dmp_heatmap",
  output_dir = "plots",
  base_colors = get_base_colors(),
  title = "Top DMP Heatmap") {
  # --- Validate inputs -------------------------------------------------------
  required_cols <- c(
    "promoterId", "promoterName", "beta_diff", "adj.P.Val", "regulation_meth"
  )
  missing_cols <- setdiff(required_cols, colnames(dmp_results))
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns in dmp_results: ",
      paste(missing_cols, collapse = ", ")
    )
  }
  if (!"sample" %in% colnames(phenotype)) {
    stop("phenotype must have a 'sample' column.")
  }

  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

  # --- Select top DMPs -------------------------------------------------------
  top_dmps <- dmp_results |>
    dplyr::filter(.data$regulation_meth != "Non-significant") |>
    dplyr::arrange(.data$adj.P.Val, dplyr::desc(abs(.data$beta_diff))) |>
    utils::head(top_n)

  if (nrow(top_dmps) == 0) {
    message("No significant DMPs to plot.")
    return(invisible(NULL))
  }
  message(sprintf(
    "Plotting %d significant DMPs (top %d requested)", nrow(top_dmps), top_n
  ))

  # --- Subset matrices -------------------------------------------------------
  pids <- as.character(top_dmps$promoterId)
  pids_found <- intersect(pids, rownames(promoter_beta))

  if (length(pids_found) == 0) {
    stop("No matching promoterIds between dmp_results and promoter_beta rownames.")
  }
  if (length(pids_found) < length(pids)) {
    message(sprintf(
      "Warning: %d/%d promoterIds not found in promoter_beta rownames.",
      length(pids) - length(pids_found), length(pids)
    ))
  }

  matrix_bvals <- as.matrix(promoter_beta[pids_found, , drop = FALSE])
  matrix_mvals <- as.matrix(promoter_mvals[pids_found, , drop = FALSE])

  # Reorder top_dmps to match matrix row order
  top_dmps <- top_dmps[match(pids_found, as.character(top_dmps$promoterId)), ]
  row_labels <- ifelse(
    duplicated(top_dmps$promoterName) | duplicated(top_dmps$promoterName, fromLast = TRUE),
    paste0(top_dmps$promoterName, "_", top_dmps$promoterId),
    top_dmps$promoterName
  )
  rownames(matrix_bvals) <- row_labels
  rownames(matrix_mvals) <- row_labels

  # --- Build row annotation --------------------------------------------------
  annotation_row <- data.frame(
    Regulation = top_dmps$regulation_meth,
    row.names  = row_labels
  )
  if ("Relation_to_Island" %in% colnames(top_dmps)) {
    annotation_row$Relation_to_Island <- top_dmps$Relation_to_Island
  }

  # --- Delegate to create_heatmap --------------------------------------------
  message("Creating Beta value heatmaps for top DMPs...")
  heatmap_bvals <- create_heatmap(
    matrix         = matrix_bvals,
    annotation_row = annotation_row,
    phenotype      = phenotype,
    filename       = paste0(filename, "_Beta"),
    output_dir     = output_dir,
    base_colors    = base_colors,
    title          = paste0(title, " - Beta Values"),
    title_legend   = "Beta Value"
  )

  message("Creating M-value heatmaps for top DMPs...")
  matrix_mvals_z <- t(scale(t(matrix_mvals)))
  heatmap_mvals <- create_heatmap(
    matrix         = matrix_mvals_z,
    annotation_row = annotation_row,
    phenotype      = phenotype,
    filename       = paste0(filename, "_Mval"),
    output_dir     = output_dir,
    base_colors    = base_colors,
    title          = paste0(title, " - M-values"),
    title_legend   = "Zscore M-value"
  )
  
  invisible(list(bvals = heatmap_bvals, mvals = heatmap_mvals))
}
