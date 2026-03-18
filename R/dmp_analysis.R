#' Differential Methylation Analysis at Promoter Level
#'
#' Full pipeline for promoter-level differential methylation analysis (DMP).
#' Prepares matrices, runs limma, annotates results, creates plots and saves
#' outputs.
#'
#' @param promoter_beta Data frame in long format with columns: \code{promoterId},
#'   \code{sample}, \code{group}, and the column named by \code{stat_type}.
#' @param cpg_map Data frame with promoter annotation. Must contain
#'   \code{promoterId}, \code{promoterName}, \code{geneName}, \code{geneId}.
#'   Optionally \code{Relation_to_Island}; if present, multiple values per
#'   promoter are collapsed with \code{";"}.
#' @param comparison_level Comparison group name (default: \code{"HIGH"}).
#' @param reference_level Reference group name (default: \code{"LOW"}).
#' @param beta_cutoff Absolute beta difference threshold for significance
#'   (default: 0.1).
#' @param fdr_cutoff FDR threshold for significance (default: 0.05).
#' @param stat_type Column name of the beta metric in \code{promoter_beta}
#'   (default: \code{"biweight"}).
#' @param output_dir Output directory (default: \code{"results"}).
#' @param plot_ma Logical; create MA plot (default: \code{TRUE}).
#' @param plot_volcano Logical; create volcano plot (default: \code{TRUE}).
#'
#' @return Invisibly returns a list with:
#'   \describe{
#'     \item{dmp_results}{Data frame with all DMP results and annotation}
#'     \item{summary}{List with \code{n_total}, \code{n_significant},
#'       \code{n_hypermethylated}, \code{n_hypomethylated}}
#'   }
#'
#' @details
#' Analysis steps:
#' \itemize{
#'   \item Pivots long-format beta data to promoter x sample matrices
#'   \item Converts beta to M-values for limma (see \code{\link{run_dmp}})
#'   \item Annotates regulation status using \code{beta_cutoff} and
#'     \code{fdr_cutoff}
#'   \item Joins promoter annotation from \code{cpg_map}
#'   \item Saves CSV results and text summary to \code{output_dir}
#' }
#'
#' @seealso \code{\link{run_dmp}}, \code{\link{dmc_analysis}}
#'
#' @importFrom stats median
#' @export
dmp_analysis <- function(
  promoter_beta,
  cpg_map,
  comparison_level = "HIGH",
  reference_level = "LOW",
  beta_cutoff = 0.1,
  fdr_cutoff = 0.05,
  stat_type = "biweight",
  output_dir = "results",
  plot_ma = TRUE,
  plot_volcano = TRUE
) {

  # Setup
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  prefix <- paste0("DMP_", comparison_level, "_vs_", reference_level)

  # Prepare matrices
  prep <- prepare_dmp_analysis(
    promoter_beta = promoter_beta,
    stat_type     = stat_type
  )

  # Run DMP analysis
  message("Running DMP Analysis...")
  dmp <- run_dmp(
    wide_mval        = prep$wide_mval,
    wide_beta        = prep$wide_beta,
    sample_info      = prep$sample_info,
    reference_level  = reference_level,
    comparison_level = comparison_level
  )

  # Annotate regulation status
  dmp <- dmp |>
    dplyr::filter(
      !is.na(.data$beta_diff), !is.na(.data$adj.P.Val)
    ) |>
    tibble::rownames_to_column("promoterId") |>
    dplyr::mutate(
      regulation_meth = dplyr::case_when(
        .data$beta_diff >  beta_cutoff &
          .data$adj.P.Val < fdr_cutoff ~ "Hypermethylated",
        .data$beta_diff < -beta_cutoff &
          .data$adj.P.Val < fdr_cutoff ~ "Hypomethylated",
        TRUE ~ "Non-significant"
      )
    ) |>
    dplyr::arrange(.data$adj.P.Val, dplyr::desc(abs(.data$beta_diff)))

  num_hyper <- sum(dmp$regulation_meth == "Hypermethylated")
  num_hypo  <- sum(dmp$regulation_meth == "Hypomethylated")
  num_sig   <- sum(dmp$adj.P.Val < fdr_cutoff)

  message(sprintf(
    "Results: %d Hypermethylated | %d Hypomethylated | %d Significant FDR < %.3f",
    num_hyper, num_hypo, num_sig, fdr_cutoff
  ))

  if (num_sig > 0) {
    sig_beta_diff <- dmp$beta_diff[dmp$adj.P.Val < fdr_cutoff]
    message(sprintf("  Median |beta difference|: %.3f",
                    median(abs(sig_beta_diff), na.rm = TRUE)))
    message(sprintf("  Range beta difference: %.3f to %.3f",
                    min(sig_beta_diff, na.rm = TRUE),
                    max(sig_beta_diff, na.rm = TRUE)))
  }

  # Join promoter annotation
  message("Adding annotations...")
  cpg_map <- cpg_map |>
    dplyr::mutate(promoterId = as.character(.data$promoterId))

  if ("Relation_to_Island" %in% colnames(cpg_map)) {
    cpg_map <- cpg_map |>
      dplyr::group_by(
        .data$promoterId, .data$promoterName, .data$geneName, .data$geneId
      ) |>
      dplyr::summarise(
        Relation_to_Island = paste(
          unique(.data$Relation_to_Island), collapse = ";"
        ),
        .groups = "drop"
      )
  } else {
    cpg_map <- cpg_map |>
      dplyr::distinct(
        .data$promoterId, .data$promoterName, .data$geneName, .data$geneId
      )
  }

  dmp <- dmp |>
    dplyr::left_join(cpg_map, by = "promoterId")

  # MA plot (AveExpr present before column trim)
  if (plot_ma) {
    message("Creating MA plot...")
    create_ma_plot(
      results    = dmp,
      filename   = paste0(prefix, "_MA"),
      lfc_col    = "beta_diff",
      avg_col    = "AveExpr",
      lfc_cutoff = beta_cutoff,
      fdr_cutoff = fdr_cutoff,
      ylab       = bquote("Beta Difference (" * Delta * beta * ")"),
      output_dir = output_dir
    )
  }

  # Volcano plot
  if (plot_volcano) {
    message("Creating volcano plot...")
    create_volcano_plot(
      results    = dmp,
      title      = paste("DMPs:", comparison_level, "vs", reference_level),
      label_col  = "promoterName",
      filename   = paste0(prefix, "_volcano"),
      lfc_col    = "beta_diff",
      padj_col   = "adj.P.Val",
      lfc_cutoff = beta_cutoff,
      fdr_cutoff = fdr_cutoff,
      xlab       = bquote("Beta Difference (" * Delta * beta * ")"),
      output_dir = output_dir
    )
  }

  # Trim to final output columns
  keep_cols <- c(
    "promoterId", "promoterName", "geneName", "geneId",
    "beta_diff", "adj.P.Val", "regulation_meth"
  )
  if ("Relation_to_Island" %in% colnames(dmp)) {
    keep_cols <- c(keep_cols, "Relation_to_Island")
  }
  dmp <- dmp |>
    dplyr::select(dplyr::all_of(keep_cols))

  # Save results
  message("Saving results...")
  utils::write.csv(
    dmp,
    file.path(output_dir, paste0(prefix, "_all_results.csv")),
    row.names = FALSE
  )

  # Summary file
  summary_text <- c(
    "=== DMP Analysis Summary ===",
    "",
    paste("Comparison:", comparison_level, "vs", reference_level),
    paste("Analysis date:", Sys.Date()),
    "",
    "Thresholds:",
    paste("  |Beta difference| >", beta_cutoff),
    paste("  FDR <", fdr_cutoff),
    "",
    "Results:",
    paste("  Total promoters analyzed:", nrow(dmp)),
    paste("  Significant (FDR <", fdr_cutoff, "):", num_sig),
    paste("    - Hypermethylated:", num_hyper),
    paste("    - Hypomethylated:", num_hypo),
    ""
  )

  if (num_sig > 0) {
    sig_beta_diff <- dmp$beta_diff[dmp$adj.P.Val < fdr_cutoff]
    summary_text <- c(
      summary_text,
      paste("Effect sizes (significant, FDR <", fdr_cutoff, "):"),
      sprintf("  Median |beta diff|: %.3f",
              median(abs(sig_beta_diff), na.rm = TRUE)),
      sprintf("  Mean |beta diff|: %.3f",
              mean(abs(sig_beta_diff), na.rm = TRUE)),
      sprintf("  Range: %.3f to %.3f",
              min(sig_beta_diff, na.rm = TRUE),
              max(sig_beta_diff, na.rm = TRUE))
    )
  }

  writeLines(
    summary_text,
    file.path(output_dir, paste0(prefix, "_summary.txt"))
  )

  message("DMP Analysis complete!")

  invisible(list(
    wide_mval = prep$wide_mval,
    wide_beta = prep$wide_beta,
    sample_info = prep$sample_info,
    dmp_results = dmp,
    summary = list(
      n_total = nrow(dmp),
      n_significant = num_sig,
      n_hypermethylated = num_hyper,
      n_hypomethylated = num_hypo
    )
  ))
}
