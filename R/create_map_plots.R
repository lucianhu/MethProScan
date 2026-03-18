#' Create CpG Island Context Pie Chart
#'
#' Summarises each promoter by its most common CpG island relation and
#' plots a pie chart of the distribution across all promoters.
#'
#' @param cpg_map Data frame with CpG-to-promoter mapping; must contain
#'   columns \code{promoterId}, \code{promoterName}, \code{geneId},
#'   \code{geneName}, and \code{Relation_to_Island}.
#' @param output_dir Output directory (default: \code{"plots"}).
#' @param suffix String appended to the output filename (default: \code{""})
#' @param formats Vector of output formats (default: \code{c("png", "pdf")}).
#' @return Invisibly, the summary data frame used for plotting
#' @noRd
create_mapping_island_plots <- function(cpg_map,
                                output_dir = "plots",
                                suffix = "",
                                formats = c("png", "pdf")) {
  message("\nAnalyzing CpG island context...")

  promoters_island_summary <- cpg_map |>
    dplyr::group_by(
      .data$promoterId, .data$promoterName, .data$geneId, .data$geneName
    ) |>
    dplyr::summarise(
      All_Relations = paste(unique(.data$Relation_to_Island), collapse = ";"),
      Most_Common_Relation = names(which.max(table(.data$Relation_to_Island))),
      Most_Common_Count = max(table(.data$Relation_to_Island)),
      num_cpgs = dplyr::n(),
      n_relation_types = dplyr::n_distinct(.data$Relation_to_Island),
      .groups = "drop"
    )

  create_pie_chart(
    promoters_island_summary,
    category_column = "Most_Common_Relation",
    title = "CpG Island Context of Promoters",
    filename = paste0("island_distribution_all_promoters", suffix),
    output_dir = output_dir,
    formats = formats
  )

  invisible(promoters_island_summary)
}


#' Create CpG / Promoter Distribution Plots
#'
#' Plots three count distributions: CpGs per gene, CpGs per promoter,
#' and promoters per CpG.
#'
#' @param cpg_map Data frame with CpG-to-promoter mapping; must contain
#'   columns \code{cpgName}, \code{promoterId}, and \code{geneId}.
#' @param output_dir Output directory (default: \code{"plots"}).
#' @param suffix String appended to each output filename (default: \code{""})
#' @param formats Vector of output formats (default: \code{c("png", "pdf")}).
#' @return Invisibly, \code{NULL}
#' @noRd
create_mapping_distribution_plots <- function(cpg_map,
                                                output_dir = "plots",
                                                suffix = "",
                                                formats = c("png", "pdf")) {
  message("\nCreating distribution plots...")

  # CpGs per gene
  cpg_per_gene <- cpg_map |>
    dplyr::group_by(.data$geneId) |>
    dplyr::summarise(
      cpg_count = dplyr::n_distinct(.data$cpgName),
      .groups = "drop"
    )
  create_distribution_plot(
    data = cpg_per_gene,
    count_column = "cpg_count",
    filename = paste0("cpgs_per_gene_distribution", suffix),
    output_dir = output_dir,
    title = "Distribution of CpGs per Gene",
    xlab = "Number of CpGs",
    ylab = "Number of Genes",
    fill_color = "#E64B3599",
    width = 290, height = 170, dpi = 500,
    formats = formats
  )

  # CpGs per promoter
  cpg_per_promoter <- cpg_map |>
    dplyr::group_by(.data$promoterId) |>
    dplyr::summarise(
      cpg_count = dplyr::n_distinct(.data$cpgName),
      .groups = "drop"
    )
  create_distribution_plot(
    data = cpg_per_promoter,
    count_column = "cpg_count",
    filename = paste0("cpgs_per_promoter_distribution", suffix),
    output_dir = output_dir,
    title = "Distribution of CpGs per Promoter",
    xlab = "Number of CpGs",
    ylab = "Number of Promoters",
    fill_color = "#E64B35FF",
    width = 290, height = 170, dpi = 500,
    formats = formats
  )

  # Promoters per CpG
  promoter_per_cpg <- cpg_map |>
    dplyr::group_by(.data$cpgName) |>
    dplyr::summarise(
      promoter_count = dplyr::n_distinct(.data$promoterId),
      .groups = "drop"
    )
  create_distribution_plot(
    data = promoter_per_cpg,
    count_column = "promoter_count",
    filename = paste0("promoter_per_cpg_distribution", suffix),
    output_dir = output_dir,
    title = "Distribution of Promoters per CpG",
    xlab = "Number of Promoters",
    ylab = "Number of CpGs",
    fill_color = "#E64B3599",
    width = 290, height = 170, dpi = 500,
    formats = formats
  )

  invisible(NULL)
}
