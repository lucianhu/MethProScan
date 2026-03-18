#' Create Pie Chart for Categorical Distribution
#'
#' @param data Data frame with categorical data
#' @param category_column Name of the column containing categories
#' @param title Plot title (default: "Distribution")
#' @param base_colors Color palette (default: \code{get_base_colors()}).
#' @param filename Output filename without extension (default: \code{NULL}).
#' @param output_dir Output directory (default: \code{"plots"}).
#' @param width Plot width in mm (default: 330).
#' @param height Plot height in mm (default: 290).
#' @param dpi Resolution in DPI for PNG output (default: 500).
#' @param formats Vector of output formats (default: \code{c("png", "pdf")}).
#' @param save_plot_flag Whether to save the plot (default: !is.null(filename))
#' @return ggplot object, invisibly
#' @export
create_pie_chart <- function(data,
                             category_column,
                             title = "Distribution",
                             base_colors = get_base_colors(),
                             filename = NULL,
                             output_dir = "plots",
                             width = 330,
                             height = 290,
                             dpi = 500,
                             formats = c("png", "pdf"),
                             save_plot_flag = !is.null(filename)) {

  summary_data <- data |>
    dplyr::count(!!rlang::sym(category_column), name = "Count") |>
    dplyr::mutate(
      Percentage = .data$Count / sum(.data$Count) * 100,
      Label = paste0(.data$Count, "\n(", round(.data$Percentage, 1), "%)")
    ) |>
    dplyr::arrange(dplyr::desc(.data$Count))

  p <- ggplot2::ggplot(
    summary_data,
    ggplot2::aes(x = "", y = .data$Count, fill = !!rlang::sym(category_column))
  ) +
    ggplot2::geom_bar(stat = "identity", width = 1, color = "white") +
    ggplot2::coord_polar("y", start = 0) +
    ggplot2::geom_text(
      ggplot2::aes(label = .data$Label),
      position = ggplot2::position_stack(vjust = 0.5),
      size = 6
    ) +
    ggplot2::scale_fill_manual(
      values = rep(
        base_colors[3:length(base_colors)],
        length.out = nrow(summary_data)
      )
    ) +
    ggplot2::theme_void() +
    ggplot2::theme(
      legend.position = "right",
      legend.title = ggplot2::element_text(size = 18),
      legend.text = ggplot2::element_text(size = 18),
      plot.title = ggplot2::element_text(hjust = 0.5, size = 14)
    ) +
    ggplot2::labs(title = title)

  if (save_plot_flag && !is.null(filename)) {
    save_plot(
      plot = p, filename = filename, output_dir = output_dir,
      width = width, height = height, dpi = dpi, formats = formats
    )
  }

  invisible(p)
}
