#' Create Correlation Plot with Statistics
#' @param data Data frame containing variables to correlate
#' @param x_var Name of x variable
#' @param y_var Name of y variable
#' @param x_label Label for x-axis
#' @param y_label Label for y-axis
#' @param title Plot title
#' @param color_var Variable to use for coloring points (default: "promoter_type")
#' @param method Correlation method (default: "spearman")
#' @param filename Output filename without extension. If NULL, plot is not saved (default: NULL)
#' @param output_dir Output directory for saving (default: "plots")
#' @param width Plot width in mm (default: 290)
#' @param height Plot height in mm (default: 170)
#' @param formats Vector of output formats (default: c("png", "pdf"))
#' @return List containing plot, correlation value, p-value, and sample size
#' @export
create_correlation_plot_promoter <- function(data, x_var, y_var,
                                   x_label, y_label, title,
                                   color_var = "promoter_type_reference",
                                   method = "spearman",
                                   filename = NULL,
                                   output_dir = "plots",
                                   width = 290,
                                   height = 170,
                                   formats = c("png", "pdf")) {
  
  # Load required libraries
  require(ggplot2)
  require(dplyr)
  require(MASS)

  # Remove NA values
  cor_data <- data %>%
    filter(!is.na(!!sym(x_var)) & !is.na(!!sym(y_var)))
  
    # Calculate correlation (all types including inactive)
  cor_result <- cor.test(cor_data[[x_var]], cor_data[[y_var]],
                        method = method, exact = FALSE)
  cor_value <- round(cor_result$estimate, 3)
  p_value <- cor_result$p.value
  
  # Format p-value
  p_label <- if(p_value < 0.001) {
    "p < 0.001"
  } else {
    paste("p =", round(p_value, 3))
  }
  
  colors_palette <- c(
    "major"    = "#F39C12",
    "minor"    = "#4DBBD5FF",
    "inactive" = "#95A5A6"
  )

  # Plot all points (including inactive); regression line on major+minor only
  p <- ggplot2::ggplot(cor_data, ggplot2::aes(x = .data[[x_var]], y = .data[[y_var]])) +
    ggplot2::geom_point(ggplot2::aes(color = .data[[color_var]]), alpha = 0.7, size = 2.5) +
    ggplot2::geom_smooth(
      data = cor_data,
      method = "rlm", color = "#DC0000FF",
      linetype = "dashed", linewidth = 1.7,
      se = TRUE, fill = "#B09C8599", alpha = 0.5
    ) +
    ggplot2::scale_color_manual(
      values = colors_palette,
      labels = c("major" = "Major promoters", "minor" = "Minor promoters",
                 "inactive" = "Inactive promoters"),
      name = "Promoter type"
    ) +
    ggplot2::labs(
      x = x_label,
      y = y_label,
      title = title,
      subtitle = paste("Spearman rho =", cor_value, ";", p_label,
                       "; n =", nrow(cor_data))
    ) +
    theme_custom() +
    ggplot2::theme(legend.position = "right") +
    ggplot2::guides(color = ggplot2::guide_legend(override.aes = list(size = 4)))

  # Save plot if filename provided
  if (!is.null(filename)) {
    save_plot(p, filename = filename, output_dir = output_dir,
              width = width, height = height, formats = formats)
  }

  return(list(
    plot = p,
    correlation = cor_value,
    p_value = p_value,
    n = nrow(cor_data)
  ))
}