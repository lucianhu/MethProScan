#' Create Custom Theme for Plots
#' 
#' Returns a custom ggplot2 theme with Nature journal-like styling
#' 
#' @param base_size Base font size in points (default: 20)
#' @param title_size Title font size in points (default: 22)
#' @param axis_angle X-axis text angle in degrees (default: 0)
#' @param base_family Base font family (default: "sans")
#' @return A ggplot2 theme object
#' @export
#' @examples
#' \dontrun{
#' ggplot(mtcars, aes(x = mpg, y = wt)) + 
#'   geom_point() + 
#'   theme_custom(base_size = 16)
#' }
theme_custom <- function(base_size = 20, title_size = 22, axis_angle = 0, base_family = "sans") {
  half_line <- base_size / 2
  
  ggplot2::theme_minimal(base_size = base_size, base_family = base_family) %+replace%
    ggplot2::theme(
      # Panel/grid
      panel.background = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.grid.major = ggplot2::element_blank(),

      # Axes
      axis.title   = ggplot2::element_text(size = base_size + 2, colour = "black"),
      axis.text.x  = ggplot2::element_text(size = base_size, angle = axis_angle, hjust = 1, vjust = 1, colour = "black"),       
      axis.text.y  = ggplot2::element_text(size = base_size, colour = "black"),   
      axis.ticks   = ggplot2::element_line(colour = "black", linewidth = 0.8),
      axis.ticks.length = ggplot2::unit(4, "pt"),
      axis.line    = ggplot2::element_line(colour = "black", linewidth = 1),

      # Strips (facets)
      strip.background = ggplot2::element_blank(),
      strip.text       = ggplot2::element_text(size = base_size - 4, colour = "black"),

      # Legend
      legend.position  = "top",
      legend.justification = "left",
      legend.title     = ggplot2::element_text(size = base_size - 2, colour = "black"),
      legend.text      = ggplot2::element_text(size = base_size - 2, colour = "black"),
      legend.key       = ggplot2::element_blank(),
      
      # Titles
      plot.title    = ggplot2::element_text(face = "bold", hjust = 0.5, size = title_size,
                                   colour = "black", margin = ggplot2::margin(b = half_line)),
      plot.subtitle = ggplot2::element_text(hjust = 0.5, size = base_size, colour = "black"),
      plot.caption  = ggplot2::element_text(size = base_size - 2, colour = "black"),
      plot.margin   = ggplot2::margin(6, 6, 6, 6)
    )
}
