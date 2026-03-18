#' Save Plot in Multiple Formats
#' 
#' Saves a ggplot object to multiple file formats (PNG, PDF, SVG)
#' 
#' @param plot ggplot object to save
#' @param filename Output filename without extension.
#' @param output_dir Output directory (default: \code{"plots"}).
#' @param width Plot width in mm (default: 290).
#' @param height Plot height in mm (default: 170).
#' @param dpi Resolution in DPI for PNG output (default: 500).
#' @param formats Vector of output formats (default: \code{c("png", "pdf", "svg")}).
#' @param units Units for width and height (default: \code{"mm"}).
#' @return NULL (invisible)
#' @export
#' @examples
#' \dontrun{
#' p <- ggplot(mtcars, aes(x = mpg, y = wt)) + geom_point()
#' save_plot(p, "my_plot", "output", width = 200, height = 150)
#' }
save_plot <- function(plot, filename, output_dir = "plots", 
                      width = 290, height = 170, dpi = 500,
                      formats = c("png", "pdf", "svg"), units = "mm") {
  
  # Create output directory if it doesn't exist
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    message("Created output directory: ", output_dir)
  }
  
  # Save in each format
  for (format in formats) {
    filepath <- file.path(output_dir, paste0(filename, ".", format))
    tryCatch({
      # Use cairo_pdf for PDF format to avoid font issues on Windows
      if (format == "pdf") {
        ggplot2::ggsave(filepath, plot, width = width, height = height, dpi = dpi, units = units,
                        device = grDevices::cairo_pdf)
      } else {
        ggplot2::ggsave(filepath, plot, width = width, height = height, dpi = dpi, units = units)
      }
      message("Saved: ", filepath)
    }, error = function(e) {
      warning("Failed to save ", format, " format: ", e$message)
    })
  }
  
  invisible(NULL)
}