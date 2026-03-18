#' Create Distribution Plot with Binned Data
#' 
#' Creates a bar plot showing the distribution of data across predefined bins.
#' Automatically bins data and saves plot in multiple formats.
#' 
#' @param data A data frame containing the data to plot
#' @param count_column Character string specifying the column name containing count values
#' @param bin_col Character string specifying the column name for bins (if already binned data)
#' @param frequency_col Character string specifying the column name for frequencies (if already binned data)
#' @param filename Output filename without extension (default: \code{"distribution_plot"}).
#' @param output_dir Output directory (default: \code{"plots"}).
#' @param title Plot title (default: "Distribution")
#' @param xlab X-axis label (default: "Bins")
#' @param ylab Y-axis label (default: "Frequency")
#' @param show_stats Logical. If TRUE, shows summary statistics on plot (default: TRUE)
#' @param fill_color Bar fill color in hex format (default: "#3B82F6")
#' @param bar_width Width of bars, between 0 and 1 (default: 0.8)
#' @param axis_angle X-axis text angle in degrees (default: 0)
#' @param width Plot width in mm (default: 180).
#' @param height Plot height in mm (default: 120).
#' @param dpi Resolution in DPI for PNG output (default: 500).
#' @param formats Vector of output formats (default: \code{c("png", "pdf")}).
#' @return A ggplot object
#' @export
#' @examples
#' \dontrun{
#' df <- data.frame(gene = paste0("G", 1:100), count = sample(1:50, 100, replace = TRUE))
#' create_distribution_plot(df, "count", "output/my_plot", 
#'                          title = "Gene Distribution", 
#'                          xlab = "Count Bins", ylab = "Number of Genes")
#' }
create_distribution_plot <- function(data, 
                                     count_column,
                                     bin_col = NULL,
                                     frequency_col = NULL,
                                     filename = "distribution_plot",
                                     output_dir = "plots",
                                     title = "Distribution",
                                     xlab = "Bins",
                                     ylab = "Frequency",
                                     show_stats = TRUE,
                                     fill_color = "#3C548899",
                                     bar_width = 0.8,
                                     axis_angle = 0,
                                     width = 180,
                                     height = 120,
                                     dpi = 500,
                                     formats = c("png", "pdf")) {
  
  # Store original data for statistics calculation BEFORE binning
  original_values <- NULL
  if (show_stats && !is.null(count_column)) {
    original_values <- data[[count_column]]
  }
  
  # Bin the data
  if (is.null(bin_col) && is.null(frequency_col)) {
    freq_table <- bin_data(data, count_column)
    bin_col <- "bin"
    frequency_col <- "frequency"
    data <- freq_table
  }

  # Create plot
  p <- ggplot2::ggplot(data, ggplot2::aes(x = !!sym(bin_col), y = !!sym(frequency_col))) +
    ggplot2::geom_bar(stat = "identity", fill = fill_color, width = bar_width) +
    ggplot2::geom_text(ggplot2::aes(label = !!sym(frequency_col)), vjust = -0.5, size = 6) +
    ggplot2::labs(title = title, x = xlab, y = ylab) +
    theme_custom(axis_angle = axis_angle) +
    ggplot2::scale_y_continuous(labels = scales::comma, 
                                expand = ggplot2::expansion(mult = c(0, 0.2)))
  
  # Add statistics annotation if requested
  if (show_stats && !is.null(original_values)) {
    stats_text <- sprintf(
      "Min: %s \nMedian: %s \nMean: %s \nMax: %s",
      scales::comma(min(original_values, na.rm = TRUE)),
      scales::comma(median(original_values, na.rm = TRUE)),
      scales::comma(round(mean(original_values, na.rm = TRUE))),
      scales::comma(max(original_values, na.rm = TRUE))
    )

    p <- p + ggplot2::annotate("text", 
                               x = Inf, 
                               y = Inf, 
                               label = stats_text,
                               hjust = 1.1, 
                               vjust = 1.1, 
                               size = 6)
  }

  # Save plot
  save_plot(p, 
            filename = filename,
            output_dir = output_dir,
            width = width, 
            height = height, 
            dpi = dpi,
            formats = formats)
  
  invisible(p)
}


#' Bin Data into Predefined Categories
#' 
#' Bins numeric data into predefined categories: 0, 1, 2, 3, 4, 5, 6-10, 11-20, 21-50, 51-100, >100.
#' Automatically adjusts bins to start from 0 if data contains zeros, otherwise starts from 1.
#' 
#' @param data A data frame containing the data to bin
#' @param count_column Character string specifying the column name to bin
#' @return A data frame with two columns: Bin (factor) and Frequency (integer)
#' @export
#' @examples
#' \dontrun{
#' df <- data.frame(gene = c("G1", "G2", "G3"), count = c(1, 5, 25))
#' freq_table <- bin_data(df, "count")
#' }
bin_data <- function(data, count_column) {
  
  # Validate inputs
  if (!is.data.frame(data)) {
    stop("'data' must be a data frame")
  }
  
  if (!count_column %in% names(data)) {
    stop("Column '", count_column, "' not found in data")
  }
  
  counts <- data[[count_column]]
  
  # Check if data contains zero values
  has_zero <- any(counts == 0, na.rm = TRUE)
  
  # Define bins based on presence of zeros
  if (has_zero) {
    bins <- c(0, 1, 2, 3, 4, 5, 6, 11, 21, 51, 101, Inf)
    bin_labels <- c("0", "1", "2", "3", "4", "5", "6-10", "11-20", "21-50", "51-100", ">100")
  } else {
    bins <- c(1, 2, 3, 4, 5, 6, 11, 21, 51, 101, Inf)
    bin_labels <- c("1", "2", "3", "4", "5", "6-10", "11-20", "21-50", "51-100", ">100")
  }
  
  # Cut data into bins
  binned <- cut(counts, 
                breaks = bins, 
                labels = bin_labels, 
                include.lowest = TRUE, 
                right = FALSE)
  
  # Create frequency table
  freq_table <- as.data.frame(table(binned))
  colnames(freq_table) <- c("bin", "frequency")
  freq_table$bin <- factor(freq_table$bin, levels = bin_labels)
  
  invisible(freq_table)
}
