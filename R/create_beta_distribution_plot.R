#' Create Beta Value Distribution Comparison Plot
#'
#' @param promoter_beta Long-format beta value data frame with columns: promoterId, sample, mean/median/biweight, group
#' @param stat_type Statistic to plot: "mean", "median", "biweight" or "sd" (default: "mean")
#' @param filename Output filename without extension (default: \code{"beta_distribution"}).
#' @param output_dir Output directory (default: \code{"plots"}).
#' @param base_colors Color palette (default: \code{get_base_colors()}).
#' @param width Plot width in mm (default: 290).
#' @param height Plot height in mm (default: 170).
#' @param dpi Resolution in DPI for PNG output (default: 500).
#' @param formats Vector of output formats (default: \code{c("png", "pdf")}).
#' @param show_stats Show summary statistics on plot (default: TRUE)
#' @param ylim Numeric vector of length 2 to zoom y-axis, e.g. c(0, 20). NULL (default) uses auto-scale.
#' @param y_breaks Numeric vector of y-axis break positions, e.g. seq(0, 20, 5). NULL (default) uses auto breaks.
#' @return ggplot object
#' @export
create_beta_distribution_plot <- function(promoter_beta,
                                         stat_type = "mean",
                                         filename = "beta_distribution",
                                         output_dir = "plots",
                                         base_colors = get_base_colors(),
                                         width = 290, height = 170,
                                         dpi = 500,
                                         formats = c("png", "pdf"),
                                         show_stats = TRUE,
                                         ylim = NULL,
                                         y_breaks = NULL) {
  
  # Validate inputs
  valid_stat_types <- c("mean", "median", "biweight", "sd", "range", "iqr", "mad")
  if (!stat_type %in% valid_stat_types) {
    stop("stat_type must be one of: ",
         paste0("'", valid_stat_types, "'", collapse = ", "))
  }
  
  # Select the statistic column
  promoter_beta$beta_value <- promoter_beta[[stat_type]]
  
  # Calculate summary statistics
  if (show_stats) {
    stat_summary <- promoter_beta |>
      dplyr::group_by(.data$group) |>
      dplyr::summarise(
        mean = mean(.data$beta_value, na.rm = TRUE),
        median = median(.data$beta_value, na.rm = TRUE),
        min = min(.data$beta_value, na.rm = TRUE),
        max = max(.data$beta_value, na.rm = TRUE),
        .groups = "drop"
      )
  }
  
  # Create plot with combined histogram and density
  p <- ggplot(promoter_beta, aes(x = beta_value, fill = group, color = group)) +
    geom_histogram(aes(y = after_stat(density)),
                   bins = 50, alpha = 0.5, 
                   color = "white", linewidth = 0.2,
                   position = "identity") +
    geom_density(fill = NA, linewidth = 0.8) +
    scale_x_continuous(breaks = seq(0, 1, 0.2)) +
    scale_y_continuous(breaks = y_breaks) +
    coord_cartesian(xlim = c(0, 1), ylim = ylim) +
    scale_fill_manual(values = base_colors, name = "Condition") +
    scale_color_manual(values = base_colors, name = "Condition") +
    labs(
      title = paste("Beta Value Distribution -", tools::toTitleCase(stat_type)),
      x = paste(tools::toTitleCase(stat_type), "Beta Value per Promoter Region"),
      y = "Density"
    ) +
    
    theme_custom()
  
  # Add mean lines and statistics
  if (show_stats) {
    p <- p +
      geom_vline(data = stat_summary, 
                 aes(xintercept = mean, color = group),
                 linetype = "dashed", linewidth = 0.6, alpha = 0.8)
    
    n_groups <- nrow(stat_summary)
    x_positions <- if (n_groups == 2) c(0.75, 0.25) else 
                   if (n_groups == 3) c(0.75, 0.50, 0.25) else 
                   seq(0.75, 0.25, length.out = n_groups)
    
    stat_text <- stat_summary |>
      dplyr::mutate(
        x_pos = x_positions,
        y_pos = Inf,
        label = sprintf(
          "%s\nMean: %.3f\nMedian: %.3f\nMin: %.3f\nMax: %.3f",
          .data$group, .data$mean, .data$median, .data$min, .data$max
        )
      )
    
    p <- p +
      geom_text(data = stat_text,
                aes(x = x_pos, y = y_pos, label = label, color = group),
                vjust = 1.2, hjust = 1, size = 7, family = "sans",
                inherit.aes = FALSE, show.legend = FALSE)
    
    message("\nSummary Statistics:")
    print(stat_summary)
  }
  
  # Save plot
  save_plot(plot = p, filename = filename, output_dir = output_dir,
            width = width, height = height, dpi = dpi, formats = formats)

  invisible(p)
}

#' Create Beta Distribution Plot Faceted by Number of CpGs
#'
#' Creates beta value distribution plots (histogram + density) faceted by each
#' unique \code{num_cpgs} value. Saves as multi-page PDF when the number of
#' facet panels exceeds \code{panels_per_page}.
#'
#' @param promoter_beta Data frame with columns: promoterId, group, num_cpgs, and statistic columns
#' @param stat_type Statistic to plot: "mean", "median", "biweight", "sd", "range", "iqr", "mad" (default: "mean")
#' @param n_obs_bins Optional numeric vector of bin boundaries for grouping num_cpgs.
#'   If NULL (default), each unique num_cpgs value gets its own facet panel.
#' @param filename Output filename without extension (default: \code{"beta_distribution_by_cpgs"}).
#' @param output_dir Output directory (default: \code{"plots"}).
#' @param base_colors Color palette (default: \code{get_base_colors()}).
#' @param width Plot width in mm (default: 290).
#' @param height Plot height in mm (default: 200).
#' @param dpi Resolution in DPI for PNG output (default: 500).
#' @param formats Vector of output formats (default: \code{c("png", "pdf")}).
#' @param panels_per_page Number of facet panels per page (default: 9)
#' @param ncol Number of facet columns per page (default: 3)
#' @return List of ggplot objects (one per page), invisibly
#' @export
create_beta_distribution_by_cpgs <- function(promoter_beta,
                                              stat_type = "mean",
                                              n_obs_bins = NULL,
                                              filename = "beta_distribution_by_cpgs",
                                              output_dir = "plots",
                                              base_colors = get_base_colors(),
                                              width = 290, height = 200,
                                              dpi = 500,
                                              formats = c("png", "pdf"),
                                              panels_per_page = 9,
                                              ncol = 3) {

  # Validate stat_type
  valid_stat_types <- c("mean", "median", "biweight", "sd", "range", "iqr", "mad")
  if (!stat_type %in% valid_stat_types) {
    stop("stat_type must be one of: ",
         paste0("'", valid_stat_types, "'", collapse = ", "))
  }

  # Select the statistic column
  promoter_beta$beta_value <- promoter_beta[[stat_type]]

  # Create facet variable
  if (!is.null(n_obs_bins)) {
    # Binned mode
    bin_labels <- paste0(
      utils::head(n_obs_bins, -1), "-",
      ifelse(is.finite(utils::tail(n_obs_bins, -1)),
             as.character(utils::tail(n_obs_bins, -1) - 1), "+")
    )
    promoter_beta$cpg_facet <- cut(
      promoter_beta$num_cpgs,
      breaks = c(n_obs_bins[1] - 1, n_obs_bins),
      labels = paste0("CpGs: ", bin_labels),
      include.lowest = TRUE, right = TRUE
    )
    facet_levels <- levels(promoter_beta$cpg_facet)
  } else {
    # Individual mode: each unique num_cpgs
    cpg_values <- sort(unique(promoter_beta$num_cpgs))
    promoter_beta$cpg_facet <- factor(
      paste0("CpGs: ", promoter_beta$num_cpgs),
      levels = paste0("CpGs: ", cpg_values)
    )
    facet_levels <- levels(promoter_beta$cpg_facet)
  }

  # Remove rows with NA facet
  promoter_beta <- promoter_beta[!is.na(promoter_beta$cpg_facet), ]

  # Calculate number of promoters per facet for subtitles
  facet_counts <- promoter_beta |>
    dplyr::group_by(.data$cpg_facet) |>
    dplyr::summarise(n_promoters = dplyr::n_distinct(.data$promoterId), .groups = "drop")

  # Split facet levels into pages
  n_facets <- length(facet_levels)
  n_pages <- ceiling(n_facets / panels_per_page)

  message(sprintf("Creating %d page(s) for %d facet panels (%s)",
                  n_pages, n_facets, stat_type))

  # Create output directory
  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
  }

  # Build one plot per page
  plot_list <- list()

  for (page in seq_len(n_pages)) {
    start_idx <- (page - 1) * panels_per_page + 1
    end_idx <- min(page * panels_per_page, n_facets)
    page_levels <- facet_levels[start_idx:end_idx]

    page_data <- promoter_beta[promoter_beta$cpg_facet %in% page_levels, ]
    page_data$cpg_facet <- factor(page_data$cpg_facet, levels = page_levels)

    # Add count labels to facet names
    page_counts <- facet_counts[facet_counts$cpg_facet %in% page_levels, ]
    label_map <- stats::setNames(
      paste0(page_counts$cpg_facet, " (n=", page_counts$n_promoters, ")"),
      page_counts$cpg_facet
    )
    page_data$cpg_facet_label <- factor(
      label_map[as.character(page_data$cpg_facet)],
      levels = label_map[page_levels]
    )

    p <- ggplot2::ggplot(page_data, ggplot2::aes(x = beta_value, fill = group, color = group)) +
      ggplot2::geom_histogram(
        ggplot2::aes(y = ggplot2::after_stat(density)),
        bins = 50, alpha = 0.5,
        color = "white", linewidth = 0.2,
        position = "identity"
      ) +
      ggplot2::geom_density(fill = NA, linewidth = 0.8) +
      ggplot2::scale_x_continuous(breaks = seq(0, 1, 0.2)) +
      ggplot2::coord_cartesian(xlim = c(0, 1)) +
      ggplot2::scale_fill_manual(values = base_colors, name = "Condition") +
      ggplot2::scale_color_manual(values = base_colors, name = "Condition") +
      ggplot2::facet_wrap(~ cpg_facet_label, scales = "free_y", ncol = ncol) +
      ggplot2::labs(
        title = paste("Beta Value Distribution by Number of CpGs -",
                      tools::toTitleCase(stat_type)),
        subtitle = sprintf("Page %d / %d", page, n_pages),
        x = paste(tools::toTitleCase(stat_type), "Beta Value"),
        y = "Density"
      ) +
      theme_custom() +
      ggplot2::theme(
        strip.text = ggplot2::element_text(size = 12, face = "bold")
      )

    plot_list[[page]] <- p
  }

  # Save plots
  for (format in formats) {
    if (format == "pdf") {
      pdf_path <- file.path(output_dir, paste0(filename, ".pdf"))
      tryCatch({
        grDevices::cairo_pdf(pdf_path,
                             width = width / 25.4,
                             height = height / 25.4,
                             onefile = TRUE)
        on.exit(grDevices::dev.off(), add = TRUE)
        for (p in plot_list) {
          print(p)
        }
        grDevices::dev.off()
        on.exit(NULL, add = FALSE)
        message("Saved multi-page PDF: ", pdf_path)
      }, error = function(e) {
        try(grDevices::dev.off(), silent = TRUE)
        warning("Failed to save PDF: ", e$message)
      })
    } else {
      for (i in seq_along(plot_list)) {
        page_filename <- if (n_pages == 1) {
          filename
        } else {
          paste0(filename, "_page", i)
        }
        filepath <- file.path(output_dir,
                               paste0(page_filename, ".", format))
        ggplot2::ggsave(filepath, plot_list[[i]],
                        width = width, height = height,
                        dpi = dpi, units = "mm")
        message("Saved: ", filepath)
      }
    }
  }

  message("Beta distribution by CpGs complete!")
  invisible(plot_list)
}

#' Create Beta Value Boxplot per Sample
#'
#' @param promoter_beta Long-format beta value data frame with columns: promoterId, sample, mean/median/biweight, group
#' @param stat_type Statistic to plot: "mean", "median", "biweight" or "sd" (default: "mean")
#' @param filename Output filename without extension (default: \code{"beta_boxplot_samples"}).
#' @param output_dir Output directory (default: \code{"plots"}).
#' @param base_colors Color palette (default: \code{get_base_colors()}).
#' @param width Plot width in mm (default: 290).
#' @param height Plot height in mm (default: 170).
#' @param dpi Resolution in DPI for PNG output (default: 500).
#' @param formats Vector of output formats (default: \code{c("png", "pdf")}).
#' @param show_points Add individual data points (default: FALSE)
#' @return ggplot object
#' @export
create_sample_boxplot <- function(promoter_beta,
                                 stat_type = "mean",
                                 filename = "beta_boxplot_samples",
                                 output_dir = "plots",
                                 base_colors = get_base_colors(),
                                 width = 290, height = 170,
                                 dpi = 500,
                                 formats = c("png", "pdf"),
                                 show_points = FALSE) {
  
  # Validate inputs
  valid_stat_types <- c("mean", "median", "biweight", "sd", "range", "iqr", "mad")
  if (!stat_type %in% valid_stat_types) {
    stop("stat_type must be one of: ",
         paste0("'", valid_stat_types, "'", collapse = ", "))
  }
  
  # Select the statistic column
  promoter_beta$beta_value <- promoter_beta[[stat_type]]
  
  # Create boxplot per sample
  p <- ggplot(promoter_beta, aes(x = sample, y = beta_value, fill = group)) +
    geom_boxplot(alpha = 0.7, outlier.alpha = 0.5) +
    scale_fill_manual(values = base_colors, name = "Condition") +
    scale_y_continuous(breaks = seq(0, 1, 0.2)) +
    coord_cartesian(ylim = c(0, 1)) +
    labs(
      title = paste("Beta Value Distribution per Sample -", tools::toTitleCase(stat_type)),
      x = "Sample",
      y = paste(tools::toTitleCase(stat_type), "Beta Value per Promoter Region")
    ) +
    theme_custom() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1, vjust = 1)
    )
  
  # Add individual points if requested
  if (show_points) {
    p <- p + 
      geom_jitter(width = 0.2, alpha = 0.3, size = 0.5, color = "black")
  }
  
  # Save plot
  save_plot(plot = p, filename = filename, output_dir = output_dir,
            width = width, height = height, dpi = dpi, formats = formats)
  
  # Print summary statistics per sample
  message("\nSummary Statistics per Sample:")
  stat_summary <- promoter_beta |>
    dplyr::group_by(.data$sample, .data$group) |>
    dplyr::summarise(
      mean = mean(.data$beta_value, na.rm = TRUE),
      median = median(.data$beta_value, na.rm = TRUE),
      q25 = quantile(.data$beta_value, 0.25, na.rm = TRUE),
      q75 = quantile(.data$beta_value, 0.75, na.rm = TRUE),
      min = min(.data$beta_value, na.rm = TRUE),
      max = max(.data$beta_value, na.rm = TRUE),
      n = dplyr::n(),
      .groups = "drop"
    )
  print(stat_summary)

  invisible(p)
}
