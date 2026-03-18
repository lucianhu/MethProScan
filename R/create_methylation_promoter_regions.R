#' Load Methylation Data and Promoter Regions
#'
#' @param mset_path Path to RDS file containing methylation set
#' @param promoter_path Path to CSV file with promoter regions
#' @return List containing mset, beta values, phenotype, DMC results, and promoter regions
#' @noRd
load_methylation_data <- function(mset_path, promoter_path) {
  message("\nLoading Data")
  
  # Load methylation data
  message("Loading methylation set from: ", mset_path)
  mset <- readRDS(mset_path)
  bval <- minfi::getBeta(mset)
  message("Loaded ", nrow(bval), " CpGs and ", ncol(bval), " samples")
  
  # Extract phenotype data
  phenotype <- as.data.frame(SummarizedExperiment::colData(mset)) |>
    dplyr::select(group)

  message("Sample groups: ", paste(table(phenotype$group), collapse = " / "))

  # Load promoter regions
  message("\nLoading promoter regions from: ", promoter_path)
  promoter_regions <- utils::read.csv(promoter_path) |>
    dplyr::mutate(promoterId = as.character(.data$promoterId))
  message("Loaded ", nrow(promoter_regions), " promoter regions")

  invisible(list(
    mset = mset,
    bval = bval,
    phenotype = phenotype,
    promoter_regions = promoter_regions
  ))
}

#' Prepare Methylation Regions (Steps 1–4)
#'
#' Runs the data preparation phase of the methylation analysis pipeline:
#' loading data, mapping CpGs to promoters, aggregating beta values to
#' promoter level, and checking/applying CpG consistency filters.
#'
#' Steps executed:
#' \enumerate{
#'   \item Load methylation set and promoter region data
#'   \item Map CpGs to promoter regions
#'   \item Aggregate beta values per promoter per sample and per group
#'   \item Check CpG consistency (4a) and apply filters (4b)
#' }
#'
#' @param input_mset Path to RDS file containing the methylation set
#' @param input_promoter_regions Path to CSV file with promoter region
#'   annotations
#' @param output_dir Output directory for results and plots
#' @param run_mapping_island_plots Logical; generate CpG island context
#'   pie chart after mapping (Step 2, default: \code{TRUE})
#' @param run_mapping_distribution_plots Logical; generate CpG/promoter
#'   count distribution plots after mapping (Step 2, default: \code{TRUE})
#' @param mset_chr_col Column name for chromosome in mset annotation
#'   (Step 2, default: \code{"chr"})
#' @param promoter_chr_col Column name for chromosome in promoter regions
#'   (Step 2, default: \code{"seqnames"})
#' @param start_col Column name for start coordinate in promoter regions
#'   (Step 2, default: \code{"Start_hg38"})
#' @param end_col Column name for end coordinate in promoter regions
#'   (Step 2, default: \code{"End_hg38"})
#' @param min_cpgs Minimum number of CpGs required per promoter; promoters
#'   below this threshold are excluded before consistency checks
#'   (Step 3, default: \code{2})
#' @param prop_threshold Minimum proportion of samples that must satisfy
#'   \code{metric <= cutoff} for a promoter to pass the consistency filter
#'   (Steps 4a-4b, default: \code{0.75}).
#' @param sd_cutoff_on Logical; apply SD consistency filter
#'   (Step 4b, default: \code{TRUE})
#' @param mad_cutoff_on Logical; apply MAD consistency filter
#'   (Step 4b, default: \code{TRUE})
#' @param range_cutoff_on Logical; apply Range consistency filter
#'   (Step 4b, default: \code{TRUE})
#' @param sd_cutoff SD threshold; \code{0} = use knee point automatically
#'   (Step 4b, default: \code{0})
#' @param mad_cutoff MAD threshold; \code{0} = use knee point automatically
#'   (Step 4b, default: \code{0})
#' @param range_cutoff Range threshold; \code{0} = use knee point automatically
#'   (Step 4b, default: \code{0})
#' @param run_beta_distribution_before_filtered Logical; generate beta distribution
#'   plots before filtering (Step 3, default: \code{FALSE})
#' @param run_beta_distribution_after_filtered Logical; regenerate beta distribution
#'   plots after filtering for each metric (Step 4b, default: \code{FALSE})
#' @param run_mapping_island_plots_filtered Logical; generate CpG island pie chart
#'   for each filtered promoter set (Step 4b, default: \code{FALSE})
#' @param run_mapping_distribution_plots_filtered Logical; generate CpG/promoter
#'   distribution plots for each filtered promoter set
#'   (Step 4b, default: \code{FALSE})
#' @param stat_types Character vector of statistic types to plot in
#'   distribution plots (Steps 3–4b,
#'   default: \code{c("mean","median","biweight","sd","range","iqr","mad")})
#' @param save_csv Logical; save tabular results as CSV files
#'   (default: \code{TRUE})
#' @param save_rds Logical; save combined result as RDS file
#'   (default: \code{TRUE})
#' @return Invisibly, a named list with:
#'   \describe{
#'     \item{mapping}{Output of \code{map_cpgs_step}: \code{cpg_map} and
#'       \code{promoter_gr}}
#'     \item{beta_aggregated}{Output of \code{aggregate_beta_values}}
#'     \item{consistency}{Output of \code{check_consistency_step}:
#'       \code{sd_check}, \code{mad_check}, \code{range_check}}
#'   }
#' @export
create_methylation_promoter_regions <- function(
    input_mset,
    input_promoter_regions,
    output_dir,
    run_mapping_island_plots = TRUE,
    run_mapping_distribution_plots = TRUE,
    mset_chr_col = "chr",
    promoter_chr_col = "seqnames",
    start_col = "Start_hg38",
    end_col = "End_hg38",
    min_cpgs = 2,
    sd_cutoff_on = TRUE,
    mad_cutoff_on = TRUE,
    range_cutoff_on = TRUE,
    sd_cutoff = 0,
    mad_cutoff = 0,
    range_cutoff = 0,
    run_beta_distribution_before_filtered = FALSE,
    run_beta_distribution_after_filtered = FALSE,
    run_mapping_island_plots_filtered = FALSE,
    run_mapping_distribution_plots_filtered = FALSE,
    stat_types = c(
      "mean", "median", "biweight", "sd", "range", "iqr", "mad"
    ),
    save_csv = TRUE,
    save_rds = TRUE,
    prop_threshold = 0.75) {

  if (!file.exists(input_mset)) {
    stop("Methylation set file not found: ", input_mset)
  }
  if (!file.exists(input_promoter_regions)) {
    stop("Promoter regions file not found: ", input_promoter_regions)
  }

  if (!dir.exists(output_dir)) {
    dir.create(output_dir, recursive = TRUE)
    message("Created output directory: ", output_dir)
  }

  # Step 1: Load data
  message("\n1. Loading methylation and promoter data...")
  data <- load_methylation_data(input_mset, input_promoter_regions)

  # Step 2: Map CpGs to promoters
  mapping <- map_cpgs_step(
    mset = data$mset,
    bval = data$bval,
    promoter_regions = data$promoter_regions,
    mset_chr_col = mset_chr_col,
    promoter_chr_col = promoter_chr_col,
    start_col = start_col,
    end_col = end_col,
    output_dir = output_dir,
    run_mapping_island_plots = run_mapping_island_plots,
    run_mapping_distribution_plots = run_mapping_distribution_plots
  )

  # Step 3: Aggregate beta values per promoter
  message("\n3. Aggregating beta values per promoter...")
  beta_aggregated <- aggregate_beta_values(
    bval = data$bval,
    cpg_map = mapping$cpg_map,
    phenotype = data$phenotype,
    output_dir = output_dir,
    save_csv = save_csv,
    save_rds = save_rds
  )

  # Filter to promoters with enough CpGs
  promoter_beta_subset <- beta_aggregated$promoter_beta_sample_long |>
    dplyr::filter(.data$num_cpgs >= min_cpgs)

  # Beta distribution plots before filtering
  if (run_beta_distribution_before_filtered) {
    message("\nCreating beta value distribution plots (before filtering)...")
    for (stat in stat_types) {
      create_beta_distribution_plot(
        promoter_beta = promoter_beta_subset,
        stat_type = stat,
        filename = paste0("dis_beta_", stat, "_before_filtered"),
        output_dir = output_dir
      )
      create_beta_distribution_by_cpgs(
        promoter_beta = promoter_beta_subset,
        stat_type = stat,
        filename = paste0("dis_beta_by_cpgs_", stat, "_before_filtered"),
        output_dir = output_dir
      )
      create_sample_boxplot(
        promoter_beta = promoter_beta_subset,
        stat_type = stat,
        filename = paste0("beta_by_sample_", stat, "_before_filtered"),
        output_dir = output_dir
      )
    }
  }

  # Step 4a: Check CpG consistency thresholds
  consistency <- check_consistency_step(
    promoter_beta = promoter_beta_subset,
    prop_threshold = prop_threshold,
    output_dir = output_dir
  )

  # Step 4b: Apply consistency filters and re-plot distributions
  consistency_filtered <- apply_consistency_filters_step(
    consistency = consistency,
    promoter_beta = promoter_beta_subset,
    cpg_map = mapping$cpg_map,
    sd_cutoff_on = sd_cutoff_on,
    mad_cutoff_on = mad_cutoff_on,
    range_cutoff_on = range_cutoff_on,
    sd_cutoff = sd_cutoff,
    mad_cutoff = mad_cutoff,
    range_cutoff = range_cutoff,
    prop_threshold = prop_threshold,
    save_csv = save_csv,
    save_rds = save_rds,
    run_beta_distribution_after_filtered = run_beta_distribution_after_filtered,
    run_mapping_island_plots_filtered = run_mapping_island_plots_filtered,
    run_mapping_distribution_plots_filtered = run_mapping_distribution_plots_filtered,
    stat_types = stat_types,
    output_dir = output_dir
  )

  invisible(list(
    mapping = mapping,
    beta_aggregated = beta_aggregated,
    consistency = consistency,
    consistency_filtered = consistency_filtered
  ))
}
