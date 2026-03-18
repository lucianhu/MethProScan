# CpG-Promoter Mapping

#' Map CpGs to Promoter Regions
#'
#' @param mset Methylation set object
#' @param promoter_regions Data frame with promoter region annotations
#' @param mset_chr_col Column name for chromosome in mset annotation (default: "chr")
#' @param promoter_chr_col Column name for chromosome in promoter regions (default: "seqnames")
#' @param start_col Column name for start coordinate (default: "Start_hg38")
#' @param end_col Column name for end coordinate (default: "End_hg38")
#' @return List with cpg_map (mapping data frame), promoter_gr, and cpg_gr GRanges objects
#' @export
map_cpgs_to_promoters <- function(mset, promoter_regions,
                                  mset_chr_col = "chr",
                                  promoter_chr_col = "seqnames",
                                  start_col = "Start_hg38",
                                  end_col = "End_hg38") {
  message("\nMapping CpGs to Promoters")

  # Prepare CpG annotations
  message("Extracting CpG annotations...")
  cpg_anno <- as.data.frame(minfi::getAnnotation(mset)) |>
    dplyr::filter(!is.na(.data[[start_col]]), !is.na(.data[[end_col]])) |>
    dplyr::mutate(chr = as.character(.data[[mset_chr_col]]))

  message("Total CpGs with valid coordinates: ", nrow(cpg_anno))

  # Find common chromosomes
  common_seqlevels <- intersect(cpg_anno[[mset_chr_col]], promoter_regions[[promoter_chr_col]])
  message("Common chromosomes: ", length(common_seqlevels))

  # Filter to common chromosomes
  cpg_anno_filtered <- cpg_anno |>
    dplyr::filter(.data[[mset_chr_col]] %in% common_seqlevels)

  promoter_regions_filtered <- promoter_regions |>
    dplyr::filter(.data[[promoter_chr_col]] %in% common_seqlevels)

  message("CpGs in common chromosomes: ", nrow(cpg_anno_filtered))
  message("Promoters in common chromosomes: ", nrow(promoter_regions_filtered))

  # Create GRanges objects
  message("\nCreating GenomicRanges objects...")
  cpg_gr <- GenomicRanges::makeGRangesFromDataFrame(
    cpg_anno_filtered,
    seqnames.field = mset_chr_col,
    start.field = start_col,
    end.field = end_col,
    keep.extra.columns = TRUE
  )

  promoter_gr <- GenomicRanges::makeGRangesFromDataFrame(
    promoter_regions_filtered,
    keep.extra.columns = TRUE
  )

  # Find overlaps
  message("Finding overlaps...")
  overlaps <- GenomicRanges::findOverlaps(cpg_gr, promoter_gr, ignore.strand = TRUE)

  # Create mapping data frame
  cpg_promoter_map <- data.frame(
    cpgName = cpg_anno_filtered$Name[S4Vectors::queryHits(overlaps)],
    seqnames = as.character(GenomicRanges::seqnames(cpg_gr)[S4Vectors::queryHits(overlaps)]),
    start = GenomicRanges::start(cpg_gr)[S4Vectors::queryHits(overlaps)],
    end = GenomicRanges::end(cpg_gr)[S4Vectors::queryHits(overlaps)],
    Relation_to_Island = cpg_anno_filtered$Relation_to_Island[S4Vectors::queryHits(overlaps)],
    promoterId = as.character(promoter_gr$promoterId[S4Vectors::subjectHits(overlaps)]),
    promoterName = promoter_gr$promoterName[S4Vectors::subjectHits(overlaps)],
    geneId = promoter_gr$geneId[S4Vectors::subjectHits(overlaps)],
    geneName = promoter_gr$geneName[S4Vectors::subjectHits(overlaps)]
  ) |>
  dplyr::arrange(.data$seqnames, .data$start)

  message("\nMapping complete!")
  message("Total CpG-promoter pairs (before filtering): ", nrow(cpg_promoter_map))

  # Check for multiple mappings
  multi_mapped_cpgs <- cpg_promoter_map |>
    dplyr::group_by(.data$cpgName) |>
    dplyr::filter(dplyr::n() > 1) |>
    dplyr::summarise(n_promoters = dplyr::n(), .groups = "drop")

  if (nrow(multi_mapped_cpgs) > 0) {
    message("\nNOTE: ", nrow(multi_mapped_cpgs), " CpGs map to multiple promoters (overlapping genes)")
    message("  This is biologically correct for overlapping gene regions")
    message("  These CpGs will contribute to multiple DMR tests (accounted for in FDR)")
  }

  invisible(list(
    cpg_map = cpg_promoter_map,
    promoter_gr = promoter_gr,
    cpg_gr = cpg_gr
  ))
}

#' Print Comprehensive CpG-Promoter Mapping Statistics
#'
#' @param cpg_map Data frame with CpG-promoter mappings
#' @param promoter_gr GRanges object with promoter regions
#' @param bval Beta value matrix
#' @noRd
print_mapping_summary <- function(cpg_map, promoter_gr, bval) {
  message("\nCpG-Promoter Mapping Summary")
  
  # Basic counts
  message("\n--- Basic Statistics ---")
  message("Total promoters in annotation: ", length(promoter_gr))
  message("Total CpGs in dataset: ", nrow(bval))
  message("Unique promoters with CpGs: ", length(unique(cpg_map$promoterId)))
  message("Unique CpGs mapped to promoters: ", length(unique(cpg_map$cpgName)))
  message("Total CpG-promoter mappings: ", nrow(cpg_map))
  message("CpGs not mapped to any promoter: ", sum(!rownames(bval) %in% cpg_map$cpgName))
  message("Promoters without any mapped CpG: ", sum(!promoter_gr$promoterId %in% cpg_map$promoterId))
  
  # Mapping density
  message("\n--- Mapping Density ---")
  freq_promoter <- cpg_map |> dplyr::count(.data$promoterId, name = "num_cpgs")
  mean_cpgs_per_promoter <- mean(freq_promoter$num_cpgs)
  message("Average CpGs per promoter: ", round(mean_cpgs_per_promoter, 2))
  
  freq_cpg <- cpg_map |> dplyr::count(.data$cpgName, name = "num_promoters")
  mean_promoters_per_cpg <- mean(freq_cpg$num_promoters)
  message("Average promoters per CpG: ", round(mean_promoters_per_cpg, 2))
  
  # Distribution analysis
  message("\n--- Promoter Coverage Distribution ---")
  cpg_per_promoter <- table(cpg_map$promoterId)
  message("Promoters with < 3 CpGs: ", sum(cpg_per_promoter < 3))
  message("Promoters with 3-9 CpGs: ", sum(cpg_per_promoter >= 3 & cpg_per_promoter < 10))
  message("Promoters with >= 10 CpGs: ", sum(cpg_per_promoter >= 10))
  message("Median CpGs per promoter: ", median(cpg_per_promoter))
  message("Max CpGs in a single promoter: ", max(cpg_per_promoter))
  
  # Gene-level summary
  message("\n--- Gene-Level Summary ---")
  message("Unique genes with CpGs in promoters: ", length(unique(cpg_map$geneId)))
  
}

#' Map CpGs to Promoters and Generate Summary Plots
#'
#' Maps CpG sites from a MethylSet to promoter regions, saves the mapping,
#' and optionally generates CpG island context and distribution plots.
#'
#' @param mset MethylSet or RatioSet object
#' @param bval Beta value matrix (probes x samples)
#' @param promoter_regions Data frame of promoter regions
#' @param mset_chr_col Chromosome column name in mset annotation
#' @param promoter_chr_col Chromosome column name in promoter_regions
#' @param start_col Start position column name in promoter_regions
#' @param end_col End position column name in promoter_regions
#' @param output_dir Output directory for saved files and plots
#' @param run_mapping_island_plots Logical; generate CpG island context pie chart (default: FALSE)
#' @param run_mapping_distribution_plots Logical; generate CpG/promoter distribution plots (default: FALSE)
#' @return List with \code{cpg_map} and \code{promoter_gr} from \code{map_cpgs_to_promoters}
#' @noRd
map_cpgs_step <- function(mset,
                           bval,
                           promoter_regions,
                           mset_chr_col,
                           promoter_chr_col,
                           start_col,
                           end_col,
                           output_dir,
                           run_mapping_island_plots = FALSE,
                           run_mapping_distribution_plots = FALSE) {

  message("\n2. Mapping CpGs to promoter regions...")
  mapping <- map_cpgs_to_promoters(
    mset,
    promoter_regions,
    mset_chr_col = mset_chr_col,
    promoter_chr_col = promoter_chr_col,
    start_col = start_col,
    end_col = end_col
  )

  # Save mapping to CSV
  utils::write.csv(mapping$cpg_map,
                   file.path(output_dir, "cpg_map.csv"),
                   row.names = FALSE)

  # Print summary of mapping
  print_mapping_summary(mapping$cpg_map, mapping$promoter_gr, bval)

  if (run_mapping_island_plots) {
    create_mapping_island_plots(
      cpg_map = mapping$cpg_map,
      output_dir = output_dir
    )
  }

  if (run_mapping_distribution_plots) {
    create_mapping_distribution_plots(
      cpg_map = mapping$cpg_map,
      output_dir = output_dir
    )
  }

  invisible(mapping)
}