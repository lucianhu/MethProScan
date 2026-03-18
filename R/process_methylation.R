#!/usr/bin/env Rscript

# ============================================================================
# EPICv1 AND 450k METHYLATION DATA PROCESSING PIPELINE
# ============================================================================
#
# This pipeline processes Illumina EPICv1 and 450k methylation array data through:
#   1. IDAT file loading
#   2. Quality control and sample filtering
#   3. Normalization (Funnorm, Noob)
#   4. Probe filtering (detection, cross-reactive, SNPs, sex chromosomes)
#   5. Beta and M-value extraction
#
# Supports:
#   - EPICv1 arrays (hg38/hg19)
#   - 450k arrays (hg19)
#
# ============================================================================

#' Check Required Annotation Packages
#'
#' @param genome_build Character: "hg38" or "hg19"
#' @param array_type Character: "EPICv1" or "450k"
#' @keywords internal
check_annotation_packages <- function(genome_build = "hg38", array_type = "EPICv1") {
  
  # Determine required packages
  if (array_type == "EPICv1") {
    manifest_pkg <- "IlluminaHumanMethylationEPICmanifest"
    anno_pkg <- switch(genome_build,
      hg38 = "IlluminaHumanMethylationEPICanno.ilm10b5.hg38",
      hg19 = "IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
      stop("For EPICv1 array, genome_build must be 'hg19' or 'hg38'")
    )
  } else if (array_type == "450k") {
    manifest_pkg <- "IlluminaHumanMethylation450kmanifest"
    anno_pkg <- "IlluminaHumanMethylation450kanno.ilmn12.hg19"
  } else {
    stop("array_type must be 'EPICv1' or '450k'")
  }
  
  # Check manifest package
  if (!requireNamespace(manifest_pkg, quietly = TRUE)) {
    install_cmd_manifest <- if (array_type == "EPICv1") {
      "  remotes::install_github('achilleasNP/IlluminaHumanMethylationEPICmanifest')"
    } else {
      "  BiocManager::install('IlluminaHumanMethylation450kmanifest')"
    }
    
    stop(
      "Package '", manifest_pkg, "' is required\n",
      "\nInstall it with:\n", install_cmd_manifest, "\n",
      call. = FALSE
    )
  }
  
  # Check annotation package
  if (!requireNamespace(anno_pkg, quietly = TRUE)) {
    install_cmd_anno <- if (anno_pkg == "IlluminaHumanMethylationEPICanno.ilm10b5.hg38") {
      "  remotes::install_github('achilleasNP/IlluminaHumanMethylationEPICanno.ilm10b5.hg38')"
    } else {
      paste0("  BiocManager::install('", anno_pkg, "')")
    }
    
    stop(
      "Package '", anno_pkg, "' is required\n",
      "\nInstall it with:\n", install_cmd_anno, "\n",
      call. = FALSE
    )
  }
  
  message("All required annotation packages available")
  invisible(TRUE)
}

#' Find IDAT File Paths from Metadata
#'
#' @param metadata Data frame or path to CSV file with sample metadata
#' @param idat_col Column name containing IDAT IDs (default: "idat_ffpe")
#' @param sample_col Column name containing sample IDs (default: "rna_kryo")
#' @param group_col Column name for sample grouping (default: "max_class")
#' @param array_col Column name for array platform (default: "array_type")
#' @param idat_dir Root directory containing IDAT files
#' @return Data frame with sample information and IDAT paths
#' @export
find_idat_paths <- function(metadata, 
                             idat_col = "idat_ffpe",
                             sample_col = "rna_kryo", 
                             group_col = "max_class",
                             array_col = "array_type",
                             idat_dir) {
  
  # Read metadata if file path provided
  if (is.character(metadata)) {
    if (!file.exists(metadata)) {
      stop("Metadata file not found: ", metadata)
    }
    meta <- utils::read.csv(metadata, stringsAsFactors = FALSE)
  } else {
    meta <- metadata
  }
    
  if (!all(c(idat_col, sample_col) %in% names(meta))) {
    stop("Required columns missing in metadata")
  }
  
  # Prepare result dataframe
  df <- data.frame(
    idat_id = meta[[idat_col]],
    sample_id = meta[[sample_col]],
    group = if (group_col %in% names(meta)) meta[[group_col]] else NA,
    sex = if ("sex" %in% names(meta)) meta$sex else NA,
    array_type = if (array_col %in% names(meta)) meta[[array_col]] else NA,
    stringsAsFactors = FALSE
  ) |>
    dplyr::filter(!is.na(.data$idat_id), nzchar(.data$idat_id)) |>
    dplyr::distinct(.data$idat_id, .keep_all = TRUE)
  
  # Find IDAT files
  all_files <- list.files(idat_dir, pattern = "\\.idat$", 
                         recursive = TRUE, full.names = TRUE)
  
  if (length(all_files) == 0) stop("No IDAT files in: ", idat_dir)
  
  # Match files
  basenames <- basename(all_files)
  df$grn_idat_path <- sapply(df$idat_id, function(id) {
    match <- all_files[basenames == paste0(id, "_Grn.idat")]
    if (length(match) > 0) match[1] else NA_character_
  })
  
  df$red_idat_path <- sapply(df$idat_id, function(id) {
    match <- all_files[basenames == paste0(id, "_Red.idat")]
    if (length(match) > 0) match[1] else NA_character_
  })
  
  # Filter complete pairs
  df <- df |> dplyr::filter(!is.na(.data$grn_idat_path), !is.na(.data$red_idat_path))
  
  if (nrow(df) == 0) stop("No complete IDAT pairs found")
  
  message(sprintf("Found %d samples with IDAT pairs\n", nrow(df)))
  
  # Add Basename
  df$Basename <- file.path(
    dirname(df$grn_idat_path),
    sub("_Grn\\.idat$", "", basename(df$grn_idat_path))
  )

  invisible(df)
}

#' Methylation Processing Function
#'
#' Complete pipeline for Illumina EPICv1 and 450k array processing.
#'
#' @param metadata Path to CSV metadata file or data frame
#' @param idat_col Column name containing IDAT IDs (default: "idat_ffpe")
#' @param sample_col Column name containing sample IDs (default: "rna_kryo")
#' @param group_col Column name for sample grouping (default: "max_class")
#' @param array_col Column name for array platform (default: "array_type")
#' @param idat_dir Root directory containing IDAT files
#' @param output_dir Output directory (default: "processed_data")
#' @param array_type Array type: "EPICv1" or "450k" (default: "EPICv1")
#' @param genome_build Genome build ("hg38" or "hg19", default: "hg38" for EPICv1, "hg19" for 450k)
#' @param methods Vector: "funnorm" and/or "noob" (default: both)
#' @param sample_qc_threshold Mean detection p-value threshold for samples (default: 0.05)
#' @param probe_pval_threshold Detection p-value threshold (default: 0.01)
#' @param probe_fail_fraction Maximum fraction of samples allowed to fail detection
#'   p-value before a probe is removed. \code{0} = all samples must pass;
#'   \code{0.1} = remove probe only if more than 10% of samples fail (default: 0.1).
#' @param maf_threshold MAF threshold for SNPs (default: 0)
#' @param remove_sex Remove sex chromosome probes (default: TRUE)
#' @param probe_bias_correction Type I/II probe bias correction method: "none", "BMIQ", or "RCP" (default: "none")
#' @param generate_qc_plots Generate QC plots (default: TRUE)
#' @return List with results for each method and metadata
#'
#' @examples
#' \dontrun{
#' # EPICv1 array example
#' results_epic <- process_methylation(
#'   metadata = "samples_epic.csv",
#'   idat_col = "idat_id",
#'   sample_col = "sample_name",
#'   idat_dir = "/path/to/epic_idats",
#'   output_dir = "results_epic",
#'   array_type = "EPICv1",
#'   genome_build = "hg38"
#' )
#' 
#' # 450k array example
#' results_450k <- process_methylation(
#'   metadata = "samples_450k.csv",
#'   idat_col = "idat_id",
#'   sample_col = "sample_name",
#'   idat_dir = "/path/to/450k_idats",
#'   output_dir = "results_450k",
#'   array_type = "450k",
#'   genome_build = "hg19"
#' )
#' }
#' @export
process_methylation <- function(
  metadata, 
  idat_col = "idat_id",
  sample_col = "sample_id",
  group_col = "max_class",
  array_col = "array_type",
  idat_dir, 
  output_dir = "processed_data", 
  array_type = "EPICv1",
  genome_build = NULL,
  methods = c("funnorm", "noob"),
  sample_qc_threshold = 0.05,
  probe_pval_threshold = 0.01,
  probe_fail_fraction = 0.1,
  maf_threshold = 0,
  remove_sex = TRUE,
  probe_bias_correction = "none",
  generate_qc_plots = TRUE
) {

  # Validate inputs
  if (!array_type %in% c("EPICv1", "450k")) stop("array_type: 'EPICv1' or '450k'")
  if (!probe_bias_correction %in% c("none", "BMIQ", "RCP"))
    stop("probe_bias_correction must be 'none', 'BMIQ', or 'RCP'")

  # Set default genome build
  if (is.null(genome_build)) {
    genome_build <- if (array_type == "EPICv1") "hg38" else "hg19"
  }
  
  if (array_type == "450k" && genome_build == "hg38") {
    genome_build <- "hg19"
    warning("450k uses hg19. Switched to hg19.")
  }
  
  if (!all(methods %in% c("funnorm", "noob"))) {
    stop("methods: 'funnorm' and/or 'noob'")
  }
  
  message(sprintf("\n%s\nMETHYLATION PIPELINE: %s | %s | %s\n%s\n",
             strrep("=", 70), array_type, genome_build, 
             paste(methods, collapse = "+"), strrep("=", 70)))
  
  # Check annotation packages
  message("Checking annotation packages...")
  check_annotation_packages(genome_build, array_type)
  
  # Setup
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Step 1: Find IDAT files
  message("\n1. Finding IDAT files...\n")
  samplesheet <- find_idat_paths(metadata, idat_col, sample_col, group_col, array_col, idat_dir)
  
  # Step 2: Read IDAT files
  message("\n2. Reading IDAT files...\n")
  rgSet <- minfi::read.metharray.exp(targets = samplesheet, extended = TRUE, force = TRUE)
  message(sprintf("Loaded: %d samples x %d probes\n", ncol(rgSet), nrow(rgSet)))
  
  # Set annotation
  anno_string <- if (array_type == "EPICv1") {
    switch(genome_build, hg38 = "ilm10b5.hg38", hg19 = "ilm10b4.hg19")
  } else {
    "ilmn12.hg19"
  }
     
  if (array_type == "EPICv1") {
    array_name <- "IlluminaHumanMethylationEPIC"
  } else if (array_type == "450k") {
    array_name <- "IlluminaHumanMethylation450k"
  }
  
  rgSet@annotation <- c(array = array_name, annotation = anno_string)

  # Rename samples
  colnames(rgSet) <- samplesheet$sample_id[match(SummarizedExperiment::colData(rgSet)$idat_id, samplesheet$idat_id)]
  minfi::pData(rgSet)$group <- samplesheet$group[match(SummarizedExperiment::colData(rgSet)$idat_id, samplesheet$idat_id)]
  
  # Step 3: Sample QC
  message("\n3. Sample QC...\n")
  detection_p <- minfi::detectionP(rgSet)
  poor <- colMeans(detection_p, na.rm = TRUE) > sample_qc_threshold
  
  if (sum(poor) > 0) {
    message(sprintf("Removing %d poor samples: %s\n", 
               sum(poor), paste(colnames(rgSet)[poor], collapse = ", ")))
    rgSet <- rgSet[, !poor]
    detection_p <- detection_p[, !poor]
  } else {
    message("No poor-quality samples detected.")
  }
    
  MSet_raw <- minfi::preprocessRaw(rgSet)
  qc <- minfi::getQC(MSet_raw)
  
  # Step 4: Normalization
  results <- list()
  for (method in methods) {
    message(sprintf("\n%s 4. %s Normalization %s\n", 
               strrep("-", 20), toupper(method), strrep("-", 20)))
    
    MSet_norm <- switch(method,
      funnorm = minfi::preprocessFunnorm(rgSet),
      noob = minfi::preprocessNoob(rgSet)
    )
    
    # Step 5: Probe filtering
    message("\n5. Probe filtering...\n")
    results[[method]] <- quality_control(MSet_norm, detection_p, tools::toTitleCase(method),
                                        output_dir, array_type, probe_pval_threshold,
                                        probe_fail_fraction, maf_threshold, remove_sex)

    # Step 5b: Type I/II probe bias correction (BMIQ or RCP)
    if (probe_bias_correction != "none") {
      message(sprintf("\n5b. Applying %s (Type I/II bias correction)...\n", probe_bias_correction))
      corrected <- correct_probe_bias(
        beta = results[[method]]$beta,
        MSet_filtered = results[[method]]$MSet,
        method = method,
        correction = probe_bias_correction,
        output_dir = output_dir
      )
      results[[method]]$beta <- corrected$beta
      results[[method]]$m_values <- corrected$m_values
      results[[method]]$MSet <- corrected$MSet
    }

    if (generate_qc_plots) {
      # Step 6: Generate QC plots
      message("\n6. Generating QC plots...\n")
      qc_plots(MSet_raw = MSet_raw, 
              MSet_norm = MSet_norm, 
              detection_p = detection_p, 
              qc = qc, 
              MSet_filtered = results[[method]]$MSet, 
              prefix = tools::toTitleCase(method), 
              output_dir = output_dir, 
              sample_qc_threshold = sample_qc_threshold, 
              probe_pval_threshold = probe_pval_threshold)
     }
  }
  
  # Metadata
  results$metadata <- list(
    array_type = array_type,
    genome_build = genome_build,
    methods = methods,
    n_samples = ncol(rgSet),
    n_probes_initial = nrow(MSet_raw),
    n_probes_final = nrow(results[[methods[1]]]$beta),
    settings = list(probe_pval_threshold = probe_pval_threshold, maf_threshold = maf_threshold, 
                   remove_sex = remove_sex, sample_qc_threshold = sample_qc_threshold)
  )
  
  # Summary
  writeLines(
    c("Methylation Processing Summary",
      strrep("=", 50),
      sprintf("Array: %s | Build: %s", array_type, genome_build),
      sprintf("Methods: %s", paste(methods, collapse = ", ")),
      sprintf("Samples: %d | Probes: %d -> %d (%.1f%%)",
             results$metadata$n_samples,
             results$metadata$n_probes_initial,
             results$metadata$n_probes_final,
             100 * results$metadata$n_probes_final / results$metadata$n_probes_initial),
      sprintf("Settings: detection_p=%.3f, fail_fraction=%.0f%%, MAF=%.2f, removeSex=%s, bias_correction=%s",
             probe_pval_threshold, probe_fail_fraction * 100, maf_threshold, remove_sex, probe_bias_correction)),
    file.path(output_dir, "summary.txt")
  )
  
  message(sprintf("\n%s\nCOMPLETE: %d samples x %d probes -> %s\n%s\n",
             strrep("=", 70), ncol(rgSet), nrow(results[[methods[1]]]$beta),
             output_dir, strrep("=", 70)))
  
  invisible(results)
}
