#!/usr/bin/env Rscript

# ============================================================================
# EPICv2 TO EPICv1 METHYLATION DATA MERGING PIPELINE
# ============================================================================
#
# This pipeline processes Illumina EPICv2 methylation array data and merges with EPICv1:
#   1. IDAT file loading for EPICv2 samples
#   2. SeSAMe-based processing and quality control
#   3. Detection p-value filtering
#   4. Liftover from EPICv2 to EPICv1 format
#   5. Merging with existing EPICv1 dataset
#   6. Optional batch correction (ComBat)
#   7. Beta and M-value extraction with QC plots
#
# Supports:
#   - EPICv2 arrays (with liftover to EPICv1)
#   - Merging of EPICv1 and EPICv2 datasets
#   - Batch effect correction
#
# ============================================================================

#' Check Required Annotation Packages for EPICv2
#'
#' @param genome_build Character: "hg38" or "hg19"
#' @keywords internal
check_annotation_packages_epicv2 <- function(genome_build = "hg38") {
  
  anno_pkg <- switch(genome_build,
    hg38 = "IlluminaHumanMethylationEPICanno.ilm10b5.hg38",
    hg19 = "IlluminaHumanMethylationEPICanno.ilm10b4.hg19",
    stop("genome_build must be 'hg19' or 'hg38'")
  )
  
  if (!requireNamespace(anno_pkg, quietly = TRUE)) {
    install_cmd <- if (anno_pkg == "IlluminaHumanMethylationEPICanno.ilm10b5.hg38") {
      "  remotes::install_github('achilleasNP/IlluminaHumanMethylationEPICanno.ilm10b5.hg38')"
    } else {
      paste0("  BiocManager::install('", anno_pkg, "')")
    }
    
    stop(
      "\n========================================\n",
      "Package '", anno_pkg, "' is required\n",
      "========================================\n",
      "\nInstall it with:\n", install_cmd, "\n",
      call. = FALSE
    )
  }
  
  message("All required packages available")
  invisible(TRUE)
}

#' Find EPICv2 IDAT File Paths from Metadata
#'
#' @param metadata Data frame or path to CSV file with sample metadata
#' @param idat_col Column name containing IDAT IDs (default: "idat_ffpe")
#' @param sample_col Column name containing sample IDs (default: "rna_kryo")
#' @param group_col Column name for sample grouping (default: "max_class")
#' @param array_col Column name for array platform (default: "array_type")
#' @param idat_dir Root directory containing IDAT files
#' @param filter_epicv2 Logical: filter for EPICv2 samples only (default: TRUE)
#' @return Data frame with sample information and IDAT paths
#' @export
find_epicv2_paths <- function(metadata, 
                             idat_col = "idat_ffpe",
                             sample_col = "rna_kryo", 
                             group_col = "max_class",
                             array_col = "array_type",
                             idat_dir,
                             filter_epicv2 = TRUE) {
  
  # Read metadata if file path provided
  if (is.character(metadata)) {
    if (!file.exists(metadata)) {
      stop("Metadata file not found: ", metadata)
    }
    meta <- utils::read.csv(metadata, stringsAsFactors = FALSE)
  } else {
    meta <- metadata
  }
  
  # Filter for EPICv2 if requested
  if (filter_epicv2 && array_col %in% names(meta)) {
    meta <- meta[meta[[array_col]] == "EPICv2", ]
    if (nrow(meta) == 0) {
      stop("No EPICv2 samples found in metadata")
    }
  }
  
  message(sprintf("Processing %d samples", nrow(meta)))
  
  # Get IDAT file paths
  idat_prefixes <- file.path(idat_dir, meta[[idat_col]])
  
  # Check for IDAT files
  check_idat_files <- function(prefix) {
    red_exists <- file.exists(paste0(prefix, "_Red.idat"))
    grn_exists <- file.exists(paste0(prefix, "_Grn.idat"))
    return(red_exists & grn_exists)
  }
  
  existing_files <- sapply(idat_prefixes, check_idat_files)
  
  if (!all(existing_files)) {
    missing_samples <- meta[[idat_col]][!existing_files]
    warning(sprintf("Missing IDAT files for %d samples: %s", 
                    sum(!existing_files), 
                    paste(missing_samples[1:min(5, length(missing_samples))], collapse = ", ")))
    # Filter to existing files
    meta <- meta[existing_files, ]
    idat_prefixes <- idat_prefixes[existing_files]
  }
  
  if (nrow(meta) == 0) {
    stop("No valid IDAT files found")
  }
  
  # Prepare result dataframe
  result <- data.frame(
    idat_id = meta[[idat_col]],
    sample_id = meta[[sample_col]],
    group = if (group_col %in% names(meta)) meta[[group_col]] else NA,
    sex = if ("sex" %in% names(meta)) meta$sex else NA,
    array_type = if (array_col %in% names(meta)) meta[[array_col]] else "EPICv2",
    file = idat_prefixes,
    stringsAsFactors = FALSE
  ) %>%
    dplyr::filter(!is.na(idat_id), nzchar(idat_id)) %>%
    dplyr::distinct(idat_id, .keep_all = TRUE)
  
  message(sprintf("Found %d samples with complete IDAT pairs", nrow(result)))
  return(result)
}

#' Process EPICv2 Data with SeSAMe
#'
#' @param idat_prefixes Character vector of IDAT file prefixes (full paths without _Red/_Grn.idat)
#' @param n_cores Number of cores for parallel processing (default: 4)
#' @param prep SeSAMe preprocessing string (default: "QCDPB")
#' @return List with beta values and quality metrics
#' @export
process_epicv2_sesame <- function(idat_prefixes, n_cores = 4, prep = "QCDPB") {
  
  message("Processing IDATs with SeSAMe...")
  
  # Process to get beta values
  betas <- sesame::openSesame(
    idat_prefixes,
    prep = prep,  # Quality control, dye bias, detection p-values, background
    func = sesame::getBetas,
    BPPARAM = BiocParallel::SnowParam(n_cores)
  )
  
  # Get detection p-values
  pvals <- sesame::openSesame(
    idat_prefixes,
    func = sesame::pOOBAH,
    return.pval = TRUE,
    BPPARAM = BiocParallel::SnowParam(min(4, n_cores))
  )
  
  message(sprintf("Processed %d samples x %d probes", ncol(betas), nrow(betas)))
  
  return(list(beta = betas, detection_p = pvals))
}

#' Quality Control for Methylation Data
#'
#' @param beta Matrix of beta values
#' @param detection_p Matrix of detection p-values
#' @param probe_pval_threshold Detection p-value threshold for PROBES (default: 0.05) 
#' @param sample_threshold Max proportion of samples allowed to fail per probe (default: 0.1)
#' @param sample_qc_threshold Mean detection p-value threshold for SAMPLES (default: 0.05)
#' @return List with filtered beta values and QC metrics
#' @export
quality_control_epicv2 <- function(beta, 
                                   detection_p,
                                   probe_pval_threshold = 0.05,
                                   sample_threshold = 0.1,
                                   sample_qc_threshold = 0.05) {
  
  message("\n--- Quality Control ---")
  
  initial_dims <- dim(beta)
  qc_metrics <- list()
  
  # Filter probes with poor detection
  failed_probes <- rowSums(detection_p > probe_pval_threshold, na.rm = TRUE) > 
                   (ncol(detection_p) * sample_threshold)
  n_failed <- sum(failed_probes)
  pct_failed <- round(100 * n_failed / length(failed_probes), 2)
  
  message(sprintf("Removing %d probes (%.2f%%) with detP > %.2f in > %.0f%% samples", 
                  n_failed, pct_failed, probe_pval_threshold, sample_threshold * 100))
  
  beta_filtered <- beta[!failed_probes, , drop = FALSE]
  detection_p_filtered <- detection_p[!failed_probes, , drop = FALSE]
  
  qc_metrics$probes_failed_detection <- n_failed
  
  # Sample QC: remove poor quality samples
  poor_samples <- colMeans(detection_p_filtered, na.rm = TRUE) > sample_qc_threshold
  
  if (sum(poor_samples) > 0) {
    message(sprintf("Removing %d poor quality samples (mean detP > %.2f)", 
                    sum(poor_samples), sample_qc_threshold))
    beta_filtered <- beta_filtered[, !poor_samples]
    detection_p_filtered <- detection_p_filtered[, !poor_samples]
    qc_metrics$samples_removed <- colnames(beta)[poor_samples]
  } else {
    message("No poor quality samples detected")
    qc_metrics$samples_removed <- character(0)
  }
  
  # Remove probes with NA values
  na_probes <- rowSums(is.na(beta_filtered)) > 0
  if (sum(na_probes) > 0) {
    message(sprintf("Removing %d probes with NA values", sum(na_probes)))
    beta_filtered <- beta_filtered[!na_probes, , drop = FALSE]
    detection_p_filtered <- detection_p_filtered[!na_probes, , drop = FALSE]
  }
  
  qc_metrics$probes_with_na <- sum(na_probes)
  qc_metrics$final_dimensions <- dim(beta_filtered)
  
  message(sprintf("Final dimensions: %d probes x %d samples", 
                  nrow(beta_filtered), ncol(beta_filtered)))
  
  return(list(
    beta = beta_filtered,
    detection_p = detection_p_filtered,
    qc_metrics = qc_metrics
  ))
}

#' Liftover EPICv2 probes to EPICv1 format
#'
#' @param beta_epicv2 Matrix of EPICv2 beta values
#' @param impute Logical: impute missing EPICv1 probes with mean (default: FALSE)
#' @return Matrix of beta values in EPICv1 format
#' @export
liftover_epicv2_to_epicv1 <- function(beta_epicv2, impute = FALSE) {
  
  message("\n--- Lifting over EPICv2 to EPICv1 format ---")
  
  initial_probes <- nrow(beta_epicv2)

  # Collapse to prefix format for liftover
  beta_collapse = sesame::betasCollapseToPfx(beta_epicv2, BPPARAM=BiocParallel::SnowParam(4))
  
  # Perform liftover
  liftovered_beta_epicv1 <- sesame::mLiftOver(
    beta_collapse,
    "EPIC",
    impute = impute
  )
  
  # Remove duplicate probes
  n_duplicates <- sum(duplicated(rownames(liftovered_beta_epicv1)))
  if (n_duplicates > 0) {
    message(sprintf("Removing %d duplicate probes after liftover", n_duplicates))
    liftovered_beta_epicv1 <- liftovered_beta_epicv1[!duplicated(rownames(liftovered_beta_epicv1)), , drop = FALSE]
  }
  
  # Remove probes with NAs
  na_probes <- rowSums(is.na(liftovered_beta_epicv1)) > 0
  if (sum(na_probes) > 0) {
    message(sprintf("Removing %d probes with NA values after liftover", sum(na_probes)))
    liftovered_beta_epicv1 <- liftovered_beta_epicv1[!na_probes, , drop = FALSE]
  }

  message(sprintf("Liftover complete: %d -> %d probes (%.1f%% retained)",
                  initial_probes, nrow(liftovered_beta_epicv1),
                  100 * nrow(liftovered_beta_epicv1) / initial_probes))
  
  return(liftovered_beta_epicv1)
}

#' Merge EPICv1 and liftovered EPICv2 datasets
#'
#' @param liftovered_beta_epicv1 Matrix: EPICv2 data in EPICv1 format
#' @param beta_epicv1 Matrix: Original EPICv1 beta values
#' @param liftovered_pheno_epicv1 Data frame: Phenotype for EPICv2 samples
#' @param pheno_epicv1 Data frame: Phenotype for EPICv1 samples
#' @return List with merged beta values and phenotype
#' @export
merge_methylation_datasets <- function(liftovered_beta_epicv1,
                                      beta_epicv1,
                                      liftovered_pheno_epicv1,
                                      pheno_epicv1) {
  
  message("\n--- Merging Datasets ---")
  
  # Ensure probe names match
  common_probes <- intersect(rownames(liftovered_beta_epicv1), rownames(beta_epicv1))
  
  message(sprintf("Common probes between datasets: %d", length(common_probes)))
  
  # Subset to common probes
  beta_epicv1 <- beta_epicv1[common_probes, , drop = FALSE]
  liftovered_beta_epicv1 <- liftovered_beta_epicv1[common_probes, , drop = FALSE]
  
  # Merge beta matrices
  beta_merged <- cbind(beta_epicv1, liftovered_beta_epicv1)
  
  # Merge phenotype data
  # Ensure array_type column exists
  if (!"array_type" %in% colnames(pheno_epicv1)) {
    pheno_epicv1$array_type <- "EPICv1"
  }
  if (!"array_type" %in% colnames(liftovered_pheno_epicv1)) {
    liftovered_pheno_epicv1$array_type <- "EPICv2"
  }
  
  # Combine phenotype data frames
  all_cols <- intersect(colnames(pheno_epicv1), colnames(liftovered_pheno_epicv1))
  pheno_merged <- rbind(
    pheno_epicv1[, all_cols],
    liftovered_pheno_epicv1[, all_cols]
  )
    
  message(sprintf("Merged dataset: %d probes x %d samples", 
                  nrow(beta_merged), ncol(beta_merged)))
  message(sprintf("  EPICv1 samples: %d", ncol(beta_epicv1)))
  message(sprintf("  EPICv2 samples: %d", ncol(liftovered_beta_epicv1)))
  
  return(list(
    beta = beta_merged,
    phenotype = pheno_merged
  ))
}

#' Apply ComBat Batch Correction
#'
#' @param m_values Matrix of M-values
#' @param phenotype Phenotype data with batch information
#' @param batch_col Column name containing batch information (default: "array_type")
#' @param mod_formula Formula for biological variables to preserve (default: NULL)
#' @param ref_batch Reference batch (default: NULL, uses largest batch)
#' @return Matrix of batch-corrected M-values
#' @export
apply_batch_correction <- function(m_values, phenotype, 
                                   batch_col = "array_type",
                                   mod_formula = NULL,
                                   ref_batch = NULL) {
  
  message("\n--- Applying ComBat batch correction ---")
  
  if (!batch_col %in% colnames(phenotype)) {
    warning("Batch column not found. Skipping batch correction.")
    return(m_values)
  }
  
  batch <- phenotype[[batch_col]]
  
  # Select reference batch intelligently
  if (is.null(ref_batch)) {
    batch_counts <- table(batch)
    ref_batch <- names(batch_counts)[which.max(batch_counts)]
    message(sprintf("Using largest batch as reference: %s (n=%d)", 
                    ref_batch, max(batch_counts)))
  }
  
  # Create model matrix
  if (!is.null(mod_formula)) {
    mod <- stats::model.matrix(mod_formula, data = phenotype)
  } else if ("group" %in% colnames(phenotype) && !all(is.na(phenotype$group))) {
    mod <- stats::model.matrix(~as.factor(group), data = phenotype)
  } else {
    mod <- matrix(1, ncol = 1, nrow = ncol(m_values))
  }
  
  # Apply ComBat
  tryCatch({
    m_corrected <- sva::ComBat(
      dat = m_values,
      batch = batch,
      mod = mod,
      par.prior = TRUE,
      prior.plots = FALSE,
      ref.batch = ref_batch
    )
    message("ComBat correction applied successfully")
    return(m_corrected)
  }, error = function(e) {
    warning(sprintf("ComBat correction failed: %s", e$message))
    return(m_values)
  })
}

#' Create GenomicRatioSet from Beta Values
#'
#' @param beta Matrix of beta values
#' @param phenotype Phenotype data frame
#' @param genome_build Genome build (default: "hg38")
#' @return GenomicRatioSet object
#' @export
create_genomic_ratio_set <- function(beta, phenotype, genome_build = "hg38") {
  
  message("\n--- Creating GenomicRatioSet ---")
  
  # Get annotation based on genome build
  if (genome_build == "hg38") {
    anno <- minfi::getAnnotation("IlluminaHumanMethylationEPICanno.ilm10b5.hg38")
    anno <- anno[!is.na(anno$Start_hg38) & !is.na(anno$End_hg38), ]
    anno <- anno %>%
      as.data.frame() %>% 
      dplyr::rename(start = Start_hg38, end = End_hg38)
    anno_version <- "ilm10b5.hg38"
    
  } else if (genome_build == "hg19") {
    anno <- minfi::getAnnotation("IlluminaHumanMethylationEPICanno.ilm10b4.hg19")
    anno <- anno[!is.na(anno$pos), ]
    anno$start <- anno$pos
    anno$end <- anno$pos
    anno_version <- "ilm10b4.hg19"
    
  } else {
    stop("Unsupported genome build. Use 'hg38' or 'hg19'")
  }
  
  # Select columns to keep
  cols_keep <- c(
    "chr", "start", "end",
    "UCSC_RefGene_Name", "UCSC_RefGene_Group",
    "Islands_Name", "Relation_to_Island", "HMM_Island",
    "Regulatory_Feature_Name", "Regulatory_Feature_Group",
    "Phantom5_Enhancers", "X450k_Enhancer"
  )
  anno <- anno[, cols_keep, drop = FALSE]
  
  # Add feature flags
  anno$Is_Promoter <- as.logical(grepl("Promoter_Associated", anno$Regulatory_Feature_Group, ignore.case = TRUE))
  anno$Is_Enhancer <- as.logical(
    grepl("TRUE", anno$X450k_Enhancer, ignore.case = TRUE) |
    (!is.na(anno$Phantom5_Enhancers) & trimws(anno$Phantom5_Enhancers) != "")
  )
  anno$Is_CpG_Island <- as.logical(grepl("Island", anno$Relation_to_Island, ignore.case = TRUE))

  # Get common CpGs
  common_cpgs <- intersect(rownames(beta), rownames(anno))
  anno_common <- anno[common_cpgs, ]
  beta_common <- beta[common_cpgs, ]
  
  message(sprintf("Using %d CpGs with valid genomic annotations", length(common_cpgs)))
  
  # Create GRanges
  gr <- GenomicRanges::makeGRangesFromDataFrame(
    anno_common,
    seqnames.field = "chr",
    start.field = "start",
    end.field = "end",
    keep.extra.columns = TRUE
  )
  names(gr) <- rownames(anno_common)
  
  # Create GenomicRatioSet
  colData <- as(phenotype[colnames(beta_common), ], "DataFrame")
  
  ratioSet <- minfi::GenomicRatioSet(
    gr = gr,
    Beta = beta_common,
    colData = colData,
    annotation = c(array = "IlluminaHumanMethylationEPIC", annotation = anno_version)
  )
  
  message("GenomicRatioSet created successfully")
  return(ratioSet)
}

#' Main EPICv2 to EPICv1 Processing Pipeline
#'
#' @param metadata Path to CSV metadata file or data frame
#' @param idat_dir Root directory containing IDAT files
#' @param epicv1_mset_path Path to saved EPICv1 MethylSet RDS file
#' @param output_dir Output directory for results
#' @param idat_col Column name containing IDAT IDs (default: "idat_ffpe")
#' @param sample_col Column name containing sample IDs (default: "rna_kryo")
#' @param group_col Column name for sample grouping (default: "max_class")
#' @param array_col Column name for array platform (default: "array_type")
#' @param genome_build Genome build ("hg38" or "hg19", default: "hg38")
#' @param probe_pval_threshold Detection p-value threshold for PROBES (default: 0.05)
#' @param sample_qc_threshold Detection p-value threshold for SAMPLES (default: 0.05)
#' @param sample_threshold Max proportion of failed samples per probe (default: 0.1)
#' @param n_cores Number of cores for parallel processing (default: 4)
#' @param impute_liftover Impute missing probes during liftover (default: FALSE)
#' @param apply_combat Apply ComBat batch correction (default: TRUE)
#' @param generate_qc_plots Generate QC plots (default: TRUE)
#' @param prefix Output file prefix (default: "EPICv2_EPICv1_merged")
#' @return List with all results and processed data
#'
#' @examples
#' \dontrun{
#' results <- process_epicv2_to_epicv1(
#'   metadata_file = "metadata.csv",
#'   idat_dir = "/path/to/idats",
#'   epicv1_mset_path = "original_epicv1.RDS",
#'   output_dir = "results",
#'   apply_combat = TRUE
#' )
#' }
#' @export
process_epicv2_to_epicv1 <- function(
  metadata,
  idat_dir,
  epicv1_mset_path,
  output_dir = "merged_results",
  idat_col = "idat_ffpe",
  sample_col = "rna_kryo",
  group_col = "max_class",
  array_col = "array_type",
  genome_build = "hg38",
  probe_pval_threshold = 0.05,
  sample_qc_threshold = 0.05,
  sample_threshold = 0.1,
  n_cores = 4,
  impute_liftover = FALSE,
  apply_combat = TRUE,
  generate_qc_plots = TRUE,
  prefix = "EPICv2_EPICv1_merged"
) {
  
  message(sprintf("\n%s\nEPICv2 TO EPICv1 MERGING PIPELINE\n%s\n",
                  strrep("=", 70), strrep("=", 70)))
  
  # Check annotation packages
  message("Checking annotation packages...")
  check_annotation_packages_epicv2(genome_build)
  
  # Setup output directory
  dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
  
  # Initialize results list
  results <- list()
  
  # Step 1: Find EPICv2 IDAT files
  message("\n1. Finding EPICv2 IDAT files...\n")
  epicv2_samples <- find_epicv2_paths(
    metadata = metadata,
    idat_col = idat_col,
    sample_col = sample_col,
    group_col = group_col,
    array_col = array_col,
    idat_dir = idat_dir,
    filter_epicv2 = TRUE
  )
  
  # Step 2: Process EPICv2 with SeSAMe
  message("\n2. Processing EPICv2 data with SeSAMe...\n")
  sesame_results <- process_epicv2_sesame(
    idat_prefixes = epicv2_samples$file,
    n_cores = n_cores
  )
  
  # Rename columns to match sample IDs
  colnames(sesame_results$beta) <- epicv2_samples$sample_id
  colnames(sesame_results$detection_p) <- epicv2_samples$sample_id

  # Quality Control
  message("\n3. Quality Control...\n")   
  
  qc_results <- quality_control_epicv2(
    beta = sesame_results$beta,
    detection_p = sesame_results$detection_p,
    probe_pval_threshold = probe_pval_threshold,
    sample_threshold = sample_threshold,
    sample_qc_threshold = sample_qc_threshold
  )
  
  results$qc_metrics <- qc_results$qc_metrics
  
  # Update sample info after QC
  kept_samples <- colnames(qc_results$beta)
  epicv2_samples <- epicv2_samples[epicv2_samples$sample_id %in% kept_samples, ]
  
  # Step 4: Liftover to EPICv1
  message("\n4. Liftover to EPICv1 format...\n")
  liftovered_beta_epicv1 <- liftover_epicv2_to_epicv1(
    beta_epicv2 = qc_results$beta,
    impute = impute_liftover
  )
  
  # Step 5: Load and merge with EPICv1 data
  message("\n5. Loading EPICv1 data and merging...\n")
  
  if (!file.exists(epicv1_mset_path)) {
    stop("EPICv1 MethylSet file not found: ", epicv1_mset_path)
  }
  
  epicv1_mset <- readRDS(epicv1_mset_path)
  beta_epicv1 <- minfi::getBeta(epicv1_mset)
  pheno_epicv1 <- minfi::pData(epicv1_mset)

  message(sprintf("Original dataset: %d probes x %d samples",
                  nrow(beta_epicv1), ncol(beta_epicv1)))
  
  # Create phenotype for EPICv2
  pheno_epicv2 <- data.frame(
    sample_id = epicv2_samples$sample_id,
    group = epicv2_samples$group,
    sex = epicv2_samples$sex,
    array_type = "EPICv2",
    row.names = epicv2_samples$sample_id,
    stringsAsFactors = FALSE
  )
  
  # Merge datasets
  merge_results <- merge_methylation_datasets(
    liftovered_beta_epicv1 = liftovered_beta_epicv1,
    beta_epicv1 = beta_epicv1,
    liftovered_pheno_epicv1 = pheno_epicv2,
    pheno_epicv1 = pheno_epicv1
  )
  
  results$beta <- merge_results$beta
  results$phenotype <- merge_results$phenotype
  
  # Create GenomicRatioSet   
  message("\n6. Creating GenomicRatioSet...\n")
  
  results$ratioSet <- create_genomic_ratio_set(
    beta = results$beta,
    phenotype = results$phenotype
  )
  
  # Re-calculate Beta values
  results$beta <- minfi::getBeta(results$ratioSet)
  
  # Calculate M-values
  results$m_values <- minfi::getM(results$ratioSet)
    
  gr_range <- as.data.frame(SummarizedExperiment::rowRanges(results$ratioSet))
  
  # Batch Correction (optional)
  if (apply_combat) {
    
    message("\n7. Applying ComBat batch correction...\n") 
    
    results$m_corrected <- apply_batch_correction(
      m_values = results$m_values,
      phenotype = results$phenotype,
      batch_col = "array_type"
    )
    
    # Clean non-finite values AFTER batch correction
    non_finite_after <- sum(!is.finite(results$m_corrected))
    if (non_finite_after > 0) {
      message(sprintf("Setting %d non-finite M-values to NA after ComBat", non_finite_after))
      results$m_corrected[!is.finite(results$m_corrected)] <- NA
    }
    
    # M-value to Beta conversion formula
    results$beta_corrected <- 2^results$m_corrected / (2^results$m_corrected + 1)
    
    # Ensure beta values are in valid range [0, 1]
    results$beta_corrected[results$beta_corrected < 0] <- 0
    results$beta_corrected[results$beta_corrected > 1] <- 1
    
    message(sprintf("Beta-corrected value range: [%.4f, %.4f]",
                    min(results$beta_corrected, na.rm = TRUE),
                    max(results$beta_corrected, na.rm = TRUE)))
  }
  
  # Generate QC Plots
  if (generate_qc_plots) {
    
    message("\n8. Generating QC plots...\n")
    
    qc_plots_merged(
      beta = results$beta,
      m_values = results$m_values,
      phenotype = results$phenotype,
      m_corrected = if(apply_combat) results$m_corrected else NULL,
      output_dir = output_dir,
      prefix = prefix,
      gr_range = gr_range
    )
  }

  # Save Results
  message("\n9. Saving results...\n")

  # Save main results
  saveRDS(results$ratioSet, file.path(output_dir, paste0(prefix, "_ratioSet.RDS")))
  saveRDS(results$beta, file.path(output_dir, paste0(prefix, "_beta.RDS")))
  saveRDS(results$m_values, file.path(output_dir, paste0(prefix, "_mvals.RDS")))
  saveRDS(results$phenotype, file.path(output_dir, paste0(prefix, "_phenotype.RDS")))
  
  # Save batch-corrected if available
  if (apply_combat) {
    saveRDS(results$beta_corrected, 
            file.path(output_dir, paste0(prefix, "_beta_corrected.RDS")))
    saveRDS(results$m_corrected, 
            file.path(output_dir, paste0(prefix, "_mvals_corrected.RDS")))
  }
  
  # Create summary report
  summary_text <- c(
    "EPICv2 to EPICv1 Merging Pipeline - Summary Report",
    strrep("=", 70),
    sprintf("Date: %s", Sys.time()),
    sprintf("Output Directory: %s", output_dir),
    "",
    "Dataset Information:",
    sprintf("  Original EPICv1 samples: %d", 
            sum(results$phenotype$array_type == "EPICv1")),
    sprintf("  New EPICv2 samples: %d", 
            sum(results$phenotype$array_type == "EPICv2")),
    sprintf("  Total samples: %d", ncol(results$beta)),
    sprintf("  Total CpGs: %d", nrow(results$beta)),
    "",
    "Quality Control:",
    sprintf("  Probe detection p-value threshold: %.3f", probe_pval_threshold),
    sprintf("  Sample detection p-value threshold: %.3f", sample_qc_threshold),
    sprintf("  Sample threshold: %.1f%%", sample_threshold * 100),
    sprintf("  Probes removed (detection): %d", 
            results$qc_metrics$probes_failed_detection),
    sprintf("  Samples removed (poor quality): %d", 
            length(results$qc_metrics$samples_removed)),
    "",
    "Processing:",
    sprintf("  Batch correction applied: %s", apply_combat),
    sprintf("  QC plots generated: %s", generate_qc_plots),
    sprintf("  Beta value range: [%.3f, %.3f]", 
            min(results$beta, na.rm = TRUE), 
            max(results$beta, na.rm = TRUE)),
    sprintf("  M-value range: [%.3f, %.3f]", 
            min(results$m_values, na.rm = TRUE), 
            max(results$m_values, na.rm = TRUE))
  )
  
  if (apply_combat) {
    summary_text <- c(
      summary_text,
      "",
      "Batch-Corrected Values:",
      sprintf("  Beta-corrected range: [%.3f, %.3f]",
              min(results$beta_corrected, na.rm = TRUE),
              max(results$beta_corrected, na.rm = TRUE)),
      sprintf("  M-corrected range: [%.3f, %.3f]",
              min(results$m_corrected, na.rm = TRUE),
              max(results$m_corrected, na.rm = TRUE))
    )
  }
  
  writeLines(summary_text, file.path(output_dir, paste0(prefix, "_summary.txt")))
  
  message("\nAll files saved to: ", output_dir)
  
  # Final summary
  message(sprintf("\n%s\nPIPELINE COMPLETE\n%s",
                  strrep("=", 70), strrep("=", 70)))
  message(sprintf("Total samples processed: %d", ncol(results$beta)))
  message(sprintf("  - Original EPICv1: %d", 
                  sum(results$phenotype$array_type == "EPICv1")))
  message(sprintf("  - New EPICv2: %d", 
                  sum(results$phenotype$array_type == "EPICv2")))
  message(sprintf("Total CpGs in merged dataset: %d", nrow(results$beta)))
  message(sprintf("Results saved to: %s", output_dir))
  message(strrep("=", 70))
  
  return(results)
}

# ============================================================================
# EXAMPLE USAGE
# ============================================================================

if (FALSE) {  # Set to TRUE to run example
  
  # Load metadata
  metadata <- read.csv("C:/phD_data/dna_methylation/samplesheet_rnaseq_atac_methylation_updated_15102025.csv", stringsAsFactors = FALSE)
  
  # Filter for EPICv2 samples only
  metadata_epicv2 <- metadata[metadata$array_type == "EPICv2", ]
  
  # Run the pipeline
  results <- process_epicv2_to_epicv1(
    metadata_file = metadata_epicv2,
    idat_dir = "C:/phD_data/dna_methylation/dna_methylation_raw",
    epicv1_mset_path = "C:/phD_data/dna_methylation/methylation_results/Noob_mset.RDS",
    output_dir = "C:/phD_data/dna_methylation/methylation_results/epicv1_epicv2_merged",
    idat_col = "idat_ffpe",
    sample_col = "rna_kryo",
    group_col = "max_class",
    array_col = "array_type",
    probe_pval_threshold = 0.05,
    sample_qc_threshold = 0.05,
    sample_threshold = 0.1,
    n_cores = 8,
    impute_liftover = FALSE,
    apply_combat = TRUE,
    generate_qc_plots = TRUE,
    prefix = "EPICv2_EPICv1_merged"
  )
  
  # Access results
  beta_values <- results$beta
  m_values <- results$m_values
  phenotype <- results$phenotype
  
  # If batch correction was applied
  if (!is.null(results$beta_corrected)) {
    beta_corrected <- results$beta_corrected
    m_corrected <- results$m_corrected
  }
}
