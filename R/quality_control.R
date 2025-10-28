#' Remove Cross-Reactive Probes
#'
#' @param beta Numeric matrix of beta values (probes × samples)
#' @param array_type Character: "EPICv1" or "450k"
#' @return Filtered beta matrix
#' @export
remove_xreactive <- function(beta, array_type = "EPICv1") {
  if (array_type == "EPICv1") {
    array_type <- "EPIC"
  } else if (array_type == "450k") {
    array_type <- "450K"
  }
  xr <- maxprobes::xreactive_probes(array_type = array_type)
  filtered <- beta[!rownames(beta) %in% xr, , drop = FALSE]
  message(sprintf("Removed %d cross-reactive probes\n", nrow(beta) - nrow(filtered)))
  return(filtered)
}

#' Remove SNP-Containing Probes
#'
#' @param beta Numeric matrix of beta values (probes × samples)
#' @param anno Annotation data frame from getAnnotation()
#' @param maf_threshold MAF threshold for filtering (default: 0)
#' @return Filtered beta matrix
#' @export
remove_snp <- function(beta, anno, maf_threshold = 0) {
  matched <- rownames(beta)[rownames(beta) %in% rownames(anno)]
  snp_subset <- anno[matched, ]
  
  snp_probes <- c()
  if ("SBE_maf" %in% names(snp_subset)) {
    snp_probes <- c(snp_probes, 
                   matched[!is.na(snp_subset$SBE_maf) & snp_subset$SBE_maf > maf_threshold])
  }
  if ("CpG_maf" %in% names(snp_subset)) {
    snp_probes <- c(snp_probes,
                   matched[!is.na(snp_subset$CpG_maf) & snp_subset$CpG_maf > maf_threshold])
  }
  
  filtered <- beta[!rownames(beta) %in% unique(snp_probes), , drop = FALSE]
  message(sprintf("Removed %d SNP probes (MAF > %.2f)\n", 
              nrow(beta) - nrow(filtered), maf_threshold))
  return(filtered)
}

#' Remove Sex Chromosome Probes
#'
#' @param beta Numeric matrix of beta values (probes × samples)
#' @param anno Annotation data frame with chromosome info
#' @return Filtered beta matrix
#' @export
remove_sex_chr <- function(beta, anno) {
  chr_col <- intersect(c("chr", "CHR", "Chr", "chromosome"), names(anno))[1]
  
  if (is.na(chr_col)) {
    warning("No chromosome column found")
    return(beta)
  }
  
  sex_probes <- anno$Name[anno[[chr_col]] %in% c("chrX", "X", "chrY", "Y")]
  filtered <- beta[!rownames(beta) %in% sex_probes, , drop = FALSE]
  
  message(sprintf("Removed %d sex chromosome probes\n", nrow(beta) - nrow(filtered)))
  return(filtered)
}

#' Quality Control Pipeline
#'
#' Applies filtering steps:
#'   1. Detection p-value filtering
#'   2. CpG probe selection
#'   3. NA removal
#'   4. Cross-reactive probe removal
#'   5. SNP probe removal
#'   6. Sex chromosome removal (optional)
#'
#' @param MSet MethylSet from minfi
#' @param detection_p Matrix of detection p-values
#' @param prefix Output file prefix (e.g., "Funnorm", "Noob")
#' @param output_dir Directory for output files
#' @param array_type Array type: "EPICv1" or "450k"
#' @param probe_pval_threshold Detection p-value threshold (default: 0.01)
#' @param maf_threshold MAF threshold for SNP filtering (default: 0)
#' @param remove_sex Remove sex chromosome probes (default: TRUE)
#' @return List with beta and M-values matrices
#' @export
quality_control <- function(MSet, detection_p, prefix, output_dir, array_type,
                           probe_pval_threshold = 0.01, maf_threshold = 0, remove_sex = TRUE) {
  
  # Align detection p-values
  detection_p <- detection_p[match(minfi::featureNames(MSet), rownames(detection_p)), ]
  
  # Detection filter - all samples must pass
  keep <- rowSums(detection_p < probe_pval_threshold, na.rm = TRUE) == ncol(detection_p)
  message(sprintf("Removed %d probes (detection_p >= %.2f)\n", sum(!keep), probe_pval_threshold))
  
  MSet <- MSet[keep, ]
  
  # Convert to RatioSet
  if (is(MSet, "MethylSet")) {
    MSet <- minfi::ratioConvert(MSet, what = "both", keepCN = TRUE)
  }
  
  anno <- minfi::getAnnotation(MSet)
  beta <- minfi::getBeta(MSet)
  
  # Filter CpG only
  n_before <- nrow(beta)
  beta <- beta[grepl("^cg", rownames(beta)), , drop = FALSE]
  message(sprintf("Removed %d non-CpG\n", n_before - nrow(beta)))
  
  # Remove NAs
  na_probes <- rowSums(is.na(beta)) > 0
  beta <- beta[!na_probes, , drop = FALSE]
  message(sprintf("Removed %d NA probes\n", sum(na_probes)))
  
  # Remove cross-reactive, SNP, sex chr
  beta <- remove_xreactive(beta, array_type)
  beta <- remove_snp(beta, anno, maf_threshold)
  if (remove_sex) beta <- remove_sex_chr(beta, anno)
  
  message(sprintf("Final: %d probes\n\n", nrow(beta)))
  
  # Get final matrices
  MSet <- MSet[rownames(beta), ]
  m_vals <- minfi::getM(MSet)
  cn <- minfi::getCN(MSet)
  
  # Save
  saveRDS(MSet, file.path(output_dir, sprintf("%s_mset.RDS", prefix)))
  message("Beta range: [", round(min(beta), 3), ", ", 
    round(max(beta), 3), "]\n", sep = "")
  saveRDS(beta, file.path(output_dir, sprintf("%s_beta.RDS", prefix)))
  message("M-value range: [", round(min(m_vals), 3), ", ", 
    round(max(m_vals), 3), "]\n", sep = "")
  saveRDS(m_vals, file.path(output_dir, sprintf("%s_mvals.RDS", prefix)))
  saveRDS(cn, file.path(output_dir, sprintf("%s_cn.RDS", prefix)))
  
  return(list(MSet = MSet, beta = beta, m_values = m_vals, cn = cn))
}