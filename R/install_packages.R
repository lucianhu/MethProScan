#' Install Required Bioconductor Packages
#'
#' @param genome_build Character: "hg38" or "hg19"
#' @param array_type Character: "EPIC" or "450K"
#' @return Character string with annotation package name (invisible)
#' @export
install_packages <- function(genome_build = "hg38", array_type = "EPIC") {
  
  # Packages
  base_pkgs <- c("BiocManager", "remotes", "dplyr", "ggplot2", "ggrepel", "tibble")  

  bio_pkgs <- c(
    # Core methylation packages
    "sesame", "minfi", "missMethyl", "BiocParallel", "sva",
    "GenomicRanges", "SummarizedExperiment",
    
    # Analysis and visualization
    "limma", "Rtsne", "EnhancedVolcano", "ComplexHeatmap"
  )

  # Manifest packages
  manifest_pkg <- switch(array_type,
    "EPIC" = "IlluminaHumanMethylationEPICmanifest",
    "450K" = "IlluminaHumanMethylation450kmanifest",
    stop("array_type must be 'EPIC' or '450K'")
  )
  
  # Install base packages
  for (pkg in base_pkgs) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      message("Installing ", pkg, "...")
      utils::install.packages(pkg, dependencies = TRUE)
    }
  }
  
  # Install Bioconductor packages
  for (pkg in c(bio_pkgs, manifest_pkg)) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      message("Installing ", pkg, "...")
      BiocManager::install(pkg, update = FALSE, ask = FALSE)
    }
  }
  
  # Annotation packages
  if (array_type == "EPIC") {
    if (genome_build == "hg19") {
      anno_pkg <- "IlluminaHumanMethylationEPICanno.ilm10b4.hg19"
      if (!requireNamespace(anno_pkg, quietly = TRUE)) {
        BiocManager::install(anno_pkg, update = FALSE, ask = FALSE)
      }
    } else if (genome_build == "hg38") {
      anno_pkg <- "IlluminaHumanMethylationEPICanno.ilm10b5.hg38"
      if (!requireNamespace(anno_pkg, quietly = TRUE)) {
        remotes::install_github("achilleasNP/IlluminaHumanMethylationEPICmanifest")
        remotes::install_github("achilleasNP/IlluminaHumanMethylationEPICanno.ilm10b5.hg38")
      }
    } else {
      stop("For EPIC array, genome_build must be 'hg19' or 'hg38'.")
    }
    
  } else if (array_type == "450K") {
    anno_pkg <- "IlluminaHumanMethylation450kanno.ilmn12.hg19"
    if (!requireNamespace(anno_pkg, quietly = TRUE)) {
      BiocManager::install(anno_pkg, update = FALSE, ask = FALSE)
    }
  } else {
    stop("Unknown array type. Supported: 'EPIC' or '450K'.")
  }
  
  # Install maxprobes from GitHub
  if (!requireNamespace("maxprobes", quietly = TRUE)) {
    message("Installing maxprobes from GitHub...")
    remotes::install_github("markgene/maxprobes", quiet = TRUE)
  }
  
  message("All packages installed successfully")
  message("Annotation: ", anno_pkg)
  invisible(anno_pkg)
}
