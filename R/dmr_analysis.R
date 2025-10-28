# devtools::install("C:/phD_data/mCSEA-master/R")
# library("mCSEA")
# library("dplyr")
# library("SummarizedExperiment")
# library("GenomicRanges")
# library("minfi")
# set.seed(123)

# # Setup
# reference_level <- "LOW"
# comparison_level <- "HIGH"

# # Load data and prepare inputs
# mset <- readRDS("C:/phD_data/dna_methylation/methylation_results/dmc_analysis/DMC_HIGH_vs_LOW.RDS")
# bval <- getBeta(mset)
# pheno <- as.data.frame(colData(mset)) %>%
#   dplyr::select(group) %>%
#   dplyr::mutate(group = factor(group, levels = c(reference_level, comparison_level)))

# # Create rank vector
# rowdata <- as.data.frame(rowData(mset))
# myRank <- setNames(as.numeric(rowdata$t), rownames(rowdata))

# # ==== 1. Run with built-in database promoters ====
# message("Running mCSEA with built-in promoters...")
# #builtin_results <- mCSEATest(myRank, bval, pheno,
#                              #regionsTypes = "promoters",
#                              #platform = "EPIC", nproc = 4)

# #builtin_df <- builtin_results$promoters %>%
#   #tibble::rownames_to_column("geneName")

# # ==== 2. Run with custom ProActiv promoters ====
# message("Running mCSEA with ProActiv promoters...")

# # Load promoter regions
# promoter_regions <- read.csv("C:/phD_data/proactiv_analysis/promoter_regions_500_500/promoter_regions.csv")
# promoter_gr <- makeGRangesFromDataFrame(promoter_regions, keep.extra.columns = TRUE)

# # Prepare CpG annotations
# cpg_anno <- as.data.frame(minfi::getAnnotation(mset)) %>%
#   dplyr::filter(!is.na(Start_hg38), !is.na(End_hg38)) %>%
#   dplyr::mutate(chr = as.character(chr))

# cpg_gr <- makeGRangesFromDataFrame(cpg_anno,
#                                    seqnames.field = "chr",
#                                    start.field = "Start_hg38",
#                                    end.field = "End_hg38")

# # Find overlaps and create mapping
# overlaps <- findOverlaps(cpg_gr, promoter_gr, ignore.strand = TRUE)
# cpg_promoter_map <- data.frame(
#   cpgName = cpg_anno$Name[queryHits(overlaps)],
#   promoterEnsemblId = promoter_gr$promoterEnsemblId[subjectHits(overlaps)],
#   geneId = promoter_gr$geneId[subjectHits(overlaps)],
#   geneName = promoter_gr$geneName[subjectHits(overlaps)]
# )
# message("Number of unique promoters with CpGs:", length(unique(cpg_promoter_map$promoterEnsemblId)))
# message("Number of unique CpGs mapped to promoters:", length(unique(cpg_promoter_map$cpgName)))
# message("Total CpG-promoter mappings:", nrow(cpg_promoter_map))
# message("Average CpGs per promoter:", round(nrow(cpg_promoter_map) / length(unique(cpg_promoter_map$promoterEnsemblId)), 2))
# message("Average promoters per CpG:", round(nrow(cpg_promoter_map) / length(unique(cpg_promoter_map$cpgName)), 2))
# message("Number of CpGs not mapped to any promoter:", sum(!rownames(bval) %in% cpg_promoter_map$cpgName))
# message("Number of promoters without any mapped CpG:", sum(!promoter_gr$promoterEnsemblId %in% cpg_promoter_map$promoterEnsemblId))
# message("Number of promoters with less than 5 CpGs:", sum(table(cpg_promoter_map$promoterEnsemblId) < 5))
# message("Number of promoters with 5 or more CpGs:", sum(table(cpg_promoter_map$promoterEnsemblId) >= 5))
# message("Number of promoters with 10 or more CpGs:", sum(table(cpg_promoter_map$promoterEnsemblId) >= 10))
# message("Gene have cpgs in promoters:", length(unique(cpg_promoter_map$geneId)))

# # Create custom annotation
# customAnnotation <- split(cpg_promoter_map$cpgName, cpg_promoter_map$promoterEnsemblId)

# # Run mCSEA with custom promoters
# custom_results <- mCSEATest(myRank, bval, pheno, minCpGs = 3,
#                             regionsTypes = NULL,
#                             customAnnotation = customAnnotation,
#                             platform = "EPIC", nproc = 8)

#                             permutation = 100000 round

# # Annotate custom results
# custom_df <- custom_results$custom %>%
#   tibble::rownames_to_column("promoterEnsemblId") %>%
#   dplyr::left_join(
#     cpg_promoter_map %>% 
#       dplyr::select(promoterEnsemblId, geneId, geneName) %>% 
#       dplyr::distinct(),
#     by = "promoterEnsemblId"
#   ) %>%
#   dplyr::rename(meth_pval = pval,
#                 meth_padj = padj,
#                 meth_ES = ES,
#                 meth_NES = NES,
#                 num_CpG = size,
#                 CpG = leadingEdge)

# # Save all results
# output_dir <- "C:/phD_data/dna_methylation/methylation_results/mCSEA_results"
# dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)
# #saveRDS(builtin_results, file.path(output_dir, "mCSEA_builtin_results.RDS"))
# saveRDS(custom_results, file.path(output_dir, "mCSEA_custom_results_age.RDS"))
# #write.csv(builtin_df, file.path(output_dir, "mCSEA_builtin_promoters.csv"), row.names = FALSE)
# write.csv(custom_df, file.path(output_dir, "mCSEA_custom_promoters_age.csv"), row.names = FALSE)
# write.csv(cpg_promoter_map, file.path(output_dir, "cpg_promoter_mapping.csv"), row.names = FALSE)

# # ==== 3. Compare results for PDE4D ====
# #builtin_pde4d <- builtin_df %>% dplyr::filter(geneName == "PDE4D")
# custom_pde4d <- custom_df %>% dplyr::filter(geneName == "PDE4D") %>% dplyr::arrange(meth_padj)

# # View comparison
# #print(builtin_pde4d)
# print(custom_pde4d)

# message("\n=== PDE4D Comparison ===")
# #message("Built-in database: ", nrow(builtin_pde4d), " result(s)")
# message("ProActiv custom: ", nrow(custom_pde4d), " result(s)")

# alternative_promoters <- readRDS("C:/phD_data/proactiv_analysis/alternativePromoters_jr.rds")
# alternative_promoter_up <- alternative_promoters$upReg %>%
#   dplyr::left_join(promoter_regions, by = c("promoterId", "geneId")) %>%
#   dplyr::left_join(custom_df, by = c("promoterEnsemblId", "geneId", "geneName"))
# sum(alternative_promoter_up$meth_padj < 0.05, na.rm = TRUE)
# print(alternative_promoter_up[
#   !is.na(alternative_promoter_up$meth_padj) & alternative_promoter_up$meth_padj < 0.05,
# ])

# write.csv(alternative_promoter_up, "C:/phD_data/proactiv_analysis/alternative_promoter_up_age.csv", row.names = FALSE)
# alternative_promoter_down <- alternative_promoters$downReg %>%
#   dplyr::left_join(promoter_regions, by = c("promoterId", "geneId")) %>%
#   dplyr::left_join(custom_df, by = c("promoterEnsemblId", "geneId", "geneName"))
# sum(alternative_promoter_down$meth_padj < 0.05, na.rm = TRUE)
# print(alternative_promoter_down[
#   !is.na(alternative_promoter_down$meth_padj) & alternative_promoter_down$meth_padj < 0.05,
# ])

# write.csv(alternative_promoter_down, "C:/phD_data/proactiv_analysis/alternative_promoter_down_age.csv", row.names = FALSE)

# alternative_promoter_down[alternative_promoter_down$geneName == "PER3", ]

# alternative_promoter_up_sub <- alternative_promoter_up %>%
#   dplyr::filter(!is.na(meth_padj) & meth_padj < 0.05) %>%
#   dplyr::select(promoterName, geneName, meth_padj, meth_NES, num_CpG)
# alternative_promoter_up_sub

# alternative_promoter_down_sub <- alternative_promoter_down %>%
#   dplyr::filter(!is.na(meth_padj) & meth_padj < 0.05) %>%
#   dplyr::select(promoterName, geneName, meth_padj, meth_NES, num_CpG)
# alternative_promoter_down_sub
