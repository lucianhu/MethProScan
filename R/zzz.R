if (getRversion() >= "2.15.1") {
  utils::globalVariables(c(
    ".", "Start_hg38", "End_hg38", "cpgName", "logFC", "adj.P.Val",
    "regulation", "AveExpr", "chr", "Name", "UCSC_RefGene_Name",
    "UCSC_RefGene_Group", "Relation_to_Island", "Regulatory_Feature_Group",
    "Is_CpG_Island", "Is_Promoter", "Is_Enhancer",
    "PC1", "PC2", "Group", "Array_Type", "Sample",
    "tSNE1", "tSNE2", "idat_id", "grn_idat_path", "red_idat_path"
  ))
}
