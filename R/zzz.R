if (getRversion() >= "2.15.1") {
  utils::globalVariables(c(
    # Existing variables
    ".", "seqnames", "start", "end", "Start_hg38", "End_hg38", "cpgName", "logFC", "adj.P.Val",
    "regulation", "AveExpr", "chr", "Name", "UCSC_RefGene_Name",
    "UCSC_RefGene_Group", "Relation_to_Island", "Regulatory_Feature_Group",
    "Is_CpG_Island",
    "PC1", "PC2", "Group", "Array_Type", "Sample",
    "tSNE1", "tSNE2", "idat_id", "grn_idat_path", "red_idat_path",
    "beta_diff", "is.sig",

    # Promoter analysis variables
    "promoterId", "promoterName", "geneId", "geneName", "group",

    # Beta value variables
    "beta_value", "mean_beta", "median_beta", "biweight_beta", "sd_beta", "mean_beta_diff",
    "mean", "median", "min", "max",

    # Regulation variables
    "regulation_meth",

    # CpG and annotation variables
    "cpg_relation", "regulatory_feature", "geneGroup",

    # Count and summary variables
    "Count", "Percentage", "Label", "Significant",

    # Statistical variables
    "P.Value", "correlation",

    # Sample variables
    "n_samples", "n",

    # Plot position variables
    "x_pos", "y_pos", "label",

    # Consistency check variables
    "n_cpgs", "cv_beta", "range_beta", "sample",

    # UMAP plot variables
    "UMAP1", "UMAP2",

    # Beta aggregation column names (used in pivot_wider values_from)
    "biweight", "iqr", "num_cpgs",

    # Distribution plot probe type variable
    "type",

    # Function referenced but defined elsewhere
    "create_heatmap_plot"
  ))
}
