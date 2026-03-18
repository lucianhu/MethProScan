
# MethProScan

### 🧬 *Methylation Analysis with Promoter Region Scanning*

### 📖 Overview

**MethProScan** is an R package designed for **DNA methylation array
data analysis**, with a special focus on **promoter regions**. It
provides a complete workflow — from preprocessing and statistical
testing to visualization and biological interpretation.

This package is part of my **PhD project on Brain Epigenomics**. While
similar analysis pipelines can be found elsewhere, **MethProScan**
integrates **visualization and summary statistics** in a way that makes
data exploration **more intuitive, clear, and engaging**.

You don't need to write extra code or ask "how many CpGs are up/down" or
"how many are in promoter regions" — everything is automatically
computed and visualized for you 🧠📊.

## ⚙️ Key Features

- **Comprehensive methylation pipeline** for EPICv1 and EPICv2 arrays
- **Liftover support** — convert EPICv2 probe data to EPICv1 coordinates
  for compatibility
- **Promoter region analysis** — CpG-level and region-level statistical
  testing
- **Quality control (QC)** with plots for probe and sample filtering
- **Automatic summary statistics** (e.g. CpG up/down counts, promoter
  enrichment)
- **Visualization** — volcano plots, MA plots, heatmaps, and
  promoter-specific CpG views
- **Flexible parameters** — thresholds, imputation, batch correction,
  and parallelization

## 🧩 Installation

Install the development version directly from GitHub:

``` r
# install.packages("devtools")
devtools::install_github("lucianhu/MethProScan")
```

Then load the package:

``` r
library(MethProScan)
```

## 🚀 Basic Usage Example

Below are simplified examples demonstrating the main functions.
**Note:** all file paths should be replaced with your own working
directories.

### 1️⃣ Process EPICv1 methylation data

``` r
# Load metadata
metadata <- read.csv("samplesheet.csv", stringsAsFactors = FALSE)
metadata_epicv1 <- metadata[metadata$array_type == "EPICv1", ]

# Run the processing pipeline
results <- process_methylation(
  metadata = metadata_epicv1,
  idat_col = "idat_ffpe",
  sample_col = "rna_kryo",
  group_col = "max_class",
  idat_dir = "data/idat_files",
  output_dir = "results/methylation",
  array_type = "EPICv1",
  genome_build = "hg38",
  remove_sex = TRUE,
  probe_bias_correction = "RCP",
  generate_qc_plots = TRUE
)
```

### 2️⃣ Process and merge EPICv2 → EPICv1 datasets

``` r
# Filter for EPICv2 samples
metadata_epicv2 <- metadata[metadata$array_type == "EPICv2", ]

# Run EPICv2 → EPICv1 liftover pipeline
results <- process_epicv2_to_epicv1(
  metadata = metadata_epicv2,
  idat_dir = "data/idat_files",
  epicv1_mset_path = "results/methylation/Noob_mset.RDS",
  output_dir = "results/epicv1_epicv2_merged",
  idat_col = "idat_ffpe",
  sample_col = "rna_kryo",
  group_col = "max_class",
  array_col = "array_type",
  genome_build = "hg38",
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
m_values    <- results$m_values
phenotype   <- results$phenotype
```

### 3️⃣ Differentially Methylated CpG (DMC) analysis

``` r
mset <- readRDS("results/methylation/Noob_mset.RDS")

diff_dmc <- dmc_analysis(
  mset = mset,
  annotation = NULL,
  beta_cutoff = 0.2,
  fdr_cutoff = 0.05,
  reference_level = "LOW",
  comparison_level = "HIGH",
  output_dir = "results/dmc_analysis"
)
```

### 4️⃣ Prepare promoter-level methylation regions

Maps CpGs to promoter regions, aggregates beta values per promoter,
and applies consistency filters (SD / MAD / Range).

``` r
create_methylation_promoter_regions(
  input_mset = "results/methylation/Noob_BMIQ_mset.RDS",
  input_promoter_regions = "data/promoter_regions.csv",
  output_dir = "results/promoter_regions",
  run_mapping_island_plots = TRUE,
  run_mapping_distribution_plots = TRUE,
  mset_chr_col = "chr",
  promoter_chr_col = "seqnames",
  start_col = "Start_hg38",
  end_col = "End_hg38",
  min_cpgs = 2,
  agg_quantile = 0.75,
  sd_cutoff_on = TRUE,
  mad_cutoff_on = TRUE,
  range_cutoff_on = TRUE,
  sd_cutoff = 0,   # 0 = use knee point automatically
  mad_cutoff = 0,
  range_cutoff = 0,
  save_csv = TRUE,
  save_rds = TRUE
)
```

### 5️⃣ Differentially Methylated Promoter (DMP) analysis

``` r
promoter_beta <- read.csv("results/promoter_regions/promoter_beta_mad_filtered.csv")
cpg_map       <- read.csv("results/promoter_regions/cpg_map.csv")

dmp_results <- dmp_analysis(
  promoter_beta = promoter_beta,
  cpg_map = cpg_map,
  comparison_level = "HIGH",
  reference_level = "LOW",
  beta_cutoff = 0.1,
  fdr_cutoff = 0.05,
  stat_type = "biweight",
  output_dir = "results/dmp_analysis",
  plot_ma = TRUE,
  plot_volcano = TRUE
)
```

### 6️⃣ DMP heatmap

``` r
phenotype <- as.data.frame(SummarizedExperiment::colData(mset))

create_dmp_heatmap(
  promoter_beta = dmp_results$wide_beta,
  promoter_mvals = dmp_results$wide_mval,
  dmp_results = dmp_results$dmp_results,
  phenotype = phenotype,
  top_n = 50,
  filename = "dmp_heatmap",
  output_dir = "results/dmp_analysis",
  title = "Top 50 Differentially Methylated Promoters",
  width = 350,
  height = 300,
  dpi = 500,
  formats = c("png", "pdf")
)
```

### 7️⃣ Visualize CpGs within a specific promoter

``` r
mset    <- readRDS("results/methylation/Noob_mset.RDS")
cpg_map <- read.csv("results/promoter_regions/cpg_map.csv")
phenotype <- as.data.frame(SummarizedExperiment::colData(mset))

# Find all promoters for a gene of interest
gene_of_interest <- "SNHG14"
promoters_of_interest <- cpg_map |>
  dplyr::filter(geneName == gene_of_interest) |>
  dplyr::distinct(promoterId)

# Plot each promoter
for (promoter in promoters_of_interest$promoterId) {
  plot_promoter_cpgs(
    promoterId = promoter,
    cpg_map = cpg_map,
    mset = mset,
    phenotype = phenotype,
    n_cpgs = 10,
    output_dir = "results/promoter_plots"
  )
}
```

## 🧠 Outputs

After running the pipeline, MethProScan produces:

- **Processed methylation objects** (`.RDS`)
- **CpG-level results** (`dmc_all_results.csv`, `dmc_significant.csv`)
- **Promoter-level results** (`promoter_beta_*.csv`, `dmp_results.csv`)
- **Plots**: MA, Volcano, Heatmap, QC, CpG island distribution, promoter
  CpG visualization
- **Summary text file** with up/down counts and significance thresholds

## 🧬 Citation

If you use *MethProScan* in your research, please cite:

> Nguyen, Q. N., *MethProScan: Methylation Analysis with Promoter Region
> Scanning* (PhD project, Heidelberg University).

## 📄 License

This package is distributed under the [MIT License](LICENSE).
