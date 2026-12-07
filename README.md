# SLC6A14 Expression and Pathway Analysis

This repository contains R and Python scripts for analyzing **SLC6A14** expression in TCGA and GTEx bulk transcriptomes, normal-tissue immunohistochemistry (IHC), and tumor single-cell RNA sequencing (scRNA-seq) data. It also includes Hallmark gene set enrichment analysis (GSEA) comparing samples with high and low SLC6A14 expression.

## Scripts and Outputs

| Script | Analysis | Main outputs |
| --- | --- | --- |
| [`01.TCGA_GTEX_DEGs.R`](01.TCGA_GTEX_DEGs.R) | Uses `limma` to compare SLC-family gene expression between primary tumors and normal tissues by primary site. Pools site-level estimates using a random-effects meta-analysis with restricted maximum likelihood (REML) and applies Benjamini–Hochberg (BH) adjustment to the meta-analysis p-values. | `TCGA_GTEX_DEG.xlsx`, `metafor_RE.xlsx`, and a ranked effect-size plot that labels SLC6A family members. Use `ggsave()` to export the plot. |
| [`02.Heatmap_TCGA_GTEX.py`](02.Heatmap_TCGA_GTEX.py) | Calculates mean SLC6A14 TPM by study and harmonized tissue category, then plots a heatmap in the tissue order specified in the script. | `TCGA_GTEX_heatmap.pdf` |
| [`03.IHC.py`](03.IHC.py) | Encodes SLC6A14 staining levels in normal tissues on a scale of 0–3 and calculates weighted staining scores by organ system and cell superclass. | `IHC_heatmap.pdf` |
| [`04.scRNA.py`](04.scRNA.py) | Summarizes the fraction of cells with nonzero SLC6A14 counts and the mean among nonzero counts by tissue and cell class. Plots the fractions and applies independent-samples t-tests to selected cell-class pairs. | `scRNA/boxplot_prop_nonzero.pdf` |
| [`05.GSEA.py`](05.GSEA.py) | Splits samples by median SLC6A14 expression, ranks genes by Welch's t-statistic, and runs preranked GSEA using the Hallmark gene sets. | `SLC6A14/GSEA/`, `GSEA_top10_NES.pdf`, `GSEA.pdf` |

## Input Data

Prepare the input files listed below. The scripts can be run independently once their respective inputs are available. Script 02 uses a preprocessed SLC6A14 expression table.

| Script | File | Format or required columns |
| --- | --- | --- |
| 01 | `TcgaTargetGTEX_phenotype.txt.gz` | Tab-separated sample metadata with `sample`, `_study`, `_sample_type`, and `_primary_site`. |
| 01 | `TcgaTargetGtex_rsem_gene_tpm.gz` | Expression matrix with Ensembl gene IDs in the first column and samples in the remaining columns. |
| 01 | `SLC.xlsx`, `SLC_genes.xlsx` | `SLC.xlsx` contains `Ensembl.ID` and `Name`. The `Genes` column in `SLC_genes.xlsx` specifies which genes appear in the ranked plot. |
| 02 | `TCGA_GTex_SLC6A14.csv.gz` | Gzip-compressed CSV with an index in the first column and data columns `_study`, `tissue_merged`, and `TPM`. |
| 03 | `normal_ihc_data.tsv` | Contains `Gene name`, `Tissue`, `Level`, and `cell_superclass`. Supported `Level` values are `Not detected`, `Low`, `Medium`, and `High`. |
| 04 | `all_cancers_SLC6A14.csv.gz` | Contains `tissue`, `cell_class`, and `gene_count`. The `gene_count` column holds the SLC6A14 count for each cell. |
| 05 | `EBPlusPlusAdjustPANCAN_IlluminaHiSeq_RNASeqV2.geneExp.tsv` | Expression matrix with gene identifiers in the first column and samples in the remaining columns. The script takes the portion of each identifier before the first pipe character as the gene symbol. |
| 05 | `h.all.v2025.1.Hs.symbols.gmt` | MSigDB Hallmark human gene sets, release 2025.1, in gene symbol format. |

## Installation

For **R 4.1 or later**, run the following in the R console.

```r
install.packages(c(
  "dplyr", "tibble", "openxlsx", "tidyr", "ggplot2", "readr",
  "data.table", "stringr", "ggrepel", "metafor", "BiocManager"
))
BiocManager::install(c("limma", "edgeR"))
```

For **Python 3**, install the dependencies from a terminal.

```bash
python3 -m pip install pandas numpy matplotlib seaborn scipy statannotations gseapy
```

## Running the Analyses

### TCGA and GTEx Differential Expression

When launched from the directory containing the scripts, script 01 changes its working directory to `SLC_family/TCGA_GTEX/`. The relative paths in the script expect the following layout.

```text
SLC_family/
├── SLC_genes.xlsx
└── TCGA_GTEX/
    ├── TcgaTargetGTEX_phenotype.txt.gz
    ├── TcgaTargetGtex_rsem_gene_tpm.gz
    └── SLC_family/
        └── SLC.xlsx
```

If your inputs are stored elsewhere, update `setwd()` and the file paths in the script. By default, both Excel outputs are written to `SLC_family/TCGA_GTEX/`.

```bash
Rscript 01.TCGA_GTEX_DEGs.R
```

### Python Analyses

The Python scripts read inputs from the current working directory. Place the required files in the directory containing the scripts and run the commands from there. Before running scripts 03–05 as standalone programs, make the following additions.

- **Script 03** requires `import numpy as np`, `import matplotlib.pyplot as plt`, and `import seaborn as sns`.
- **Script 04** requires `import matplotlib.pyplot as plt` and `import seaborn as sns`. To plot the summary calculated in the script, add `plot = summary` before the first reference to `plot`. Create the `scRNA/` output directory before running the script.
- **Script 05** requires `import pandas as pd`, `import numpy as np`, `import matplotlib.pyplot as plt`, and `from scipy.stats import ttest_ind`.

```bash
python3 02.Heatmap_TCGA_GTEX.py
python3 03.IHC.py
mkdir -p scRNA
python3 04.scRNA.py
python3 05.GSEA.py
```

## Interpreting the Results

- **Cross-tissue differential expression.** `meta_logFC` is the pooled estimate for the `Tumor - Normal` contrast across sites, on the scale of the input expression matrix. `meta_FDR` is the BH-adjusted p-value, and `I2` describes heterogeneity across sites.
- **IHC heatmap.** Each score is the fraction of positive observations multiplied by the mean staining level among positive observations and by `min(1, n / 2)`, where `n` is the number of observations in the group.
- **Single-cell boxplot.** Each point represents a tissue and cell-class combination and shows the fraction of cells with `gene_count > 0`. The plot includes combinations with at least one nonzero count.
- **GSEA.** Samples with SLC6A14 expression strictly above the median form the `High` group. The remaining samples form the `Low` group. The bar chart shows up to ten gene sets with `FDR q-val < 0.05` and `NES > 0`, ranked by normalized enrichment score (NES). `GSEA.pdf` shows the enrichment curve for `HALLMARK_MTORC1_SIGNALING`.
