# SLC6A14 Expression and Pathway Analysis

This repository contains R and Python scripts for analyzing **SLC6A14** expression in TCGA and GTEx bulk transcriptomes, normal-tissue immunohistochemistry (IHC), and tumor single-cell RNA sequencing (scRNA-seq) data. It also includes Hallmark gene set enrichment analysis (GSEA) comparing samples with high and low SLC6A14 expression.

## Scripts and Outputs

| Script | Description |
| --- | --- |
| `01.TCGA_GTEX_DEGs.R` | **Differential expression analysis and meta-analysis of 16 cancer types using GTEx normal tissues from corresponding organs as controls.** |
| `02.Heatmap_TCGA_GTEX.py` | **Heatmap visualization comparing mean SLC6A14 transcript levels across normal tissues (GTEx) and corresponding primary tumors (TCGA).** |
| `03.IHC.py` | **Visualization of SLC6A14 protein expression across normal tissues based on immunohistochemistry (IHC) data from the Human Protein Atlas (HPA).** |
| `04.scRNA.py` | **Pan-cancer single-cell transcriptomic analysis of the proportion of SLC6A14-expressing cells across cell lineages and cancer types.** |
| `05.GSEA.py` | **Gene Set Enrichment Analysis (GSEA) comparing SLC6A14-high and SLC6A14-low tumors, including visualization of the top 10 enriched Hallmark pathways ranked by normalized enrichment score (NES) and representative enrichment plots for the MTORC1 signaling pathway.** |
