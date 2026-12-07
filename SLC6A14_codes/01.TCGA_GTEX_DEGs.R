library(dplyr)
library(tibble)
library(limma)
library(edgeR)
library(openxlsx)
library(tidyr)
library(ggplot2)
library(readr)
library(data.table)
library(stringr)
library(ggrepel)
setwd('./SLC_family/TCGA_GTEX')
meta <- read_tsv(
  "TcgaTargetGTEX_phenotype.txt.gz",
  locale = locale(encoding = "latin1")
)

meta <- meta %>%
  filter(
    `_study` %in% c("GTEX", "TCGA"),
    `_sample_type` %in% c("Normal Tissue", "Primary Tumor")
  ) %>%
  mutate(
    `_primary_site` = str_to_lower(`_primary_site`)
  )

tab <- table(meta$`_primary_site`, meta$`_sample_type`)
keep_sites <- rownames(tab)[rowSums(tab > 0) == 2]
meta <- meta[meta$`_primary_site` %in% keep_sites, ]

tpm <- fread("TcgaTargetGtex_rsem_gene_tpm.gz") |> as.data.frame()
rownames(tpm) <- tpm[,1]
tpm <- tpm[,-1]

common_samples <- intersect(colnames(tpm), meta$sample)
tpm <- tpm[, common_samples]
meta <- meta[match(common_samples, meta$sample), ]

SLC_genes <- read.xlsx('./SLC_family/SLC.xlsx')
rownames(tpm) <- sub("\\..*$", "", rownames(tpm))

common_genes <- intersect(rownames(tpm), SLC_genes$Ensembl.ID)
tpm <- tpm[common_genes, ]

res_list <- list()
primary_sites <- unique(meta$`_primary_site`)

for(site in primary_sites) {
  meta_sub <- meta %>%
    filter(`_primary_site` == site)
  
  if(length(unique(meta_sub$`_sample_type`)) < 2) next
  samples <- meta_sub$sample
  tpm_sub <- tpm[, samples]
  group <- factor(meta_sub$`_sample_type`, levels = c("Normal Tissue", "Primary Tumor"))
  design <- model.matrix(~0 + group)
  colnames(design) <- c("Normal", "Tumor")
  fit <- lmFit(tpm_sub, design)
  contrast.matrix <- makeContrasts(Tumor_vs_Normal = Tumor - Normal, levels = design)
  fit2 <- contrasts.fit(fit, contrast.matrix)
  fit2 <- eBayes(fit2)
  res <- topTable(fit2, coef = "Tumor_vs_Normal", number = Inf, sort.by = "none")
  res$primary_site <- site
  res$gene <- rownames(res)
  res_list[[site]] <- res
}
all_res <- do.call(rbind, res_list)
ensg2symbol <- setNames(SLC_genes$Name, SLC_genes$Ensembl.ID)
all_res$gene_names <- ensg2symbol[all_res$gene]
write.xlsx(all_res, file = "TCGA_GTEX_DEG.xlsx", rowNames = TRUE)

#meta-analysis
library(metafor)
genes <- unique(all_res$gene)
meta_results <- list()
for(g in genes){
  df_gene <- all_res %>% filter(gene == g)
  df_gene <- df_gene %>% mutate(SE = logFC / t)
  res <- rma(yi = logFC, sei = SE, data = df_gene, method="REML")
  meta_results[[g]] <- data.frame(
    genes = g,
    meta_logFC = res$beta,
    meta_SE = res$se,
    meta_p = res$pval,
    I2 = res$I2
  )
}
meta_df <- do.call(rbind, meta_results)
meta_df$meta_FDR <- p.adjust(meta_df$meta_p, method = "BH")
meta_df$gene_names <- ensg2symbol[meta_df$gene]
write.xlsx(meta_df, file = "metafor_RE.xlsx", rowNames = F)

#plot
meta_df <- read.xlsx('metafor_RE.xlsx')
SLC_typical <- read.xlsx('../SLC_genes.xlsx')
meta_df <- meta_df[meta_df$genes %in% SLC_typical$Genes, ]
meta_df <- meta_df %>%
  arrange(meta_logFC) %>%
  mutate(Rank = row_number())
meta_df <- meta_df %>%
  mutate(color = case_when(
    meta_logFC > 1 ~ "#cc7b7b",
    meta_logFC < -1 ~ "#7a93bd",
    TRUE ~ "#E7E8EA"
  ))

ggplot(meta_df, aes(x = Rank, y = meta_logFC, color = color)) +
  geom_point(size = 2) +
  scale_color_identity() + 
  geom_hline(yintercept = c(-1, 1), linetype = "dashed", color = "black") +
  labs(x = "Rank", y = "LFC") +
  theme_minimal() +
  theme(
    plot.title = element_text(hjust = 0.5),
    plot.subtitle = element_text(hjust = 0.5, color = "gray40"),
    panel.grid = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.ticks.x = element_line()
  ) +
  geom_point( 
    data = subset(meta_df, grepl("^SLC6A", gene_names)),
    aes(x = Rank, y = meta_logFC),
    color = "#A8D8B9", size = 2, shape = 16, alpha = 0.8
  ) +
  geom_text_repel(
    data = subset(meta_df, grepl("^SLC6A", gene_names)),
    aes(x = Rank, y = meta_logFC, label = gene_names),
    size = 3,
    box.padding = 0.4,
    point.padding = 0.2,
    segment.color = "grey50"
  )


