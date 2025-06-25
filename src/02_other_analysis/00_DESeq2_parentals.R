# ------------------------------------------------------------------------------
# DESeq2 between VT & SK in maternal and zygotic expression
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)
library(DESeq2)
conflicted::conflicts_prefer(dplyr::filter())

# Load data
dat_raw <- readRDS(here::here("data/processed/counts/dat_raw.rds")) |> 
  filter(genotype %in% c("Vermont", "St. Kitts"))
outlier_zygotic_samples <- readRDS(
  here::here("output/qc/outlier_zygotic_samples.rds")
)

# Create maternal only counts matrix
counts_mat <- dat_raw |> 
  filter(stage == "maternal") |> 
  select(gene, sample, counts) |> 
  pivot_wider(values_from = counts,
              names_from = sample) |> 
  column_to_rownames("gene")

# Create zygotic only counts matrix
counts_zyg <- dat_raw |> 
  filter(stage == "zygotic") |> 
  select(gene, sample, counts) |> 
  pivot_wider(values_from = counts,
              names_from = sample) |> 
  column_to_rownames("gene")

# Create zygotic only counts matrix filtered
counts_zyg_filt <- dat_raw |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  filter(stage == "zygotic") |> 
  select(gene, sample, counts) |> 
  pivot_wider(values_from = counts,
              names_from = sample) |> 
  column_to_rownames("gene")

# Meta data for samples
metadata <- tibble(
  sample = colnames(counts)) |> 
  mutate(stage = case_when(str_detect(sample, "M") ~ "maternal",
                           str_detect(sample, "Z") ~ "zygotic"),
         generation = case_when(str_detect(sample, "F2") ~ "F2",
                                .default = "parental"),
         genotype = case_when(str_detect(sample, "V") ~ "VT",
                              str_detect(sample, "S") ~ "SK",
                              str_detect(sample, "F2") ~ "F2")) |> 
  mutate(genotype = factor(genotype))

# Maternal differential expression ---------------------------------------------
# Create DESeq2 object
dds_mat <- DESeqDataSetFromMatrix(
  countData = counts_mat,
  colData = metadata |> 
    filter(stage == "maternal"),
  design = ~ genotype)

# Run DESeq
dds_mat <- DESeq(dds_mat)

# Results as a tibble
res_mat <- results(dds_mat, name = "genotype_VT_vs_SK") |> 
  as.data.frame() |> 
  rownames_to_column("gene") |> 
  as_tibble() |> 
  left_join(read_tsv(
    here::here("data/raw/gene2symbol.tsv"),
    col_names = c("gene", "gene_symbol"))) |> 
  select(gene, gene_symbol, everything())

# Save results
write_csv(
  res_mat,
  here::here("output/parental_degs/maternal_degs.csv")
)
write_tsv(
  res_mat |> 
    filter(padj < 0.05) |> 
    select(gene_symbol),
  here::here("output/parental_degs/maternal_degs_go.txt"),
  col_names = FALSE
)

# Volcano plot of the results
res_mat_plot <- res_mat |> 
  mutate(vt_sk_sig = case_when(padj < 0.05 & log2FoldChange > 0 ~ "#154734" |> 
                                 colorspace::desaturate(amount = 0.2),
                               padj < 0.05 & log2FoldChange < 0 ~ "#FFD100"|> 
                                 colorspace::desaturate(amount = 0.2),
                               .default = "grey80")) 

# Create volcano plot
res_mat_plot |> 
  ggplot(aes(x = log2FoldChange,
             y = -log10(padj),
             fill = vt_sk_sig)) +
  geom_vline(xintercept = 0, 
             color = "grey20") +
  geom_point(shape = 21,
             color = "grey50",
             alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), 
             color = "grey20",
             linetype = 2) +
  ggrepel::geom_label_repel(dat = res_mat_plot |> 
                              group_by(log2FoldChange > 0) |> 
                              slice_min(padj, n = 3),
                            aes(label = gene_symbol),
                            force = 10,
                            force_pull = 0.0001,
                            alpha = 0.6) +
  scale_fill_identity() +
  scale_y_continuous(name = expression("-log"[10]*"(adj. p-value)")) +
  scale_x_continuous(name = expression("log"[2]*"(fold-difference)"),
                     limits = c(-11, 11)) +
  theme_minimal() +
  theme(legend.position = "none")


# Zygotic differential expression ---------------------------------------------
# Create DESeq2 object
dds_zyg <- DESeqDataSetFromMatrix(
  countData = counts_zyg,
  colData = metadata |> 
    filter(stage == "zygotic"),
  design = ~ genotype)

# Run DESeq
dds_zyg <- DESeq(dds_zyg)

# Results as a tibble
res_zyg <- results(dds_zyg, name = "genotype_VT_vs_SK") |> 
  as.data.frame() |> 
  rownames_to_column("gene") |> 
  as_tibble() |> 
  left_join(read_tsv(
    here::here("data/raw/gene2symbol.tsv"),
    col_names = c("gene", "gene_symbol"))) |> 
  select(gene, gene_symbol, everything())

# Save results
write_csv(
  res_zyg,
  here::here("output/parental_degs/zygotic_degs.csv")
)
write_tsv(
  res_zyg |> 
    filter(padj < 0.05) |> 
    select(gene_symbol),
  here::here("output/parental_degs/zygotic_degs_go.txt"),
  col_names = FALSE
)

# Volcano plot of the results
res_zyg_plot <- res_zyg |> 
  mutate(vt_sk_sig = case_when(padj < 0.05 & log2FoldChange > 0 ~ "#154734" |> 
                                 colorspace::desaturate(amount = 0.2),
                               padj < 0.05 & log2FoldChange < 0 ~ "#FFD100"|> 
                                 colorspace::desaturate(amount = 0.2),
                               .default = "grey80")) 

# Create volcano plot
res_zyg_plot |> 
  ggplot(aes(x = log2FoldChange,
             y = -log10(padj),
             fill = vt_sk_sig)) +
  geom_vline(xintercept = 0, 
             color = "grey20") +
  geom_point(shape = 21,
             color = "grey50",
             alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), 
             color = "grey20",
             linetype = 2) +
  ggrepel::geom_label_repel(dat = res_zyg_plot |> 
                              group_by(log2FoldChange > 0) |> 
                              slice_min(padj, n = 3),
                            aes(label = gene_symbol),
                            force = 10,
                            force_pull = 0.0001,
                            alpha = 0.6) +
  scale_fill_identity() +
  scale_y_continuous(name = expression("-log"[10]*"(adj. p-value)")) +
  scale_x_continuous(name = expression("log"[2]*"(fold-difference)"),
                     limits = c(-25, 25)) +
  theme_minimal() +
  theme(legend.position = "none")

# Zygotic differential expression ---------------------------------------------
# Create DESeq2 object
dds_zyg_filt <- DESeqDataSetFromMatrix(
  countData = counts_zyg_filt,
  colData = metadata |> 
    filter(!(sample %in% outlier_zygotic_samples)) |> 
    filter(stage == "zygotic"),
  design = ~ genotype)

# Run DESeq
dds_zyg_filt <- DESeq(dds_zyg_filt)

# Results as a tibble
res_zyg_filt <- results(dds_zyg_filt, name = "genotype_VT_vs_SK") |> 
  as.data.frame() |> 
  rownames_to_column("gene") |> 
  as_tibble() |> 
  left_join(read_tsv(
    here::here("data/raw/gene2symbol.tsv"),
    col_names = c("gene", "gene_symbol"))) |> 
  select(gene, gene_symbol, everything())

# Save results
write_csv(
  res_zyg_filt,
  here::here("output/parental_degs/zygotic_filt_degs.csv")
)
write_tsv(
  res_zyg_filt |> 
    filter(padj < 0.05) |> 
    select(gene_symbol),
  here::here("output/parental_degs/zygotic_filt_degs_go.txt"),
  col_names = FALSE
)

# Volcano plot of the results
res_zyg_filt_plot <- res_zyg_filt |> 
  mutate(vt_sk_sig = case_when(padj < 0.05 & log2FoldChange > 0 ~ "#154734" |> 
                                 colorspace::desaturate(amount = 0.2),
                               padj < 0.05 & log2FoldChange < 0 ~ "#FFD100"|> 
                                 colorspace::desaturate(amount = 0.2),
                               .default = "grey80")) 

# Create volcano plot
res_zyg_filt_plot |> 
  ggplot(aes(x = log2FoldChange,
             y = -log10(padj),
             fill = vt_sk_sig)) +
  geom_vline(xintercept = 0, 
             color = "grey20") +
  geom_point(shape = 21,
             color = "grey50",
             alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), 
             color = "grey20",
             linetype = 2) +
  ggrepel::geom_label_repel(dat = res_zyg_plot |> 
                              group_by(log2FoldChange > 0) |> 
                              slice_min(padj, n = 3),
                            aes(label = gene_symbol),
                            force = 10,
                            force_pull = 0.0001,
                            alpha = 0.6) +
  scale_fill_identity() +
  scale_y_continuous(name = expression("-log"[10]*"(adj. p-value)")) +
  scale_x_continuous(name = expression("log"[2]*"(fold-difference)"),
                     limits = c(-25, 25)) +
  theme_minimal() +
  theme(legend.position = "none")




