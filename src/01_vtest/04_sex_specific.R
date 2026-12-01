# ------------------------------------------------------------------------------
# Sex specific analysis for zygotic
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)
library(DESeq2)
conflicted::conflicts_prefer(dplyr::filter())

# Load data
dat_norm <- readRDS(
  here::here("data/processed/counts/dat_norm.rds")
)
dat_raw <- readRDS(
  here::here("data/processed/counts/dat_raw.rds")
)

# Sex-specific expression ------------------------------------------------------
# Sex calls are made based on the plot below
dat_sex <- dat_norm |> 
  filter(str_detect(sample, "Z")) |> 
  filter(gene_symbol %in% c("msl-2", "Sxl")) |> 
  select(-gene) |> 
  pivot_wider(values_from = counts, names_from = gene_symbol) |> 
  mutate(sex = case_when(`msl-2` > 12 ~ "male",
                         Sxl > 13 ~ "female",
                         .default = "unknown")) 

# Sex for each sample
sex_samples <- dat_sex |> 
  distinct(sample, sex)

# There are five samples with unknown sex 
# These samples are the same as the samples that are outliers in PC1
unknown_sex_samples <- dat_sex |> 
  group_by(genotype, sex) |> 
  arrange(sex, genotype) |> 
  filter(sex == "unknown") |> 
  pull(sample)

# Sex plot
p_msl_sxl <- dat_sex |> 
  ggplot(aes(x = Sxl,
             y = `msl-2`,
             fill = sex,
             shape = genotype)) +
  geom_point(alpha = 0.75,
             size = 4,
             color = "grey20") +
  scale_shape_manual(values = c(23, 22, 21)) +
  scale_fill_manual(values = c("#69c1c4", "#c963e1", "grey80")) +
  theme_minimal() +
  theme(axis.title = element_text(face = "italic"),
        legend.title = element_blank()) +
  guides(fill = guide_legend(override.aes = list(shape  = c(21, 21, 21),
                                                 color = NA)))

ggsave(
  plot = p_msl_sxl,
  here::here("output/figs/sex/msl2_Sxl.pdf"),
  height = 4,
  width = 4,
  units = "in"
)
ggsave(
  plot = p_msl_sxl,
  here::here("output/figs/sex/msl2_Sxl.svg"),
  height = 4,
  width = 4,
  units = "in"
)

# Determine which genes to exclude from zygotic analysis -----------------------

# Load chromosome mappings for all genes
gene_chr <- readRDS(here::here("data/raw/gene_chr.rds")) 

## Run sex specific DESeq2 for exclusion -------

# Count data
counts <- dat_raw |> 
  left_join(sex_samples,
            by = "sample") |> 
  filter(sex != "unknown") |> 
  select(gene, sample, counts) |> 
  pivot_wider(values_from = counts,
              names_from = sample) |> 
  column_to_rownames("gene")

# Meta data for samples
metadata <- sex_samples |> 
  filter(sex != "unknown") |> 
  mutate(sex = factor(sex))

# Create DESeq2 object
dds <- DESeqDataSetFromMatrix(countData = counts,
                              colData = metadata,
                              design = ~ sex)
# Run DESeq
dds <- DESeq(dds)

# Results for sex specific comparison
res <- results(dds, name = "sex_male_vs_female") |>
  as.data.frame() |> 
  rownames_to_column("gene") |> 
  as_tibble() |> 
  left_join(gene_chr,
            by = "gene") |> 
  left_join(read_tsv(
    here::here("data/raw/gene2symbol.tsv"),
    col_names = c("gene", "gene_symbol")))

# Save these sex specific results
saveRDS(
  res,
  here::here("output/sex/deseq_sex_results.rds")
)
write_csv(
  res,
  here::here("output/sex/deseq_sex_results.csv")
)

# Count the number of sex-specific DEGs per chr
sex_degs_chr_tally <- res |>
  filter(padj < 0.05) |> 
  group_by(chromosome_name) |> 
  tally() |> 
  arrange(desc(n))

# Chromosome sex specific plots
p_chr <- sex_degs_chr_tally |> 
  mutate(chromosome_name = factor(chromosome_name,
                                  levels = c("2L", "2R", "3L", "3R",
                                             "X", "Y"))) |> 
  filter(!is.na(chromosome_name)) |> 
  ggplot() +
  geom_col(aes(x = chromosome_name, 
               y = n),
           color = "grey20",
           fill = "grey80") +
  labs(y = "Number of sex-specific genes") +
  theme_minimal() +
  theme(axis.title.x = element_blank())

# Save a per chr tally of DEGs
saveRDS(
  sex_degs_chr_tally,
  here::here("output/sex/sex_degs_chr_tally.rds")
)

# Genes that are sex specific
genes_sex_specific <- res |>
  filter(padj < 0.05) |> 
  pull(gene)

# Save the vector of sex-specific genes
saveRDS(
  genes_sex_specific,
  here::here("output/sex/genes_sex_specific.rds")
)

# Visualize sex specific results ------
res_plot <- res |> 
  mutate(sex_specific_genes = case_when(padj < 0.05 & log2FoldChange > 0 ~"#c963e1",
                                        padj < 0.05 & log2FoldChange < 0 ~ "#69c1c4",
                                        .default = "grey80"))

p_violin <- res_plot |> 
  ggplot(aes(x = log2FoldChange,
             y = -log10(padj),
             fill = sex_specific_genes)) +
  geom_vline(xintercept = 0, 
             color = "grey20") +
  geom_point(shape = 21,
             color = "grey50",
             alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05), 
             color = "grey20",
             linetype = 2) +
  ggrepel::geom_label_repel(dat = res_plot |> 
                              group_by(log2FoldChange > 0) |> 
                              slice_min(padj, n = 1),
                            aes(label = gene_symbol),
                            force = 10,
                            force_pull = 0.01,
                            alpha = 0.6) +
  scale_fill_identity() +
  scale_y_continuous(name = expression("-log"[10]*"(adj. p-value)")) +
  scale_x_continuous(name = expression("log"[2]*"(fold-difference)"),
                     limits = c(-8, 8)) +
  theme_minimal() +
  theme(legend.position = "none")


sf_sex <- cowplot::plot_grid(
  p_msl_sxl,
  p_violin,
  p_chr,
  nrow = 1,
  rel_widths = c(1.5, 1, 0.75),
  labels = c("A", "B", "C")
)

saveRDS(sf_sex, here::here("output/figs/panels/sf_sex.rds"))

ggsave(
  plot = sf_sex,
  here::here("output/figs/sex/sf4.pdf"),
  width = 8,
  height = 3,
  units = "in"
)
ggsave(
  plot = sf_sex,
  here::here("output/figs/sex/sf4.png"),
  width = 8,
  height = 3,
  units = "in"
)
