# ------------------------------------------------------------------------------
# Quality control, dimensional reduction, and filtering
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)
library(DESeq2)

# Plot colors
source(here::here("src/color_theme.R"))

# Load data
dat_raw <- readRDS(
  here::here("data/processed/counts/dat_raw.rds")
)
dat_norm <- readRDS(
  here::here("data/processed/counts/dat_norm.rds")
)
dds <- readRDS(
  here::here("data/processed/counts/dds.rds")
)
sample_table <- readRDS(
  here::here("data/processed/counts/sample_table.rds")
)
outlier_zygotic_samples <- readRDS(
  here::here("output/qc/outlier_zygotic_samples.rds")
)

# Define set of maternal and zygotic genes that will be tested -----------------

# Define minimum sample numbers for v-test
n_f2_min <- 5
n_par_min <- 2

# Number of genes in all samples, min_samples, any samples
dat_raw |> 
  filter(counts > 0) |>
  filter(stage == "maternal") |> 
  group_by(gene, genotype) |> 
  tally() |> 
  pivot_wider(names_from = genotype,
              values_from = n) |> 
  mutate(group_n = case_when(
    F2 == 9 & `St. Kitts` == 3 & Vermont == 3 ~ "all",
    F2 >= n_f2_min & `St. Kitts` >= n_par_min & Vermont >= n_par_min ~
      "min",
    .default = "any")) |> 
  group_by(group_n) |> 
  tally()

dat_raw |> 
  filter(counts > 0) |>
  filter(stage == "zygotic") |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  group_by(gene, genotype) |> 
  tally() |> 
  pivot_wider(names_from = genotype,
              values_from = n) |> 
  mutate(group_n = case_when(
    F2 == 9 & `St. Kitts` == 3 & Vermont == 4 ~ "all",
    F2 >= n_f2_min & `St. Kitts` >= n_par_min & Vermont >= n_par_min ~
      "min",
    .default = "any")) |> 
  group_by(group_n) |> 
  tally()

## Maternal genes ----
genes_maternal <- dat_raw |> 
  filter(counts > 0 & stage == "maternal") |> 
  group_by(gene, genotype) |> 
  tally() |> 
  pivot_wider(names_from = genotype,
              values_from = n) |> 
  filter(F2 >= n_f2_min & `St. Kitts` >= n_par_min, Vermont >= n_par_min) |> 
  pull(gene)

# Save 
saveRDS(genes_maternal, here::here("output/genes_to_test/maternal.rds"))

## Zygotic genes ----
genes_zygotic <- dat_raw |> 
  filter(counts > 0 & stage == "zygotic") |> 
  group_by(gene, genotype) |> 
  tally() |> 
  pivot_wider(names_from = genotype,
              values_from = n) |> 
  filter(F2 >= n_f2_min & `St. Kitts` >= n_par_min, Vermont >= n_par_min) |> 
  pull(gene)

# Save
saveRDS(genes_zygotic, here::here("output/genes_to_test/zygotic.rds"))


gene_stage <- dat_raw |> 
  filter(counts > 0) |> 
  distinct(gene, stage) 

gene_stage |> 
  group_by(stage) |> 
  tally()

maternal_only <- gene_stage |> 
  filter(stage == "maternal") |>  
  anti_join(gene_stage |> filter(stage == "zygotic"),
            by = "gene") |> 
  pull(gene)

zygotic_only <- gene_stage |>  
  filter(stage == "zygotic") |>
  anti_join(gene_stage |> filter(stage == "maternal"),
            by = "gene") |> 
  pull(gene)

length(maternal_only)
length(zygotic_only)


# Normality check for the F2 ---------------------------------------------------

# Maternal genes
normality_check <- dat_norm |>
  filter(gene %in% genes_maternal & stage == "maternal") |>
  group_by(gene) |>
  filter(generation == "F2") |> 
  summarise(p_shapiro = shapiro.test(counts)$p.value) |>
  mutate(normal = p_shapiro > 0.05)

# Number of normal genes
normality_check |> 
  group_by(normal) |> 
  tally()


# Zygotic genes
normality_check <- dat_norm |>
  filter(gene %in% genes_zygotic & stage == "zygotic") |>
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  group_by(gene) |>
  filter(generation == "F2") |> 
  summarise(p_shapiro = shapiro.test(counts)$p.value) |>
  mutate(normal = p_shapiro > 0.05)

# Number of normal genes
normality_check |> 
  group_by(normal) |> 
  tally()

# Per-sample quality control figures -------------------------------------------

# Quick plot of the histogram raw counts across all samples
dat_raw |> 
  ggplot(aes(x = counts)) +
  geom_histogram(bins = 50,
                 color = "grey20",
                 fill = "grey80") +
  labs(x = expression("counts"),
       y = "Number of genes") +
  scale_x_continuous(transform = "log10", 
                     breaks = c(1, 10, 100, 1000, 10000, 10000, 100000),
                     labels = scales::comma_format()) +
  theme_bw() +
  theme(strip.background = element_rect(fill = "grey95")) +
  facet_wrap(~sample,
             nrow = 10)

# Tally of the number of genes and counts per sample
dat_tally_counts <- dat_raw |> 
  filter(counts > 0) |> 
  group_by(sample) |> 
  group_by(sample) |> 
  add_tally(name = "n_genes") |> 
  summarize(n_genes = mean(n_genes),
            median_count = median(counts),
            n_total_reads = sum(counts)) |> 
  full_join(sample_table) |> 
  arrange(stage, generation, genotype) |> 
  mutate(stage = factor(stage, 
                        levels = c("maternal", "zygotic"),
                        labels = c("Stage 2", "Stage 5")),
         genotype = factor(genotype, 
                           levels = c("St. Kitts", "Vermont", "F2"))) |> 
  arrange(desc(stage), desc(genotype))

# Total number of reads
p_n_reads <- dat_tally_counts |> 
  mutate(sample = factor(sample, levels = dat_tally_counts$sample)) |> 
  ggplot() +
  geom_col(aes(y = sample,
               x = n_total_reads),
           fill = "grey80",
           color = "grey40") +
  geom_vline(xintercept = mean(dat_tally_counts$n_total_reads),
             linetype = 2,
             color = "grey20") +
  scale_x_continuous(name = "Total mapped reads",
                     breaks = c(0, 10000000, 20000000, 30000000),
                     labels = c("0", "10M", "20M", "30M"),
                     position = "top") +
  theme_minimal() +
  theme(axis.title.y = element_blank())

# Save the plot
ggsave(
  plot = p_n_reads,
  here::here("output/figs/qc/mapped_reads.pdf"),
  width = 5,
  height = 8,
  units = "in"
)
ggsave(
  plot = p_n_reads,
  here::here("output/figs/qc/mapped_reads.png"),
  width = 4,
  height = 6,
  units = "in"
)

# Total number of genes
p_n_genes <- dat_tally_counts |> 
  mutate(sample = factor(sample, levels = dat_tally_counts$sample)) |> 
  ggplot() +
  geom_col(aes(y = sample,
               x = n_genes),
           fill = "grey80",
           color = "grey40") +
  geom_vline(xintercept = mean(dat_tally_counts$n_genes),
             linetype = 2,
             color = "grey20") +
  scale_x_continuous(name = "Number of genes",
                     breaks = c(0, 2500, 5000, 7500, 10000),
                     labels = c("0", "2,500", "5,000", "7,500", "10,000"),
                     position = "top") +
  theme_minimal() +
  theme(axis.title.y = element_blank())

dat_tally_counts |> 
  summarise(avg_n_genes = mean(n_genes))

dat_tally_counts %>%
  { t.test(n_genes ~ stage, data = .) } |>   
  broom::tidy()

dat_tally_counts |> 
  group_by(stage) |> 
  summarise(avg_n_genes = mean(n_genes))

# Save the plot
ggsave(
  plot = p_n_genes,
  here::here("output/figs/qc/n_genes.pdf"),
  width = 5,
  height = 8,
  units = "in"
)
ggsave(
  plot = p_n_genes,
  here::here("output/figs/qc/n_genes.png"),
  width = 4,
  height = 6,
  units = "in"
)


# Plot total number of counts across samples -----------------------------------
p_m_gene_hist <- dat_raw |> 
  filter(stage == "maternal") |> 
  group_by(gene) |> 
  summarize(counts = sum(counts)) |> 
  ggplot() +
  geom_histogram(aes(x = counts),
                 color = "grey50", fill = "grey80") +
  theme_minimal() +
  scale_y_continuous(name = "Number of genes", 
                     limits = c(0, 1400),
                     breaks = c(0, 250, 500, 750, 1000, 1250)) +
  scale_x_continuous(transform = "log10",
                     breaks = c(1, 10, 100, 1000, 10000, 100000, 1000000),
                     labels = c("1", "10", "100", "1,000", "10k", "100k", "1M"),
                     name = "Sum of counts across all Stage 2 samples")

dat_raw |> 
  filter(stage == "maternal") |> 
  group_by(gene) |> 
  summarize(counts = sum(counts)) |> 
  group_by(counts > 100) |> 
  tally()

p_z_gene_hist <- dat_raw |> 
  filter(stage == "zygotic") |> 
  group_by(gene) |> 
  summarize(counts = sum(counts)) |> 
  ggplot() +
  geom_histogram(aes(x = counts),
                 color = "grey50", fill = "grey80") +
  theme_minimal() +
  scale_y_continuous(name = "Number of genes", 
                     limits = c(0, 1400),
                     breaks = c(0, 250, 500, 750, 1000, 1250)) +
  scale_x_continuous(transform = "log10",
                     breaks = c(1, 10, 100, 1000, 10000, 100000, 1000000),
                     labels = c("1", "10", "100", "1,000", "10k", "100k", "1M"),
                     name = "Sum of counts across all Stage 5 samples")
dat_raw |> 
  filter(stage == "zygotic") |> 
  group_by(gene) |> 
  summarize(counts = sum(counts)) |> 
  group_by(counts > 1000) |> 
  tally()


# Supplementary figure 1 -------------------------------------------------------

sf1_top <- cowplot::plot_grid(
  p_n_reads,
  p_n_genes,
  nrow = 1,
  labels = c("A", "B")
)

sf1_bottom <- cowplot::plot_grid(
  p_m_gene_hist,
  p_z_gene_hist,
  nrow = 1,
  labels = c("C", "D")
)

sf1 <- cowplot::plot_grid(
  sf1_top,
  sf1_bottom,
  nrow = 2,
  rel_heights = c(2.5, 1)
)

saveRDS(
  sf1,
  here::here("output/figs/qc/sf1.rds")
)

# Save
ggsave(
  plot = sf1,
  here::here("output/figs/qc/sf1.pdf"),
  width = 9,
  height = 10,
  units = "in"
)
ggsave(
  plot = sf1,
  here::here("output/figs/qc/sf1.png"),
  width = 9,
  height = 10,
  units = "in"
)

# PCA --------------------------------------------------------------------------

# Run PCA
pca_fit <- counts(dds, norm = TRUE) |> 
  t() |> 
  as_tibble(rownames = "sample") |> 
  select(sample, where(~ is.numeric(.) && var(.) > 0)) |>  
  column_to_rownames("sample") |> 
  prcomp(center = TRUE, scale. = TRUE)

# Scree plot
p_scree <- pca_fit |> 
  broom::tidy(matrix = "eigenvalues") |> 
  filter(PC <= 10) |> 
  ggplot(aes(y = as.factor(rev(PC)),
             x = percent)) +
  geom_col(color = "grey50",
           fill = "grey80") +
  scale_x_continuous(labels = scales::percent,
                     "Percent variation\nexplained",
                     position = "top") +
  scale_y_discrete(breaks = 1:10, labels = paste("PC", 10:1)) +
  theme_minimal() +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.title.y = element_blank()) +
  theme(plot.margin = unit(c(t = 40, r = 0, b = 40, l = 0), "pt"))

# Save PC var explained for plotting
pc_var_exp <- pca_fit |> 
  broom::tidy(matrix = "eigenvalues") |> 
  pull(percent) |>
  round(2) |> 
  scales::percent()

# Add meta data to PCA scores for plotting
dat_pca <- as_tibble(pca_fit$x, rownames = "sample") |> 
  left_join(sample_table, by = "sample")

# Plot the first two principle components
# Plot PCA!
p_pca <- dat_pca |> 
  mutate(genotype = factor(genotype, 
                           levels = c("St. Kitts", "Vermont", "F2")),
         stage = factor(stage,
                        levels = c("maternal", "zygotic"),
                        labels = c("Stage 2", "Stage 5"))) |> 
  ggplot() +
  geom_point(data = ~ dplyr::filter(.x, !(PC1 < 0 & stage == "Stage 5")),
             aes(x = PC1,
                 y = PC2,
                 shape = stage, 
                 fill = genotype),
             color = "grey50",
             size = 4,
             alpha = 0.8) +
  geom_point(data = ~ dplyr::filter(.x, PC1 < 0 & stage == "Stage 5"),
             aes(x = PC1,
                 y = PC2,
                 shape = stage,
                 fill = genotype),
             color = "firebrick",
             size = 4,
             stroke = 1.2,
             alpha = 0.8,
             show.legend = FALSE) +
  scale_shape_manual(values = c(21, 24)) +
  scale_fill_manual(values = colors_genotypes) +
  scale_x_continuous(name = paste0("PC 1 (", pc_var_exp[1], ")")) +
  scale_y_continuous(name = paste0("PC 2 (", pc_var_exp[2], ")")) +
  theme_minimal() +
  theme(legend.title = element_blank(),
        aspect.ratio = 1) + 
  guides(fill = 
           guide_legend(
             override.aes = list(shape  = c(21, 21, 21), color = NA)))

pca_all <- cowplot::plot_grid(
  p_pca, p_scree,
  nrow = 1,
  rel_widths = c(1.5, 1),
  labels = c("A", "B")
)




# There are five samples that seem to be outliers on PC1
outlier_zygotic_samples <- dat_pca |> 
  filter(PC1 < 0 & stage == "zygotic") |> 
  pull(sample)

# Save a list of those outliers for later
saveRDS(
  outlier_zygotic_samples, 
  here::here("output/qc/outlier_zygotic_samples.rds")
)

# PCA filtered ------------
# Run PCA
pca_fit <- counts(dds, norm = TRUE) |>
  as.data.frame() |> 
  select(-any_of(outlier_zygotic_samples)) |> 
  t() |> 
  as_tibble(rownames = "sample") |> 
  select(-any_of(outlier_zygotic_samples)) |> 
  select(sample, where(~ is.numeric(.) && var(.) > 0)) |>  
  column_to_rownames("sample") |> 
  prcomp(center = TRUE, scale. = TRUE)

# Scree plot
p_scree <- pca_fit |> 
  broom::tidy(matrix = "eigenvalues") |> 
  filter(PC <= 10) |> 
  ggplot(aes(y = as.factor(rev(PC)),
             x = percent)) +
  geom_col(color = "grey50",
           fill = "grey80") +
  scale_x_continuous(labels = scales::percent,
                     "Percent variation\nexplained",
                     position = "top") +
  scale_y_discrete(breaks = 1:10, labels = paste("PC", 10:1)) +
  theme_minimal() +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.title.y = element_blank()) +
  theme(plot.margin = unit(c(t = 40, r = 0, b = 40, l = 0), "pt"))

# Save PC var explained for plotting
pc_var_exp <- pca_fit |> 
  broom::tidy(matrix = "eigenvalues") |> 
  pull(percent) |>
  round(2) |> 
  scales::percent()

# Add meta data to PCA scores for plotting
dat_pca <- as_tibble(pca_fit$x, rownames = "sample") |> 
  left_join(sample_table, by = "sample")

# Plot the first two principle components
# Plot PCA!
p_pca <- dat_pca |> 
  mutate(genotype = factor(genotype, 
                           levels = c("St. Kitts", "Vermont", "F2")),
         stage = factor(stage,
                        levels = c("maternal", "zygotic"),
                        labels = c("Stage 2", "Stage 5"))) |> 
  ggplot() +
  geom_point(aes(x = PC1,
                 y = PC2,
                 shape = stage, 
                 fill = genotype),
             color = "grey50",
             size = 4,
             alpha = 0.8) +
  scale_shape_manual(values = c(21, 24)) +
  scale_fill_manual(values = colors_genotypes) +
  scale_x_continuous(name = paste0("PC 1 (", pc_var_exp[1], ")")) +
  scale_y_continuous(name = paste0("PC 2 (", pc_var_exp[2], ")")) +
  labs(title = "Principal component analysis") +
  theme_minimal(base_size = 14) +
  theme(legend.title = element_blank(),
        aspect.ratio = 1) + 
  guides(fill = 
           guide_legend(
             override.aes = list(shape  = c(21, 21, 21), color = NA)))

saveRDS(p_pca, here::here("output/figs/panels/p_pca_filt.rds"))

pca_filt <- cowplot::plot_grid(
  p_pca, p_scree,
  nrow = 1,
  rel_widths = c(1.5, 1),
  labels = c("C", "D")
)


saveRDS(pca_filt, here::here("output/figs/panels/pca_filt.rds"))

sf2 <- pca_all

saveRDS(sf2, here::here("output/figs/panels/sf2.rds"))

ggsave(
  plot = sf2,
  here::here("output/figs/qc/sf2.png"),
  width = 7,
  height = 7,
  units = "in"
)
ggsave(
  plot = sf2,
  here::here("output/figs/qc/sf2.pdf"),
  width = 7,
  height = 7,
  units = "in"
)




## Maternal-only PCA ----
pca_fit <- counts(dds, norm = TRUE) |>
  as.data.frame() |> 
  select(contains("M")) |> 
  as.matrix() |> 
  t() |> 
  as_tibble(rownames = "sample") |> 
  select(sample, where(~ is.numeric(.) && var(.) > 0)) |>  
  column_to_rownames("sample") |> 
  prcomp(center = TRUE, scale. = TRUE)

p_scree <- pca_fit |> 
  broom::tidy(matrix = "eigenvalues") |> 
  filter(PC <= 10) |> 
  ggplot(aes(y = as.factor(rev(PC)),
             x = percent)) +
  geom_col(color = "grey50",
           fill = "grey80") +
  scale_x_continuous(labels = scales::percent,
                     "Percent variation\nexplained",
                     position = "top") +
  scale_y_discrete(breaks = 1:10, labels = paste("PC", 10:1)) +
  theme_minimal() +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.title.y = element_blank()) +
  theme(plot.margin = unit(c(t = 40, r = 0, b = 40, l = 0), "pt"))

dat_pca <- as_tibble(pca_fit$x, 
                     rownames = "sample") |> 
  left_join(sample_table, by = "sample")

# Save PC var explained for plotting
pc_var_exp <- pca_fit |> 
  broom::tidy(matrix = "eigenvalues") |> 
  pull(percent) |>
  round(2) |> 
  scales::percent()

p_pca <- dat_pca |> 
  mutate(genotype = factor(genotype, 
                           levels = c("St. Kitts", "Vermont", "F2")),
         stage = factor(stage,
                        levels = c("maternal", "zygotic"),
                        labels = c("Stage 2", "Stage 5"))) |> 
  ggplot() +
  geom_point(aes(x = PC1,
                 y = PC2,
                 shape = stage, 
                 fill = genotype),
             color = "grey50",
             size = 4,
             alpha = 0.8) +
  scale_shape_manual(values = c(21, 24)) +
  scale_fill_manual(values = colors_genotypes) +
  scale_x_continuous(name = paste0("PC 1 (", pc_var_exp[1], ")")) +
  scale_y_continuous(name = paste0("PC 2 (", pc_var_exp[2], ")")) +
  theme_minimal() +
  theme(legend.title = element_blank(),
        aspect.ratio = 1) + 
  guides(fill = 
           guide_legend(
             override.aes = list(shape  = c(21, 21, 21), color = NA)))

pca_mat <- cowplot::plot_grid(
  p_pca + theme(legend.position = "none"), p_scree,
  nrow = 1,
  rel_widths = c(1.5, 1),
  labels = c("A", "B")
)

## Zygotic-only PCA ----
pca_fit <- counts(dds, norm = TRUE) |>
  as.data.frame() |> 
  select(contains("Z")) |> 
  as.matrix() |> 
  t() |> 
  as_tibble(rownames = "sample") |> 
  select(sample, where(~ is.numeric(.) && var(.) > 0)) |>  
  column_to_rownames("sample") |> 
  prcomp(center = TRUE, scale. = TRUE)

p_scree <- pca_fit |> 
  broom::tidy(matrix = "eigenvalues") |> 
  filter(PC <= 10) |> 
  ggplot(aes(y = as.factor(rev(PC)),
             x = percent)) +
  geom_col(color = "grey50",
           fill = "grey80") +
  scale_x_continuous(labels = scales::percent,
                     "Percent variation\nexplained",
                     position = "top") +
  scale_y_discrete(breaks = 1:10, labels = paste("PC", 10:1)) +
  theme_minimal() +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.title.y = element_blank()) +
  theme(plot.margin = unit(c(t = 40, r = 0, b = 40, l = 0), "pt"))

# Save PC var explained for plotting
pc_var_exp <- pca_fit |> 
  broom::tidy(matrix = "eigenvalues") |> 
  pull(percent) |>
  round(2) |> 
  scales::percent()

dat_pca <- as_tibble(pca_fit$x, rownames = "sample") |> 
  left_join(sample_table, by = "sample")



p_pca <- dat_pca |> 
  mutate(genotype = factor(genotype, 
                           levels = c("St. Kitts", "Vermont", "F2")),
         stage = factor(stage,
                        levels = c("maternal", "zygotic"),
                        labels = c("Stage 2", "Stage 5"))) |> 
  ggplot() +
  geom_point(data = ~ dplyr::filter(.x, !(sample %in% outlier_zygotic_samples)),
             aes(x = PC1,
                 y = PC2,
                 shape = stage, 
                 fill = genotype),
             color = "grey50",
             size = 4,
             alpha = 0.8) +
  geom_point(data = ~ dplyr::filter(.x, sample %in% outlier_zygotic_samples),
             aes(x = PC1,
                 y = PC2,
                 shape = stage,
                 fill = genotype),
             color = "firebrick",
             size = 4,
             stroke = 1.2,
             alpha = 0.8) +
  scale_shape_manual(values = c(24)) +
  scale_fill_manual(values = colors_genotypes) +
  scale_x_continuous(name = paste0("PC 1 (", pc_var_exp[1], ")")) +
  scale_y_continuous(name = paste0("PC 2 (", pc_var_exp[2], ")")) +
  theme_minimal() +
  theme(legend.title = element_blank(),
        aspect.ratio = 1) + 
  guides(fill = 
           guide_legend(
             override.aes = list(shape  = c(21, 21, 21), color = NA)))

pca_zyg_all <- cowplot::plot_grid(
  p_pca + theme(legend.position = "none"), p_scree,
  nrow = 1,
  rel_widths = c(1.5, 1),
  labels = c("C", "D")
)

## Filtered outleirs zygotic-only PCA ----
pca_fit <- counts(dds, norm = TRUE) |>
  as.data.frame() |> 
  select(contains("Z")) |> 
  select(-any_of(outlier_zygotic_samples)) |> 
  as.matrix() |> 
  t() |> 
  as_tibble(rownames = "sample") |> 
  select(sample, where(~ is.numeric(.) && var(.) > 0)) |>  
  column_to_rownames("sample") |> 
  prcomp(center = TRUE, scale. = TRUE)

p_scree <- pca_fit |> 
  broom::tidy(matrix = "eigenvalues") |> 
  filter(PC <= 10) |> 
  ggplot(aes(y = as.factor(rev(PC)),
             x = percent)) +
  geom_col(color = "grey50",
           fill = "grey80") +
  scale_x_continuous(labels = scales::percent,
                     "Percent variation\nexplained",
                     position = "top") +
  scale_y_discrete(breaks = 1:10, labels = paste("PC", 10:1)) +
  theme_minimal() +
  theme(panel.grid.major.y = element_blank(),
        panel.grid.minor.y = element_blank(),
        axis.title.y = element_blank()) +
  theme(plot.margin = unit(c(t = 40, r = 0, b = 40, l = 0), "pt"))

# Save PC var explained for plotting
pc_var_exp <- pca_fit |> 
  broom::tidy(matrix = "eigenvalues") |> 
  pull(percent) |>
  round(2) |> 
  scales::percent()

dat_pca <- as_tibble(pca_fit$x, rownames = "sample") |> 
  left_join(sample_table, by = "sample")

p_pca <- dat_pca |> 
  mutate(genotype = factor(genotype, 
                           levels = c("St. Kitts", "Vermont", "F2")),
         stage = factor(stage,
                        levels = c("maternal", "zygotic"),
                        labels = c("Stage 2", "Stage 5"))) |> 
  ggplot() +
  geom_point(aes(x = PC1,
                 y = PC2,
                 shape = stage, 
                 fill = genotype),
             color = "grey50",
             size = 4,
             alpha = 0.8) +
  scale_shape_manual(values = c(24)) +
  scale_fill_manual(values = colors_genotypes) +
  scale_x_continuous(name = paste0("PC 1 (", pc_var_exp[1], ")")) +
  scale_y_continuous(name = paste0("PC 2 (", pc_var_exp[2], ")")) +
  theme_minimal() +
  theme(legend.title = element_blank(),
        aspect.ratio = 1) + 
  guides(fill = 
           guide_legend(
             override.aes = list(shape  = c(21, 21, 21), color = NA)))

pca_zyg_filt <- cowplot::plot_grid(
  p_pca + theme(legend.position = "none"), p_scree,
  nrow = 1,
  rel_widths = c(1.5, 1),
  labels = c("E", "F")
)


legend_pca <- cowplot::get_legend(
  p_pca +
    guides(shape = "none") +
    theme(legend.position = "bottom")
)

sf3 <- cowplot::plot_grid(
  legend_pca,
  cowplot::plot_grid(
    pca_mat,
    pca_zyg_all,
    pca_zyg_filt,
    nrow = 3
  ),
  nrow = 2,
  rel_heights = c(0.06, 1)
)

saveRDS(sf3, here::here("output/figs/panels/sf3.rds"))

ggsave(
  plot = sf3,
  here::here("output/figs/qc/sf3.png"),
  width = 7,
  height = 10.5,
  units = "in"
)
ggsave(
  plot = sf3,
  here::here("output/figs/qc/sf3.pdf"),
  width = 7,
  height = 10.5,
  units = "in"
)

