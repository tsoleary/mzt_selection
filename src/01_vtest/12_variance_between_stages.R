# ------------------------------------------------------------------------------
# Expression variance between stage 2 and stage 5
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(MDSeq)
library(cowplot)
library(tidyverse)

# Plot colors
source(here::here("src/color_theme.R"))

# Load data
dat <- readRDS(here::here("data/processed/counts/dat_norm.rds"))
dat_raw <- readRDS(here::here("data/processed/counts/dat_raw.rds"))

# Genes to test
genes_maternal <- readRDS(here::here("output/genes_to_test/maternal.rds"))
genes_zygotic <- readRDS(here::here("output/genes_to_test/zygotic.rds"))

# Stage 5 anomolous samples
outlier_zygotic_samples <- readRDS(
  here::here("output/qc/outlier_zygotic_samples.rds")
)
genes_sex_specific <- readRDS(
  here::here("output/sex/genes_sex_specific.rds")
)

# Selection calls, to mark on the variance scatter
sel_maternal <- readRDS(here::here("output/v_test/summary/maternal.rds"))
sel_zygotic <- readRDS(here::here("output/v_test/summary/zygotic.rds"))

# Filter gene sets as in 05_compile_results.R ----------------------------------
# Count the number of non-zero samples per gene
tally_stage <- function(stage_name, drop_outliers = FALSE) {
  d <- dat_raw |> 
    filter(stage == stage_name, counts > 0)
  if (drop_outliers) d <- d |> filter(!(sample %in% outlier_zygotic_samples))
  
  d |> 
    group_by(gene) |> 
    tally(name = "n_total")
}

genes_maternal_filt <- tally_stage("maternal") |> 
  filter(n_total == 15, gene %in% genes_maternal) |> 
  pull(gene)

genes_zygotic_filt <- tally_stage("zygotic", drop_outliers = TRUE) |> 
  filter(n_total == 16, gene %in% genes_zygotic) |> 
  pull(gene) |> 
  base::setdiff(genes_sex_specific)

genes_shared <- base::intersect(genes_maternal_filt, genes_zygotic_filt)

# Within-genotype variance per gene --------------------------------------------
within_var <- function(stage_name, drop_outliers = FALSE) {
  d <- dat |> 
    filter(stage == stage_name) |> 
    filter(gene %in% genes_shared)
  if (drop_outliers) d <- d |> filter(!(sample %in% outlier_zygotic_samples))
  
  d |> 
    mutate(group = case_when(str_detect(sample, "F2") ~ "F2",
                             str_detect(sample, "S") ~ "SK",
                             str_detect(sample, "V") ~ "VT")) |> 
    group_by(gene, gene_symbol, group) |> 
    summarise(n = n(),
              var_group = var(counts),
              .groups = "drop")
}

maternal_groups <- within_var("maternal")
zygotic_groups <- within_var("zygotic", drop_outliers = TRUE)

# Pool the three within-genotype variances
pool <- function(x) {
  x |> 
    group_by(gene, gene_symbol) |> 
    summarise(var_within = sum((n - 1) * var_group) / sum(n - 1),
              .groups = "drop")
}

# Paired comparison, Wilcoxon signed-rank on the log2 ratios -------------------
cmp <- inner_join(
  pool(maternal_groups) |> rename(var_stage2 = var_within),
  pool(zygotic_groups) |> rename(var_stage5 = var_within),
  by = c("gene", "gene_symbol")) |> 
  filter(var_stage2 > 0, var_stage5 > 0) |> 
  mutate(log2_ratio = log2(var_stage5 / var_stage2))

signed_rank <- function(x) {
  w <- wilcox.test(x, mu = 0)
  tibble(V = unname(w$statistic),
         p_value = w$p.value)
}

variance_summary <- bind_cols(
  tibble(n_genes = nrow(cmp),
         med_var_stage2 = median(cmp$var_stage2),
         med_var_stage5 = median(cmp$var_stage5),
         med_log2_ratio = median(cmp$log2_ratio),
         med_fold_change = 2^median(cmp$log2_ratio),
         prop_higher_stage5 = mean(cmp$log2_ratio > 0)),
  signed_rank(cmp$log2_ratio)
)

variance_summary

# Within each genotype ---------------------------------------------------------
ratios_by_group <- inner_join(
  maternal_groups |> select(gene, group, var_stage2 = var_group),
  zygotic_groups |> select(gene, group, var_stage5 = var_group),
  by = c("gene", "group")) |> 
  filter(var_stage2 > 0, var_stage5 > 0) |> 
  mutate(log2_ratio = log2(var_stage5 / var_stage2),
         group = factor(group, levels = c("SK", "F2", "VT")))

variance_by_genotype <- ratios_by_group |> 
  group_by(group) |> 
  reframe(n_genes = n(),
          med_var_stage2 = median(var_stage2),
          med_var_stage5 = median(var_stage5),
          abs_increase = median(var_stage5) - median(var_stage2),
          med_log2_ratio = median(log2_ratio),
          med_fold_change = 2^median(log2_ratio),
          prop_higher_stage5 = mean(log2_ratio > 0),
          signed_rank(log2_ratio))

variance_by_genotype

# Per-gene differential dispersion with MDSeq ----------------------------------
dat_sub <- dat_raw |> 
  filter(gene %in% genes_shared) |> 
  filter(!(sample %in% outlier_zygotic_samples))

count_mat <- dat_sub |> 
  select(gene, sample, counts) |> 
  pivot_wider(names_from = sample, values_from = counts) |> 
  column_to_rownames("gene") |> 
  as.matrix()

sample_info <- dat_sub |> 
  distinct(sample, stage) |> 
  mutate(group = case_when(str_detect(sample, "F2") ~ "F2",
                           str_detect(sample, "S") ~ "SK",
                           str_detect(sample, "V") ~ "VT")) |> 
  arrange(match(sample, colnames(count_mat)))

stage_fct <- factor(sample_info$stage, levels = c("maternal", "zygotic"))

counts_norm <- normalize.counts(count_mat, group = stage_fct, method = "TMM")

fit <- MDSeq(counts_norm,
             contrast = get.model.matrix(stage_fct),
             mc.cores = 4)

res <- extract.ZIMD(fit, compare = list(A = "maternal", B = "zygotic"))

# MDSeq names the fold-change columns after the contrast
res_tbl <- res |> 
  as_tibble(rownames = "gene")

col_disp <- grep("dispersion.log2FC", names(res_tbl), value = TRUE)[1]
col_mean <- grep("mean.log2FC", names(res_tbl), value = TRUE)[1]

# The contrast is maternal vs zygotic, so a negative log2FC is higher at stage 5
res_tbl <- res_tbl |> 
  rename(log2FC_dispersion = all_of(col_disp),
         log2FC_mean = all_of(col_mean)) |> 
  arrange(FDR.dispersion)

mdseq_summary <- tibble(
  n_genes = nrow(res_tbl),
  n_sig = sum(res_tbl$FDR.dispersion < 0.05, na.rm = TRUE),
  n_sig_higher_stage5 = sum(res_tbl$FDR.dispersion < 0.05 &
                              res_tbl$log2FC_dispersion < 0, na.rm = TRUE),
  med_log2FC_dispersion = median(res_tbl$log2FC_dispersion, na.rm = TRUE),
  cor_disp_mean = cor(res_tbl$log2FC_dispersion, res_tbl$log2FC_mean,
                      use = "complete.obs")
)

mdseq_summary

# Is the dispersion result tracking the mean shift?
mdseq_by_mean_bin <- res_tbl |> 
  mutate(mean_bin = cut(abs(log2FC_mean),
                        breaks = c(-Inf, 1, 2, 4, Inf),
                        labels = c("<2x", "2-4x", "4-16x", ">16x"))) |> 
  group_by(mean_bin) |> 
  summarise(n_genes = n(),
            n_sig_disp = sum(FDR.dispersion < 0.05, na.rm = TRUE),
            prop_sig = n_sig_disp / n_genes,
            med_log2FC_disp = median(log2FC_dispersion, na.rm = TRUE),
            .groups = "drop")

mdseq_by_mean_bin

# Figure -----------------------------------------------------------------------
# Panel A -- paired variance, one point per gene
p_scatter <- cmp |> 
  ggplot(aes(x = var_stage2, y = var_stage5)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "grey30") +
  geom_point(alpha = 0.25, size = 1, color = "grey60") +
  scale_x_log10(name = "Within-genotype variance, stage 2") +
  scale_y_log10(name = "Within-genotype variance, stage 5") +
  coord_fixed() +
  theme_minimal(base_size = 14)

# Panel A, second version -- the same scatter with the selection hits marked
hits_stage2 <- sel_maternal |> 
  filter(sig_dir | sig_stab) |> 
  pull(gene)

hits_stage5 <- sel_zygotic |> 
  filter(!include_outliers, sig_dir | sig_stab) |> 
  pull(gene)

cmp_sel <- cmp |> 
  mutate(selection = case_when(
    gene %in% hits_stage2 & gene %in% hits_stage5 ~ "Both stages",
    gene %in% hits_stage2                         ~ "Stage 2 only",
    gene %in% hits_stage5                         ~ "Stage 5 only",
    .default = "Neither") |> 
      factor(levels = c("Neither", "Stage 2 only",
                        "Stage 5 only", "Both stages")))

cmp_sel |> 
  summarise(n = n(),
            med_var_stage2 = median(var_stage2),
            med_var_stage5 = median(var_stage5),
            .by = selection) |> 
  arrange(selection)

p_scatter_sel <- ggplot(mapping = aes(x = var_stage2, y = var_stage5)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "grey30") +
  geom_point(data = filter(cmp_sel, selection == "Neither"),
             color = "grey80", alpha = 0.25, size = 1) +
  geom_point(data = filter(cmp_sel, selection != "Neither"),
             aes(color = selection), alpha = 0.7, size = 1.2) +
  scale_color_manual(values = c("Stage 2 only" = colors_stage[1],
                                "Stage 5 only" = colors_stage[2],
                                "Both stages" = colors_selection[1])) +
  scale_x_log10(name = "Within-genotype variance, stage 2") +
  scale_y_log10(name = "Within-genotype variance, stage 5") +
  coord_fixed() +
  theme_minimal(base_size = 14) +
  theme(legend.title = element_blank(),
        legend.position = "top")

# Panel A, third version -- marked by directional vs stabilizing
cmp_type <- cmp |> 
  mutate(
    is_dir = gene %in% filter(sel_maternal, sig_dir)$gene |
      gene %in% filter(sel_zygotic, !include_outliers, sig_dir)$gene,
    is_stab = gene %in% filter(sel_maternal, sig_stab)$gene |
      gene %in% filter(sel_zygotic, !include_outliers, sig_stab)$gene,
    selection_type = case_when(
      is_dir & is_stab ~ "Both types",
      is_dir           ~ "Directional",
      is_stab          ~ "Stabilizing",
      .default = "Neither") |> 
      factor(levels = c("Neither", "Directional",
                        "Stabilizing", "Both types")))

cmp_type |> 
  summarise(n = n(),
            med_var_stage2 = median(var_stage2),
            med_var_stage5 = median(var_stage5),
            .by = selection_type) |> 
  arrange(selection_type)

p_scatter_type <- ggplot(mapping = aes(x = var_stage2, y = var_stage5)) +
  geom_abline(slope = 1, intercept = 0,
              linetype = "dashed", color = "grey30") +
  geom_point(data = filter(cmp_type, selection_type == "Neither"),
             color = "grey80", alpha = 0.25, size = 1) +
  geom_point(data = filter(cmp_type, selection_type != "Neither"),
             aes(color = selection_type), alpha = 0.7, size = 1.2) +
  scale_color_manual(values = c("Directional" = colors_selection[1],
                                "Stabilizing" = colors_selection[2],
                                "Both types" = "grey20")) +
  scale_x_log10(name = "Within-genotype variance, stage 2") +
  scale_y_log10(name = "Within-genotype variance, stage 5") +
  coord_fixed() +
  theme_minimal(base_size = 14) +
  theme(legend.title = element_blank(),
        legend.position = "top")

# Panel B -- distribution of the paired log2 ratios, by genotype
medians_by_group <- ratios_by_group |> 
  summarise(med = median(log2_ratio), .by = group)

p_density <- ratios_by_group |> 
  ggplot(aes(x = log2_ratio, fill = group, color = group)) +
  geom_vline(xintercept = 0, linetype = "dashed", color = "grey30") +
  geom_density(alpha = 0.4, linewidth = 0.6) +
  geom_vline(data = medians_by_group,
             aes(xintercept = med, color = group),
             linetype = "dotted", linewidth = 0.8) +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)],
                    labels = c("St. Kitts", expression(F[2]), "Vermont")) +
  scale_color_manual(values = colors_genotypes[c(1, 3, 2)],
                     labels = c("St. Kitts", expression(F[2]), "Vermont")) +
  scale_x_continuous(
    name = expression(log[2]*"(variance stage 5 / variance stage 2)"),
    limits = c(-20, 20)) +
  scale_y_continuous(name = "Density") +
  theme_minimal(base_size = 14) +
  theme(legend.title = element_blank(),
        legend.position = "top")

p_combined <- plot_grid(p_scatter, p_density,
                        ncol = 1,
                        labels = c("A", "B"),
                        rel_heights = c(1.5, 1))

p_combined_sel <- plot_grid(p_scatter_sel, p_density,
                            ncol = 1,
                            labels = c("A", "B"),
                            rel_heights = c(1.5, 1))

p_combined_type <- plot_grid(p_scatter_type, p_density,
                             ncol = 1,
                             labels = c("A", "B"),
                             rel_heights = c(1.5, 1))

# Save -------------------------------------------------------------------------
write_csv(cmp,
          here::here("output/variance/variance_between_stages.csv"))
write_csv(variance_summary,
          here::here("output/variance/variance_summary.csv"))
write_csv(variance_by_genotype,
          here::here("output/variance/variance_by_genotype.csv"))
write_csv(res_tbl,
          here::here("output/variance/mdseq_dispersion.csv"))
write_csv(mdseq_summary,
          here::here("output/variance/mdseq_summary.csv"))
write_csv(mdseq_by_mean_bin,
          here::here("output/variance/mdseq_by_mean_bin.csv"))

ggsave(
  here::here("output/figs/variance/variance_between_stages.pdf"),
  p_combined,
  height = 10,
  width = 6,
  units = "in"
)
ggsave(
  here::here("output/figs/variance/variance_between_stages.png"),
  p_combined,
  height = 10,
  width = 6,
  units = "in",
  dpi = 300
)
ggsave(
  here::here("output/figs/variance/variance_between_stages_selection.pdf"),
  p_combined_sel,
  height = 10,
  width = 6,
  units = "in"
)
ggsave(
  here::here("output/figs/variance/variance_between_stages_selection.png"),
  p_combined_sel,
  height = 10,
  width = 6,
  units = "in",
  dpi = 300
)
ggsave(
  here::here("output/figs/variance/variance_between_stages_type.pdf"),
  p_combined_type,
  height = 10,
  width = 6,
  units = "in"
)
ggsave(
  here::here("output/figs/variance/variance_between_stages_type.png"),
  p_combined_type,
  height = 10,
  width = 6,
  units = "in",
  dpi = 300
)

# Save panels for the final figures ----
saveRDS(p_combined_type, here::here("output/figs/panels/sf_variance.rds"))
