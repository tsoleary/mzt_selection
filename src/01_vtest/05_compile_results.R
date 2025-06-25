# ------------------------------------------------------------------------------
# Compile results from the v-test and the 
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Load data
dat_raw <- readRDS(
  here::here("data/processed/counts/dat_raw.rds")
) 
maternal_h2_1 <- readRDS(
  here::here("output/v_test/parametric/h2_1/maternal.rds")
)
zygotic_h2_1 <- readRDS(
  here::here("output/v_test/parametric/h2_1/zygotic.rds")
) 
zygotic_filt_h2_1 <- readRDS(
  here::here("output/v_test/parametric/h2_1/zygotic_filt.rds")
) 
maternal_h2_est <- readRDS(
  here::here("output/v_test/parametric/h2_est/maternal.rds")
)
zygotic_h2_est <- readRDS(
  here::here("output/v_test/parametric/h2_est/zygotic.rds")
) 
zygotic_filt_h2_est <- readRDS(
  here::here("output/v_test/parametric/h2_est/zygotic_filt.rds")
) 
maternal_np <- readRDS(
  here::here("output/v_test/nonparametric/maternal.rds")
)
zygotic_np <- readRDS(
  here::here("output/v_test/nonparametric/zygotic.rds")
) 
zygotic_filt_np <- readRDS(
  here::here("output/v_test/nonparametric/zygotic_filt.rds")
) 
maternal_epi <- readRDS(
  here::here("output/epistasis/maternal.rds")) |> 
  select(-contains("res"))
zygotic_epi <- readRDS(
  here::here("output/epistasis/zygotic.rds")) |> 
  select(-contains("res"))
zygotic_filt_epi <- readRDS(
  here::here("output/epistasis/zygotic_filt.rds")) |> 
  select(-contains("res"))

# Zygotic exclusions ----
# Samples to potentially exclude from zygotic samples for v-test
outlier_zygotic_samples <- readRDS(
  here::here("output/qc/outlier_zygotic_samples.rds")
)
# Genes to exclude from zygotic results
genes_sex_specific <- readRDS(
  here::here("output/sex/genes_sex_specific.rds")
)


# Combine maternal ----
maternal <- full_join(
  maternal_h2_1,
  maternal_h2_est, 
  by = c("gene", "gene_symbol"),
  suffix = c("", ".h2_est")) |> 
  full_join(
    maternal_np, 
    by = c("gene", "gene_symbol"),
    suffix = c(".h2_1", ".np")) |> 
  full_join(
    maternal_epi, 
    by = c("gene", "gene_symbol"),
    suffix = c("", ".epi")) |> 
  select(-contains("v_res"),
         -contains("f2"),
         -contains("par")) |> 
  dplyr::rename("t.epi" = "t",
                "p_value.epi" = "p_value",
                "v.h2_1" = "v") |> 
  select(-heritability) |> 
  mutate(adj_p_value.epi = p.adjust(p_value.epi, method = "BH"),
         adj_p_value_shapiro = p.adjust(p_value_shapiro, method = "BH")) |> 
  mutate(normal = adj_p_value_shapiro > 0.05) |> 
  mutate(pval_stab_h2_1_combined = ifelse(normal, p_value_stab.h2_1, p_value_stab.np),
         pval_dir_h2_1_combined = ifelse(normal, p_value_dir.h2_1, p_value_dir.np),
         pval_stab_h2_est_combined = ifelse(normal, p_value_stab.h2_est, p_value_stab.np),
         pval_dir_h2_est_combined = ifelse(normal, p_value_dir.h2_est, p_value_dir.np)) |> 
  mutate(adj_p_stab_h2_1 = p.adjust(pval_stab_h2_1_combined, method = "BH"),
         adj_p_dir_h2_1 = p.adjust(pval_dir_h2_1_combined, method = "BH"),
         adj_p_stab_h2_est = p.adjust(pval_stab_h2_est_combined, method = "BH"),
         adj_p_dir_h2_est = p.adjust(pval_dir_h2_est_combined, method = "BH"))

# Count the number of non-zero samples per gene
maternal_tally <- dat_raw |> 
  filter(stage == "maternal",
         counts > 0) |> 
  group_by(gene, genotype) |> 
  tally() |> 
  mutate(genotype = case_when(genotype == "St. Kitts" ~ "SK",
                              genotype == "Vermont" ~ "VT",
                              genotype == "F2" ~ "F2")) |> 
  pivot_wider(values_from = n,
              names_from = genotype,
              names_prefix = "n_") |> 
  mutate(n_total = sum(n_F2, n_SK, n_VT))

# Combine with tally
maternal_all <- left_join(
  maternal,
  maternal_tally,
  by = "gene"
)

# Save results
saveRDS(
  maternal_all,
  here::here("output/v_test/summary/maternal.rds")
)
write_csv(
  maternal,
  here::here("output/v_test/summary/maternal.csv")
)

maternal |> 
  filter(adj_p_dir_h2_est < 0.05) |> 
  select(gene_symbol)

# Save files for go analysis
write_tsv(
  maternal |> 
    select(gene_symbol),
  here::here("output/go/maternal_gene_set_go.txt"),
  col_names = FALSE
)
write_tsv(
  maternal |> 
    filter(adj_p_dir_h2_est < 0.05) |> 
    select(gene_symbol),
  here::here("output/go/maternal_gene_sig_h2_est_go.txt"),
  col_names = FALSE
)
write_tsv(
  maternal |> 
    filter(adj_p_dir_h2_1 < 0.05) |> 
    select(gene_symbol),
  here::here("output/go/maternal_gene_sig_h2_1_go.txt"),
  col_names = FALSE
)

# Combine zygotic --------------------------------------------------------------
## All samples ----
zygotic <- full_join(
  zygotic_h2_1,
  zygotic_h2_est, 
  by = c("gene", "gene_symbol"),
  suffix = c("", ".h2_est")) |> 
  full_join(
    zygotic_np, 
    by = c("gene", "gene_symbol"),
    suffix = c(".h2_1", ".np")) |> 
  full_join(
    zygotic_epi, 
    by = c("gene", "gene_symbol"),
    suffix = c("", ".epi")) |> 
  select(-contains("v_res"),
         -contains("f2"),
         -contains("par")) |> 
  dplyr::rename("t.epi" = "t",
                "p_value.epi" = "p_value",
                "v.h2_1" = "v") |> 
  select(-heritability) |> 
  filter(!(gene %in% genes_sex_specific)) |>
  mutate(adj_p_value.epi = p.adjust(p_value.epi, method = "BH"),
         adj_p_value_shapiro = p.adjust(p_value_shapiro, method = "BH")) |> 
  mutate(normal = adj_p_value_shapiro > 0.05) |> 
  mutate(pval_stab_h2_1_combined = ifelse(normal, p_value_stab.h2_1, p_value_stab.np),
         pval_dir_h2_1_combined = ifelse(normal, p_value_dir.h2_1, p_value_dir.np),
         pval_stab_h2_est_combined = ifelse(normal, p_value_stab.h2_est, p_value_stab.np),
         pval_dir_h2_est_combined = ifelse(normal, p_value_dir.h2_est, p_value_dir.np)) |> 
  mutate(adj_p_stab_h2_1 = p.adjust(pval_stab_h2_1_combined, method = "BH"),
         adj_p_dir_h2_1 = p.adjust(pval_dir_h2_1_combined, method = "BH"),
         adj_p_stab_h2_est = p.adjust(pval_stab_h2_est_combined, method = "BH"),
         adj_p_dir_h2_est = p.adjust(pval_dir_h2_est_combined, method = "BH"))

# Count the number of non-zero samples per gene
zygotic_tally_all <- dat_raw |> 
  filter(stage == "zygotic",
         counts > 0) |> 
  group_by(gene, genotype) |> 
  tally() |> 
  mutate(genotype = case_when(genotype == "St. Kitts" ~ "SK",
                              genotype == "Vermont" ~ "VT",
                              genotype == "F2" ~ "F2")) |> 
  pivot_wider(values_from = n,
              names_from = genotype,
              names_prefix = "n_") |> 
  mutate(n_total = sum(n_F2, n_SK, n_VT))

# Combine with tally
zygotic_all <- left_join(
  zygotic,
  zygotic_tally_all,
  by = "gene"
)


## Filtered samples ----
zygotic_filt <- full_join(
  zygotic_filt_h2_1,
  zygotic_filt_h2_est, 
  by = c("gene", "gene_symbol"),
  suffix = c("", ".h2_est")) |> 
  full_join(
    zygotic_filt_np, 
    by = c("gene", "gene_symbol"),
    suffix = c(".h2_1", ".np")) |> 
  left_join(
    zygotic_filt_epi, 
    by = c("gene", "gene_symbol"),
    suffix = c("", ".epi")) |> 
  select(-contains("v_res"),
         -contains("f2"),
         -contains("par"))|> 
  dplyr::rename("t.epi" = "t",
                "p_value.epi" = "p_value",
                "v.h2_1" = "v") |> 
  select(-heritability) |> 
  filter(!(gene %in% genes_sex_specific)) |> 
  mutate(adj_p_value.epi = p.adjust(p_value.epi, method = "BH"),
         adj_p_value_shapiro = p.adjust(p_value_shapiro, method = "BH")) |> 
  mutate(normal = adj_p_value_shapiro > 0.05) |> 
  mutate(pval_stab_h2_1_combined = ifelse(normal, p_value_stab.h2_1, p_value_stab.np),
         pval_dir_h2_1_combined = ifelse(normal, p_value_dir.h2_1, p_value_dir.np),
         pval_stab_h2_est_combined = ifelse(normal, p_value_stab.h2_est, p_value_stab.np),
         pval_dir_h2_est_combined = ifelse(normal, p_value_dir.h2_est, p_value_dir.np)) |> 
  mutate(adj_p_stab_h2_1 = p.adjust(pval_stab_h2_1_combined, method = "BH"),
         adj_p_dir_h2_1 = p.adjust(pval_dir_h2_1_combined, method = "BH"),
         adj_p_stab_h2_est = p.adjust(pval_stab_h2_est_combined, method = "BH"),
         adj_p_dir_h2_est = p.adjust(pval_dir_h2_est_combined, method = "BH"))
  
# Count the number of non-zero samples per gene
zygotic_tally_filt <- dat_raw |> 
  filter(stage == "zygotic",
         !(sample %in% outlier_zygotic_samples),
         counts > 0) |> 
  group_by(gene, genotype) |> 
  tally() |> 
  mutate(genotype = case_when(genotype == "St. Kitts" ~ "SK",
                              genotype == "Vermont" ~ "VT",
                              genotype == "F2" ~ "F2")) |> 
  pivot_wider(values_from = n,
              names_from = genotype,
              names_prefix = "n_") |> 
  mutate(n_total = sum(n_F2, n_SK, n_VT))


# Combine with tally
zygotic_filt <- left_join(
  zygotic_filt,
  zygotic_tally_filt,
  by = "gene"
)

# Put both together
zygotic_all <- bind_rows(
  list(
    "TRUE" = zygotic_all,
    "FALSE" = zygotic_filt),
  .id = "include_outliers") |> 
  mutate(include_outliers = as.logical(include_outliers))

# Save results
saveRDS(
  zygotic_all,
  here::here("output/v_test/summary/zygotic.rds")
)
write_csv(
  zygotic_all,
  here::here("output/v_test/summary/zygotic.csv")
)

# Save files for go analysis
write_tsv(
  zygotic_all |> 
    select(gene_symbol) |> 
    distinct(),
  here::here("output/go/zygotic_gene_set_go.txt"),
  col_names = FALSE
)
write_tsv(
  zygotic_all |> 
    filter(include_outliers) |> 
    filter(adj_p_dir_h2_est < 0.05) |> 
    select(gene_symbol),
  here::here("output/go/zygotic_all_gene_sig_h2_est_go.txt"),
  col_names = FALSE
)
write_tsv(
  zygotic_all |> 
    filter(!include_outliers) |> 
    filter(adj_p_dir_h2_est < 0.05) |> 
    select(gene_symbol),
  here::here("output/go/zygotic_filt_gene_sig_h2_est_go.txt"),
  col_names = FALSE
)
write_tsv(
  zygotic_all |> 
    filter(include_outliers) |> 
    filter(adj_p_dir_h2_1 < 0.05) |> 
    select(gene_symbol),
  here::here("output/go/zygotic_all_gene_sig_h2_1_go.txt"),
  col_names = FALSE
)
write_tsv(
  zygotic_all |> 
    filter(!include_outliers) |> 
    filter(adj_p_dir_h2_1 < 0.05) |> 
    select(gene_symbol),
  here::here("output/go/zygotic_filt_gene_sig_h2_1_go.txt"),
  col_names = FALSE
)

