# ------------------------------------------------------------------------------
# Variance test
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Load v-test functions
source(here::here("src/functions.R"))

# Load data
dat <- readRDS(
  here::here("data/processed/counts/dat_norm.rds")
)

# Genes to test
genes_maternal <- readRDS(here::here("output/genes_to_test/maternal.rds"))
genes_zygotic <- readRDS(here::here("output/genes_to_test/zygotic.rds"))

# Samples to potentially exclude from zygotic samples for v-test
outlier_zygotic_samples <- readRDS(
  here::here("output/qc/outlier_zygotic_samples.rds")
)

# Define values for v-test calculations
n_perm <- 20000
set.seed(1)


# Parametric -------------------------------------------------------------------

## Estimate broad sense heritability for each gene -----------------------------

### Maternal ----
results_maternal <- dat |>
  filter(stage == "maternal") |>
  filter(gene %in% genes_maternal) |>
  group_by(gene, gene_symbol) |>
  summarise(par1 = list(counts[str_detect(sample, "S")]),
            par2 = list(counts[str_detect(sample, "V")]),
            f2 = list(counts[str_detect(sample, "F2")]),
            .groups = "drop") |>
  mutate(v_res = pmap(list(par1, par2, f2),
                      ~ v_test(..1, ..2, ..3,
                              n_perm = n_perm,
                              estimate_heritability = TRUE))) |>
  mutate(v = map_dbl(v_res, "v"),
         heritability = map_dbl(v_res, "heritability"),
         p_value_dir = map_dbl(v_res, "p_value_dir"),
         p_value_stab = map_dbl(v_res, "p_value_stab"))

# Save
saveRDS(
  results_maternal,
  here::here("output/v_test/parametric/h2_est/maternal.rds")
)

### Zygotic v-test ----
#### All samples ----
results_zygotic <- dat |> 
  filter(stage == "zygotic") |> 
  filter(gene %in% genes_zygotic) |> 
  group_by(gene, gene_symbol) |>
  summarise(par1 = list(counts[str_detect(sample, "S")]),
            par2 = list(counts[str_detect(sample, "V")]),
            f2 = list(counts[str_detect(sample, "F2")]),
            .groups = "drop") |>
  mutate(v_res = pmap(list(par1, par2, f2),
                      ~ v_test(..1, ..2, ..3,
                               n_perm = n_perm,
                               estimate_heritability = TRUE))) |> 
  mutate(v = map_dbl(v_res, "v"),
         heritability = map_dbl(v_res, "heritability"),
         p_value_dir = map_dbl(v_res, "p_value_dir"),
         p_value_stab = map_dbl(v_res, "p_value_stab"))

# Save
saveRDS(
  results_zygotic, 
  here::here("output/v_test/parametric/h2_est/zygotic.rds")
)

#### Filtered samples ----
results_zygotic_filt <- dat |> 
  filter(stage == "zygotic") |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  filter(gene %in% genes_zygotic) |> 
  group_by(gene, gene_symbol) |>
  summarise(par1 = list(counts[str_detect(sample, "S")]),
            par2 = list(counts[str_detect(sample, "V")]),
            f2 = list(counts[str_detect(sample, "F2")]),
            .groups = "drop") |>
  mutate(v_res = pmap(list(par1, par2, f2),
                      ~ v_test(..1, ..2, ..3,
                               n_perm = n_perm,
                               estimate_heritability = TRUE))) |> 
  mutate(v = map_dbl(v_res, "v"),
         heritability = map_dbl(v_res, "heritability"),
         p_value_dir = map_dbl(v_res, "p_value_dir"),
         p_value_stab = map_dbl(v_res, "p_value_stab"))

# Save
saveRDS(
  results_zygotic_filt, 
  here::here("output/v_test/parametric/h2_est/zygotic_filt.rds")
)

# Heritability = 1 -------------------------------------------------------------

## Maternal v-test ----
results_maternal <- dat |>
  filter(stage == "maternal") |>
  filter(gene %in% genes_maternal) |>
  group_by(gene, gene_symbol) |>
  summarise(par1 = list(counts[str_detect(sample, "S")]),
            par2 = list(counts[str_detect(sample, "V")]),
            f2 = list(counts[str_detect(sample, "F2")]),
            .groups = "drop") |>
  mutate(v_res = pmap(list(par1, par2, f2),
                      ~ v_test(..1, ..2, ..3,
                               n_perm = n_perm,
                               estimate_heritability = FALSE))) |>
  mutate(v = map_dbl(v_res, "v"),
         heritability = map_dbl(v_res, "heritability"),
         p_value_dir = map_dbl(v_res, "p_value_dir"),
         p_value_stab = map_dbl(v_res, "p_value_stab"))

# Save
saveRDS(
  results_maternal,
  here::here("output/v_test/parametric/h2_1/maternal.rds")
)

## Zygotic v-test ----
#### All samples ----
results_zygotic <- dat |>
  filter(stage == "zygotic") |>
  filter(gene %in% genes_zygotic) |>
  group_by(gene, gene_symbol) |>
  summarise(par1 = list(counts[str_detect(sample, "S")]),
            par2 = list(counts[str_detect(sample, "V")]),
            f2 = list(counts[str_detect(sample, "F2")]),
            .groups = "drop") |>
  mutate(v_res = pmap(list(par1, par2, f2),
                      ~ v_test(..1, ..2, ..3,
                               n_perm = n_perm,
                               estimate_heritability = FALSE))) |>
  mutate(v = map_dbl(v_res, "v"),
         heritability = map_dbl(v_res, "heritability"),
         p_value_dir = map_dbl(v_res, "p_value_dir"),
         p_value_stab = map_dbl(v_res, "p_value_stab"))

# Save
saveRDS(
  results_zygotic,
  here::here("output/v_test/parametric/h2_1/zygotic.rds")
)

#### Filtered samples ----
results_zygotic_filt <- dat |>
  filter(stage == "zygotic") |>
  filter(!(sample %in% outlier_zygotic_samples)) |>
  filter(gene %in% genes_zygotic) |>
  group_by(gene, gene_symbol) |>
  summarise(par1 = list(counts[str_detect(sample, "S")]),
            par2 = list(counts[str_detect(sample, "V")]),
            f2 = list(counts[str_detect(sample, "F2")]),
            .groups = "drop") |>
  mutate(v_res = pmap(list(par1, par2, f2),
                      ~ v_test(..1, ..2, ..3,
                               n_perm = n_perm,
                               estimate_heritability = FALSE))) |>
  mutate(v = map_dbl(v_res, "v"),
         heritability = map_dbl(v_res, "heritability"),
         p_value_dir = map_dbl(v_res, "p_value_dir"),
         p_value_stab = map_dbl(v_res, "p_value_stab"))

# Save
saveRDS(
  results_zygotic_filt,
  here::here("output/v_test/parametric/h2_1/zygotic_filt.rds")
)

# Nonparametric ----------------------------------------------------------------
## Maternal v-test ----
results_maternal <- dat |>
  filter(stage == "maternal") |>
  filter(gene %in% genes_maternal) |>
  group_by(gene, gene_symbol) |>
  summarise(par1 = list(counts[str_detect(sample, "S")]),
            par2 = list(counts[str_detect(sample, "V")]),
            f2 = list(counts[str_detect(sample, "F2")]),
            .groups = "drop") |>
  mutate(p_value_shapiro = map_dbl(f2, ~shapiro.test(.x)$p.value)) |>
  mutate(v_res = pmap(list(par1, par2, f2),
                      ~ v_test_nonparametric(..1, ..2, ..3,
                                             n_perm = n_perm))) |>
  mutate(obs_kw = map_dbl(v_res, "obs_kw"),
         p_value_dir = map_dbl(v_res, "p_value_dir"),
         p_value_stab = map_dbl(v_res, "p_value_stab"))

# Save
saveRDS(
  results_maternal,
  here::here("output/v_test/nonparametric/maternal.rds")
)

## Zygotic v-test ----
#### All samples ----
results_zygotic <- dat |>
  filter(stage == "zygotic") |>
  filter(gene %in% genes_zygotic) |>
  group_by(gene, gene_symbol) |>
  summarise(par1 = list(counts[str_detect(sample, "S")]),
            par2 = list(counts[str_detect(sample, "V")]),
            f2 = list(counts[str_detect(sample, "F2")]),
            .groups = "drop") |>
  mutate(p_value_shapiro = map_dbl(f2, ~shapiro.test(.x)$p.value)) |>
  mutate(v_res = pmap(list(par1, par2, f2),
                      ~ v_test_nonparametric(..1, ..2, ..3,
                                             n_perm = n_perm))) |>
  mutate(obs_kw = map_dbl(v_res, "obs_kw"),
         p_value_dir = map_dbl(v_res, "p_value_dir"),
         p_value_stab = map_dbl(v_res, "p_value_stab"))

# Save
saveRDS(
  results_zygotic,
  here::here("output/v_test/nonparametric/zygotic.rds")
)

#### Filtered samples ----
results_zygotic_filt <- dat |>
  filter(stage == "zygotic") |>
  filter(!(sample %in% outlier_zygotic_samples)) |>
  filter(gene %in% genes_zygotic) |>
  group_by(gene, gene_symbol) |>
  summarise(par1 = list(counts[str_detect(sample, "S")]),
            par2 = list(counts[str_detect(sample, "V")]),
            f2 = list(counts[str_detect(sample, "F2")]),
            .groups = "drop") |>
  mutate(p_value_shapiro = map_dbl(f2, ~shapiro.test(.x)$p.value)) |>
  mutate(v_res = pmap(list(par1, par2, f2),
                      ~ v_test_nonparametric(..1, ..2, ..3,
                                             n_perm = n_perm))) |>
  mutate(obs_kw = map_dbl(v_res, "obs_kw"),
         p_value_dir = map_dbl(v_res, "p_value_dir"),
         p_value_stab = map_dbl(v_res, "p_value_stab"))

# Save
saveRDS(
  results_zygotic_filt,
  here::here("output/v_test/nonparametric/zygotic_filt.rds")
)