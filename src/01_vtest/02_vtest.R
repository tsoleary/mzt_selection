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

# Define values for permutations
n_perm <- 20000
set.seed(1)

message("starting!")

# Maternal v-test ----
results_maternal <- dat |>
  filter(stage == "maternal") |>
  filter(gene %in% genes_maternal) |>
  group_by(gene, gene_symbol) |>
  summarise(par1 = list(counts[str_detect(sample, "S")]),
            par2 = list(counts[str_detect(sample, "V")]),
            f2 = list(counts[str_detect(sample, "F2")]),
            .groups = "drop") |>
  mutate(v_res = pmap(list(par1, par2, f2),
                      ~ v_test_nonparametric(..1, ..2, ..3,
                                             n_perm = n_perm))) |>
  mutate(obs_kw = map_dbl(v_res, "obs_kw"),
         p_value = map_dbl(v_res, "p_value"),
         selection_type = map_chr(v_res, "selection_type"),
         med_par_spread = map_dbl(v_res, "med_par_spread"),
         med_f2_spread = map_dbl(v_res, "med_f2_spread"))

# Save
saveRDS(
  results_maternal,
  here::here("output/v_test/maternal.rds")
)

message("maternal done!")

# Zygotic v-test ----
## All samples ----
results_zygotic <- dat |>
  filter(stage == "zygotic") |>
  filter(gene %in% genes_zygotic) |>
  group_by(gene, gene_symbol) |>
  summarise(par1 = list(counts[str_detect(sample, "S")]),
            par2 = list(counts[str_detect(sample, "V")]),
            f2 = list(counts[str_detect(sample, "F2")]),
            .groups = "drop") |>
  mutate(v_res = pmap(list(par1, par2, f2),
                      ~ v_test_nonparametric(..1, ..2, ..3,
                                             n_perm = n_perm))) |>
  mutate(obs_kw = map_dbl(v_res, "obs_kw"),
         p_value = map_dbl(v_res, "p_value"),
         selection_type = map_chr(v_res, "selection_type"),
         med_par_spread = map_dbl(v_res, "med_par_spread"),
         med_f2_spread = map_dbl(v_res, "med_f2_spread"))

# Save
saveRDS(
  results_zygotic,
  here::here("output/v_test/zygotic.rds")
)

message("zygotic done!")

## Filtered samples ----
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
                      ~ v_test_nonparametric(..1, ..2, ..3,
                                             n_perm = n_perm))) |>
  mutate(obs_kw = map_dbl(v_res, "obs_kw"),
         p_value = map_dbl(v_res, "p_value"),
         selection_type = map_chr(v_res, "selection_type"),
         med_par_spread = map_dbl(v_res, "med_par_spread"),
         med_f2_spread = map_dbl(v_res, "med_f2_spread"))

# Save
saveRDS(
  results_zygotic_filt,
  here::here("output/v_test/zygotic_filt.rds")
)

message("zygotic filtered done!")