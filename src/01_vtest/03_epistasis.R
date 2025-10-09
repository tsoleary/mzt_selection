# ------------------------------------------------------------------------------
# Epistasis calculation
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

# Define values for epistasis calculations
n_perm <- 1
set.seed(1)


# Maternal ----
results_maternal <- dat |>
  filter(stage == "maternal") |>
  filter(gene %in% genes_maternal) |>
  group_by(gene, gene_symbol) |>
  summarise(par1 = list(counts[str_detect(sample, "S")]),
            par2 = list(counts[str_detect(sample, "V")]),
            f2 = list(counts[str_detect(sample, "F2")]),
            .groups = "drop") |>
  mutate(res = pmap(list(par1, par2, f2),
                      ~ epistasis(..1, ..2, ..3,
                                  n_perm = n_perm))) |> 
  mutate(delta = map_dbl(res, "delta"),
         t = map_dbl(res, "t"),
         p_value = map_dbl(res, "p_value"),
         mean_f2 = map_dbl(res, "mean_f2"),
         mean_sk = map_dbl(res, "mean_sk"),
         mean_vt = map_dbl(res, "mean_vt"))

# Save
saveRDS(
  results_maternal,
  here::here("output/epistasis/maternal_1.rds")
)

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
  mutate(res = pmap(list(par1, par2, f2),
                    ~ epistasis(..1, ..2, ..3,
                                n_perm = n_perm))) |> 
  mutate(delta = map_dbl(res, "delta"),
         t = map_dbl(res, "t"),
         p_value= map_dbl(res, "p_value"),
         mean_f2 = map_dbl(res, "mean_f2"),
         mean_sk = map_dbl(res, "mean_sk"),
         mean_vt = map_dbl(res, "mean_vt"))
# Save
saveRDS(
  results_zygotic, 
  here::here("output/epistasis/zygotic_1.rds")
)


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
  mutate(res = pmap(list(par1, par2, f2),
                    ~ epistasis(..1, ..2, ..3,
                                n_perm = n_perm))) |> 
  mutate(delta = map_dbl(res, "delta"),
         t = map_dbl(res, "t"),
         p_value= map_dbl(res, "p_value"),
         mean_f2 = map_dbl(res, "mean_f2"),
         mean_sk = map_dbl(res, "mean_sk"),
         mean_vt = map_dbl(res, "mean_vt"))

# Save
saveRDS(
  results_zygotic_filt, 
  here::here("output/epistasis/zygotic_filt_1.rds")
)
