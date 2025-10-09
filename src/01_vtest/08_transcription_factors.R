# ------------------------------------------------------------------------------
# Transcription factors
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Load data
maternal <- readRDS(here::here("output/v_test/summary/maternal.rds")) |> 
  mutate(MDR = med_par_spread/med_f2_spread)
zygotic <- readRDS(here::here("output/v_test/summary/zygotic.rds")) |> 
  filter(!include_outliers) |> 
  mutate(MDR = med_par_spread/med_f2_spread)

# Transcription factors
TFs <- read_tsv(here::here("data/raw/dmelanogaster_tfs.tsv")) |> 
  pull(SYMBOL)

# Maternal ----
# Proportions
maternal |> 
  mutate(TF = ifelse(gene_symbol %in% TFs, TRUE, FALSE)) |> 
  group_by(selection_type, TF) |> 
  tally() |> 
  group_by(selection_type) |> 
  mutate(p_TF = n/sum(n))

# Fishers exact test
maternal |> 
  mutate(TF = ifelse(gene_symbol %in% TFs, TRUE, FALSE)) |> 
  count(selection_type, TF) %>%
  xtabs(n ~ TF + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy() # p = 0.302

# Zygotic ----
# Proportions
zygotic |> 
  mutate(TF = ifelse(gene_symbol %in% TFs, TRUE, FALSE)) |> 
  group_by(selection_type, TF) |> 
  tally() |> 
  group_by(selection_type) |> 
  mutate(p_TF = n/sum(n))

# Fishers exact test
zygotic |> 
  mutate(TF = ifelse(gene_symbol %in% TFs, TRUE, FALSE)) |> 
  count(selection_type, TF) %>%
  xtabs(n ~ TF + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy() # p = 0.00000573
