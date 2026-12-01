# ------------------------------------------------------------------------------
# Combine the per sample TEcount tables into one matrix
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Set path variables
count_dir <- here::here("output/te_counts")
out_dir <- here::here("output/te")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Read every per-sample table --------------------------------------------------
files <- list.files(count_dir, pattern = "\\.cntTable$", full.names = TRUE)

counts <- files |> 
  set_names(~ basename(.x) |> str_remove("\\.cntTable$")) |> 
  map(~ read_tsv(.x, show_col_types = FALSE) |> 
        rename(feature = 1, count = 2)) |> 
  bind_rows(.id = "sample") |> 
  pivot_wider(names_from = sample, values_from = count)

# Split genes from TEs ---------------------------------------------------------
# TEcount names TE rows name:family:class; everything else is a gene
te_counts <- counts |> filter(str_detect(feature, ":"))
gene_counts <- counts |> filter(!str_detect(feature, ":"))

te_counts <- te_counts |> 
  separate_wider_delim(feature, delim = ":",
                       names = c("te_name", "te_family", "te_class"),
                       cols_remove = FALSE) |> 
  relocate(feature, te_name, te_family, te_class)

# Sample table -----------------------------------------------------------------
sample_info <- tibble(sample = setdiff(names(counts), "feature")) |> 
  mutate(stage = ifelse(str_detect(sample, "Z"), "zygotic", "maternal"),
         genotype = case_when(str_detect(sample, "^F2") ~ "F2",
                              str_detect(sample, "^S") ~ "SK",
                              str_detect(sample, "^V") ~ "VT"))

table(sample_info$stage, sample_info$genotype)

# TE totals per sample ---------------------------------------------------------
te_totals <- te_counts |> 
  select(-feature, -te_name, -te_family, -te_class) |> 
  summarise(across(everything(), sum)) |> 
  pivot_longer(everything(), names_to = "sample", values_to = "te_reads")

gene_totals <- gene_counts |> 
  select(-feature) |> 
  summarise(across(everything(), sum)) |> 
  pivot_longer(everything(), names_to = "sample", values_to = "gene_reads")

totals <- sample_info |> 
  left_join(te_totals, by = "sample") |> 
  left_join(gene_totals, by = "sample") |> 
  mutate(pct_te = 100 * te_reads / (te_reads + gene_reads)) |> 
  arrange(stage, genotype, sample)

totals |> 
  summarise(n = n(),
            median_pct_te = median(pct_te),
            .by = c(stage, genotype))

# Save
write_csv(counts, file.path(out_dir, "gene_te_counts_raw_star.csv"))
write_csv(te_counts, file.path(out_dir, "te_counts_matrix.csv"))
write_csv(gene_counts, file.path(out_dir, "gene_counts_star.csv"))
write_csv(sample_info, file.path(out_dir, "te_sample_info.csv"))
write_csv(totals, file.path(out_dir, "te_totals_per_sample.csv"))
