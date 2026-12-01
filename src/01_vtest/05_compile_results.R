# ------------------------------------------------------------------------------
# Compile results from the v-test and epistasis statistics
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Load data
dat_raw <- readRDS(here::here("data/processed/counts/dat_raw.rds"))
maternal <- readRDS(here::here("output/v_test/maternal.rds")) |> 
  select(-contains("res"), -c("par1", "par2", "f2"))
zygotic <- readRDS(here::here("output/v_test/zygotic.rds"))  |> 
  select(-contains("res"), -c("par1", "par2", "f2"))
zygotic_filt <- readRDS(here::here("output/v_test/zygotic_filt.rds"))  |> 
  select(-contains("res"), -c("par1", "par2", "f2"))
maternal_epi <- readRDS(here::here("output/epistasis/maternal.rds")) |> 
  select(-contains("res"), -c("par1", "par2", "f2"))
zygotic_epi <- readRDS(here::here("output/epistasis/zygotic.rds")) |> 
  select(-contains("res"), -c("par1", "par2", "f2"))
zygotic_filt_epi <- readRDS(here::here("output/epistasis/zygotic_filt.rds")) |> 
  select(-contains("res"), -c("par1", "par2", "f2"))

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
maternal_all <- full_join(
    maternal,
    maternal_epi, 
    by = c("gene", "gene_symbol"),
    suffix = c("", ".epi")) |> 
  dplyr::rename("t.epi" = "t")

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
maternal_all_tally <- left_join(
  maternal_all,
  maternal_tally,
  by = "gene") |> 
  select(gene, gene_symbol, contains("n_"), everything()) |> 
  filter(n_total == 15) |> 
  select(-starts_with("n_")) |>
  mutate(padj.epi = p.adjust(p_value.epi, method = "BH"),
         padj = p.adjust(p_value, method = "BH")) |> 
  mutate(sig_dir = 
           ifelse(padj < 0.05 & selection_type == "directional", TRUE, FALSE),
         sig_stab = 
           ifelse(padj < 0.05 & selection_type == "stabilizing", TRUE, FALSE)) |> 
  mutate(selection_type = case_when(!sig_dir & !sig_stab ~ "no detectable selection",
                                    .default = selection_type)) |> 
  mutate(dir_dir = case_when(
    selection_type == "directional" & mean_sk > mean_vt ~ "sk_high",
    selection_type == "directional" & mean_sk < mean_vt ~ "vt_high"))

# Save results
saveRDS(
  maternal_all_tally,
  here::here("output/v_test/summary/maternal.rds")
)
write_csv(
  maternal_all_tally,
  here::here("output/v_test/summary/vtest_stage2.csv")
)

# Save files for go analysis
write_tsv(
  maternal_all_tally |> 
    select(gene_symbol),
  here::here("output/go/maternal_genes_go.txt"),
  col_names = FALSE
)
write_tsv(
  maternal_all_tally |> 
    filter(sig_stab) |> 
    select(gene_symbol),
  here::here("output/go/maternal_stab_go.txt"),
  col_names = FALSE
)
write_tsv(
  maternal_all_tally |> 
    filter(sig_dir) |> 
    select(gene_symbol),
  here::here("output/go/maternal_dir_go.txt"),
  col_names = FALSE
)
write_tsv(
  maternal_all_tally |> 
    filter(dir_dir == "sk_high") |> 
    select(gene_symbol),
  here::here("output/go/maternal_dir_sk_high_go.txt"),
  col_names = FALSE
)
write_tsv(
  maternal_all_tally |> 
    filter(dir_dir == "vt_high") |> 
    select(gene_symbol),
  here::here("output/go/maternal_dir_vt_high_go.txt"),
  col_names = FALSE
)


# Combine zygotic --------------------------------------------------------------
## All samples ----
zygotic_all_samples <- full_join(
  zygotic,
  zygotic_epi, 
  by = c("gene", "gene_symbol"),
  suffix = c("", ".epi")) |> 
  dplyr::rename("t.epi" = "t") |> 
  filter(!(gene %in% genes_sex_specific)) 

# Count the number of non-zero samples per gene
zygotic_tally_all_samples <- dat_raw |> 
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
zygotic_all_samples_with_tally <- left_join(
  zygotic_all_samples,
  zygotic_tally_all_samples,
  by = "gene") |> 
  filter(n_total == 21) |> 
  select(-starts_with("n_")) |>
  mutate(padj.epi = p.adjust(p_value.epi, method = "BH"),
         padj = p.adjust(p_value, method = "BH")) |> 
  mutate(sig_dir = 
           ifelse(padj < 0.05 & selection_type == "directional", TRUE, FALSE),
         sig_stab = 
           ifelse(padj < 0.05 & selection_type == "stabilizing", TRUE, FALSE)) |> 
  mutate(selection_type = case_when(!sig_dir & !sig_stab ~ "no detectable selection",
                                    .default = selection_type)) |> 
  mutate(dir_dir = case_when(
    selection_type == "directional" & mean_sk > mean_vt ~ "sk_high",
    selection_type == "directional" & mean_sk < mean_vt ~ "vt_high"))


## Filtered samples ----
zygotic_filt_samples <- full_join(
  zygotic_filt,
  zygotic_filt_epi, 
  by = c("gene", "gene_symbol"),
  suffix = c("", ".epi")) |> 
  dplyr::rename("t.epi" = "t") |> 
  filter(!(gene %in% genes_sex_specific))
  
# Count the number of non-zero samples per gene
zygotic_tally_filt_samples <- dat_raw |> 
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
zygotic_filt_samples_with_tally <- left_join(
  zygotic_filt_samples,
  zygotic_tally_filt_samples,
  by = "gene") |> 
  filter(n_total == 16) |> 
  select(-starts_with("n_")) |>
  mutate(padj.epi = p.adjust(p_value.epi, method = "BH"),
         padj = p.adjust(p_value, method = "BH")) |> 
  mutate(sig_dir = 
           ifelse(padj < 0.05 & selection_type == "directional", TRUE, FALSE),
         sig_stab = 
           ifelse(padj < 0.05 & selection_type == "stabilizing", TRUE, FALSE)) |> 
  mutate(selection_type = case_when(!sig_dir & !sig_stab ~ "no detectable selection",
                                     .default = selection_type)) |> 
  mutate(dir_dir = case_when(
    selection_type == "directional" & mean_sk > mean_vt ~ "sk_high",
    selection_type == "directional" & mean_sk < mean_vt ~ "vt_high"))

# Put both together
zygotic_all_and_filt_data <- bind_rows(
  list(
    "TRUE" = zygotic_all_samples_with_tally,
    "FALSE" = zygotic_filt_samples_with_tally),
  .id = "include_outliers") |> 
  mutate(include_outliers = as.logical(include_outliers))

# Save results
saveRDS(
  zygotic_all_and_filt_data,
  here::here("output/v_test/summary/zygotic.rds")
)

# Split the two stage 5 runs (w and w/o outliers) into separate data tables
write_csv(
  zygotic_all_and_filt_data |> 
    filter(!include_outliers) |> 
    select(-include_outliers),
  here::here("output/v_test/summary/vtest_stage5.csv")
)
write_csv(
  zygotic_all_and_filt_data |> 
    filter(include_outliers) |> 
    select(-include_outliers),
  here::here("output/v_test/summary/vtest_stage5_all_samples.csv")
)

# Save files for go analysis
write_tsv(
  zygotic_all_and_filt_data |> 
    select(gene_symbol) |> 
    distinct(),
  here::here("output/go/zygotic_gene_set_go.txt"),
  col_names = FALSE
)
write_tsv(
  zygotic_all_and_filt_data |> 
    filter(include_outliers) |> 
    filter(sig_dir) |> 
    select(gene_symbol),
  here::here("output/go/zygotic_all_dir_go.txt"),
  col_names = FALSE
)
write_tsv(
  zygotic_all_and_filt_data |> 
    filter(!include_outliers) |> 
    filter(sig_dir) |> 
    select(gene_symbol),
  here::here("output/go/zygotic_filt_dir_go.txt"),
  col_names = FALSE
)
write_tsv(
  zygotic_all_and_filt_data |> 
    filter(include_outliers) |> 
    filter(sig_stab) |> 
    select(gene_symbol),
  here::here("output/go/zygotic_all_stab_go.txt"),
  col_names = FALSE
)
write_tsv(
  zygotic_all_and_filt_data |> 
    filter(!include_outliers) |> 
    filter(sig_stab) |> 
    select(gene_symbol),
  here::here("output/go/zygotic_filt_stab_go.txt"),
  col_names = FALSE
)
write_tsv(
  zygotic_all_and_filt_data |> 
    filter(include_outliers) |> 
    filter(dir_dir == "sk_high") |> 
    select(gene_symbol),
  here::here("output/go/zygotic_dir_sk_high_go.txt"),
  col_names = FALSE
)
write_tsv(
  zygotic_all_and_filt_data |> 
    filter(!include_outliers) |> 
    filter(dir_dir == "sk_high") |> 
    select(gene_symbol),
  here::here("output/go/zygotic_filt_dir_sk_high_go.txt"),
  col_names = FALSE
)
write_tsv(
  zygotic_all_and_filt_data |> 
    filter(include_outliers) |> 
    filter(dir_dir == "vt_high") |> 
    select(gene_symbol),
  here::here("output/go/zygotic_dir_vt_high_go.txt"),
  col_names = FALSE
)
write_tsv(
  zygotic_all_and_filt_data |> 
    filter(!include_outliers) |> 
    filter(dir_dir == "vt_high") |> 
    select(gene_symbol),
  here::here("output/go/zygotic_filt_dir_vt_high_go.txt"),
  col_names = FALSE
)
