# ------------------------------------------------------------------------------
# Differential TE expression with DESeq2
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(DESeq2)
library(tidyverse)

# Load data --------------------------------------------------------------------
te_counts <- read_csv(
  here::here("output/te/te_counts_matrix.csv"),
  show_col_types = FALSE
)
gene_counts <- read_csv(
  here::here("output/te/gene_counts_star.csv"),
  show_col_types = FALSE
)
sample_info <- read_csv(
  here::here("output/te/te_sample_info.csv"),
  show_col_types = FALSE
)
te_totals <- read_csv(
  here::here("output/te/te_totals_per_sample.csv"),
  show_col_types = FALSE
)

outlier_zygotic_samples <- readRDS(
  here::here("output/qc/outlier_zygotic_samples.rds")
)

# Build the combined count matrix ----------------------------------------------
te_counts <- te_counts |> 
  filter(te_class %in% c("LTR", "LINE", "DNA", "RC"))

te_features <- te_counts$feature

combined <- te_counts |> 
  select(-te_name, -te_family, -te_class) |> 
  bind_rows(gene_counts) |> 
  column_to_rownames("feature") |> 
  as.matrix() |> 
  round()

# Sample table -----------------------------------------------------------------
col_data <- sample_info |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  mutate(stage = factor(stage, levels = c("maternal", "zygotic")),
         genotype = factor(genotype, levels = c("SK", "VT", "F2"))) |> 
  column_to_rownames("sample")

combined <- combined[, rownames(col_data)]
table(col_data$genotype, col_data$stage)

# Normalized counts across all samples 
DESeqDataSetFromMatrix(countData = combined,
                       colData   = col_data,
                       design    = ~ 1) |> 
  estimateSizeFactors() |> 
  counts(normalized = TRUE) |> 
  as.data.frame() |> 
  rownames_to_column("feature") |> 
  write_csv(here::here("output/te/gene_te_counts_norm_star.csv"))

# DEseq function for one comparison --------------------------------------------
run_deseq <- function(samples, design, contrast, label) {
  cd <- col_data[samples, , drop = FALSE] |> droplevels()
  mat <- combined[, samples]
  keep <- rowSums(mat) >= 10
  
  dds <- DESeqDataSetFromMatrix(countData = mat[keep, ],
                                colData = cd,
                                design = design) |> 
    DESeq(quiet = TRUE)
  
  results(dds, contrast = contrast) |> 
    as_tibble(rownames = "feature") |> 
    filter(feature %in% te_features) |> 
    mutate(comparison = label, n_samples = length(samples))
}

# Run all three comparisons ----------------------------------------------------
samples_mat <- rownames(col_data)[col_data$stage == "maternal" &
                                    col_data$genotype %in% c("SK", "VT")]
samples_zyg <- rownames(col_data)[col_data$stage == "zygotic" &
                                    col_data$genotype %in% c("SK", "VT")]
samples_par <- rownames(col_data)[col_data$genotype %in% c("SK", "VT")]

res_all <- bind_rows(
  run_deseq(samples_mat, ~ genotype, c("genotype", "VT", "SK"),
            "stage 2: VT vs SK"),
  run_deseq(samples_zyg, ~ genotype, c("genotype", "VT", "SK"),
            "stage 5: VT vs SK"),
  run_deseq(samples_par, ~ genotype + stage, c("stage", "zygotic", "maternal"),
            "stage 5 vs stage 2")
) |> 
  left_join(select(te_counts, feature, te_name, te_family, te_class),
            by = "feature") |> 
  select(comparison, te_name, te_family, te_class, baseMean,
         log2FoldChange, lfcSE, pvalue, padj, n_samples)

res_all |> 
  filter(comparison != "stage 5 vs stage 2") |> 
  write_csv(here::here("output/te/deseq_te_results.csv"))

# Count up the DE TEs ----------------------------------------------------------
summary_tbl <- res_all |> 
  group_by(comparison) |> 
  summarise(
    n_samples = n_samples[1],
    n_tested  = sum(!is.na(padj)),
    n_sig     = sum(padj < 0.05, na.rm = TRUE),
    sig_up    = sum(padj < 0.05 & log2FoldChange > 0, na.rm = TRUE),
    sig_down  = sum(padj < 0.05 & log2FoldChange < 0, na.rm = TRUE),
    all_up    = sum(log2FoldChange > 0 & !is.na(padj), na.rm = TRUE),
    median_l2fc = median(log2FoldChange[!is.na(padj)]),
    .groups = "drop"
  ) |> 
  mutate(pct_sig = round(100 * n_sig / n_tested, 1),
         binom_p = map2_dbl(all_up, n_tested,
                            \(k, n) binom.test(k, n, 0.5)$p.value))

summary_tbl

write_csv(summary_tbl,
          here::here("output/te/deseq_te_summary.csv"))

# All significant families
res_all |> 
  filter(padj < 0.05, comparison != "stage 5 vs stage 2") |> 
  mutate(higher_in = if_else(log2FoldChange > 0, "Vermont", "St. Kitts")) |> 
  arrange(comparison, padj) |> 
  select(comparison, te_name, te_class, log2FoldChange, padj, higher_in)

# TE reads as a percent of assigned reads --------------------------------------
te_totals |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  mutate(stage = factor(stage, levels = c("maternal", "zygotic"),
                        labels = c("Stage 2", "Stage 5")),
         genotype = factor(genotype, levels = c("SK", "F2", "VT"))) |> 
  summarise(n = n(), mean_pct_te = mean(pct_te), .by = c(stage, genotype)) |> 
  arrange(stage, genotype)
