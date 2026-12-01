# ------------------------------------------------------------------------------
# Import data from salmon
# TS O'Leary
# ------------------------------------------------------------------------------

# Stage naming -----------------------------------------------------------------
# Sample IDs show stage: M = Bownes stage 2 (maternal), Z = Bownes stage 5
# (zygotic). The manuscript uses stage 2 and stage 5 throughout. The code
# sometimes labels maternal/zygotic which match the sample names

# Load libraries
library(tidyverse)
library(tximport)
library(DESeq2)

# Create vector quant.sf from salmon 
quant_files <- list.files(
  here::here("data/processed/seq/salmon"), 
  pattern = "quant.sf$", 
  full.names = TRUE,
  recursive = TRUE)

# Name the quant_files vector with their sample names 
names(quant_files) <- quant_files |> 
  dirname() |> 
  basename()

# Create metadata for later
sample_table <- tibble(
  sample = names(quant_files)) |> 
  mutate(stage = case_when(str_detect(sample, "M") ~ "maternal",
                           str_detect(sample, "Z") ~ "zygotic"),
         generation = case_when(str_detect(sample, "F2") ~ "F2",
                                .default = "parental"),
         genotype = case_when(str_detect(sample, "V") ~ "Vermont",
                              str_detect(sample, "S") ~ "St. Kitts",
                              str_detect(sample, "F2") ~ "F2")) |> 
  mutate(stage = factor(stage))

# Save 
saveRDS(
  sample_table,
  here::here("data/processed/counts/sample_table.rds")
)


# Load a tx2gene mapping
tx2gene <- read_tsv(
  here::here("data/raw/tx2gene.tsv"),
  col_names = c("TXNAME", "GENEID"))

# Load a gene2symbol mapping
gene2symbol <- read_tsv(
  here::here("data/raw/gene2symbol.tsv"),
  col_names = c("gene", "gene_symbol"))


# Import data with tximport ----
txi <- tximport(files = quant_files,
                type = "salmon",
                tx2gene = tx2gene,
                ignoreTxVersion = TRUE,
                countsFromAbundance = "lengthScaledTPM")

# Create a DESeq2 dataset 
dds <- DESeqDataSetFromTximport(
  txi,
  colData = sample_table,
  design  = ~ stage
)

# Normalize data
dds <- estimateSizeFactors(dds)

# Save 
saveRDS(
  dds,
  here::here("data/processed/counts/dds.rds")
)

# Save raw gene counts 
counts(dds) |> 
  as.data.frame() |> 
  rownames_to_column("gene") |> 
  write_csv(here::here("data/processed/counts/gene_counts_raw_salmon.csv"))

# Save raw gene counts in long form 
dat_raw <- counts(dds) |> 
  as.data.frame() |> 
  rownames_to_column("gene") |> 
  pivot_longer(cols = contains("M") | contains("Z"),
               names_to = "sample",
               values_to = "counts") |> 
  left_join(gene2symbol) |> 
  left_join(sample_table)

# Save 
saveRDS(
  dat_raw,
  here::here("data/processed/counts/dat_raw.rds")
)

# Variance-stabilizing transform 
vst_mat <- vst(dds) |> 
  assay()

# Save vst counts as a wide matrix 
vst_mat |> 
  as.data.frame() |> 
  rownames_to_column("gene") |> 
  write_csv(here::here("data/processed/counts/gene_counts_vst_salmon.csv"))

# Save vst normalized gene counts in long form 
dat_norm <- vst_mat |> 
  as.data.frame() |> 
  rownames_to_column("gene") |> 
  pivot_longer(cols = contains("M") | contains("Z"),
               names_to = "sample",
               values_to = "counts") |> 
  left_join(gene2symbol) |> 
  left_join(sample_table)

# Save 
saveRDS(
  dat_norm,
  here::here("data/processed/counts/dat_norm.rds")
)


# Get gene-chromosome locations for zygotic sex specific expression later ------ 

# Connect to the Ensembl mart for fly
mart <- biomaRt::useMart(
  "ensembl", 
  dataset = "dmelanogaster_gene_ensembl"
)

# Pull gene name and chromosome
gene_chr <- biomaRt::getBM(
  attributes = c("flybase_gene_id",
                 "chromosome_name"),
  mart = mart) |>
  dplyr::rename("gene" = "flybase_gene_id") |> 
  filter(gene != "")

# Save 
saveRDS(
  gene_chr,
  here::here("data/raw/gene_chr.rds")
)


