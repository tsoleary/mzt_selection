# ------------------------------------------------------------------------------
# Import data from salmon
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)
library(tximport)
library(DESeq2)

# Load data
quant_files <- list.files(
  here::here("data/processed/seq/salmon"), 
  pattern = "quant.sf$", 
  full.names = TRUE,
  recursive = TRUE)

# Name the files with their samples
names(quant_files) <- quant_files |> 
  dirname() |> 
  basename()

# Load metadata
sample_table <- read_csv(here::here("data/raw/metadata.csv")) |> 
  mutate(group = factor(group))
#rownames(sample_table) <- sample_table$sample

# Load a tx2gene mapping
tx2gene <- read_tsv(
  here::here("data/raw/tx2gene.tsv"),
  col_names = c("TXNAME", "GENEID"))


# Import with tximport 
txi <- tximport(files = quant_files,
                type = "salmon",
                tx2gene = tx2gene,
                ignoreTxVersion = TRUE,
                countsFromAbundance = "lengthScaledTPM")

# Create a DESeq2 dataset 
dds <- DESeqDataSetFromTximport(
  txi,
  colData = sample_table,
  design  = ~ group
)


counts(dds) |> 
  as.data.frame() |> 
  rownames_to_column("transcript") |> 
  pivot_longer(cols = F2M5:VZ1,
               names_to = "sample",
               values_to = "counts") |> 
  filter(counts > 0) |> 
  group_by(sample) |> 
  group_by(sample) |> 
  add_tally(name = "n_genes") |> 
  summarize(n_genes = mean(n_genes),
            median_count = median(counts),
            n_total_reads = sum(counts))

# Quick plot of the histogram of all samples
dat_counts |> 
  ggplot(aes(x = counts)) +
  geom_histogram(bins = 50,
                 color = "grey20",
                 fill = "grey80") +
  labs(x = expression("counts"),
       y = "Number of genes") +
  scale_x_continuous(transform = "log10", 
                     breaks = c(1, 10, 100, 1000, 10000, 10000, 100000),
                     labels = scales::comma_format()) +
  theme_bw() +
  theme(strip.background = element_rect(fill = "grey95")) +
  facet_wrap(~sample,
             nrow = 5)


dat_counts_symbol <- counts(dds) |> 
  as.data.frame() |> 
  rownames_to_column("transcript") |> 
  pivot_longer(cols = F2M5:VZ1,
               names_to = "sample",
               values_to = "counts") |> 
  left_join(read_tsv(here::here("data/raw/gene2symbol.tsv")),
            by = c("transcript" = "FBgn"))


# Sex-specific expression
dat_counts_symbol |> 
  filter(str_detect(sample, "Z")) |> 
  filter(symbol %in% c("msl-2", "Sxl")) |> 
  select(-transcript) |> 
  pivot_wider(values_from = counts, names_from = symbol) |> 
  ggplot() +
  geom_point(aes(x = Sxl,
                 y = `msl-2`),
             shape = 21,
             color = "grey20",
             fill = "grey80") +
  geom_abline(slope = 1,
              intercept = 0,
              linetype = 2,
              color = "grey20") +
  scale_x_continuous(limits = c(0, NA)) +
  scale_y_continuous(limits = c(0, NA)) +
  theme_minimal() +
  theme(axis.title = element_text(face = "italic"))
