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
sample_table <- read_csv(here::here("data/raw/metadata.csv"))
#rownames(sample_table) <- sample_table$sample

# Load a tx2gene mapping
tx2gene <- read_tsv("path/to/tx2gene.tsv",
                    col_names = c("TXNAME", "GENEID"))


# Import with tximport 
txi <- tximport(files = quant_files,
                type = "salmon",
                txOut = TRUE,
                ignoreTxVersion = TRUE,
                countsFromAbundance = "lengthScaledTPM")
# now txi$counts is a gene-level count matrix
#    txi$abundance is gene-level TPM

# 5. build a DESeq2 dataset --------------------------------------------------
# design formula depends on your experiment; here we use "condition"
dds <- DESeqDataSetFromTximport(txi,
                                colData = sample_table,
                                design  = ~ group)


dat_counts <- counts(dds) |> 
  as.data.frame() |> 
  rownames_to_column("transcript") |> 
  pivot_longer(cols = F2M5:VZ1,
               names_to = "sample",
               values_to = "counts") |> 
  filter(counts > 0)


dat_counts |> 
  group_by(sample) |> 
  group_by(sample) |> 
  add_tally(name = "n_transcripts") |> 
  summarize(n_transcripts = mean(n_transcripts),
            median_count = median(counts),
            n_total_reads = sum(counts))


dat_counts |> 
  group_by(sample) |> 
  add_tally(name = "n_transcripts")

# Quick plot of the histogram of all samples
dat_counts |> 
  ggplot(aes(x = counts)) +
  geom_histogram(bins = 50,
                 color = "grey20",
                 fill = "grey80") +
  labs(x = expression("counts"),
       y = "Number of transcripts") +
  scale_x_continuous(transform = "log10", 
                     breaks = c(1, 10, 100, 1000, 10000, 10000, 100000),
                     labels = scales::comma_format()) +
  theme_bw() +
  theme(strip.background = element_rect(fill = "grey95")) +
  facet_wrap(~sample,
             nrow = 5)



