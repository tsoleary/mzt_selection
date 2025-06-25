# ------------------------------------------------------------------------------
# Individual gene plots
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Load data
dat_raw <- readRDS(here::here("data/processed/counts/dat_raw.rds")) 
dat_norm <- readRDS(here::here("data/processed/counts/dat_norm.rds")) 

# Set colors for plotting
# Colors for genotypes
colors_genotypes <- c(
  "#FFD100", 
  "#154734", 
  colorspace::desaturate("#8a8c1a", amount = 0.5)
)


# Individual genes ------

# # Find genes with multiple zeros to plot
# dat_raw |> 
#   filter(counts > 0 & stage == "maternal") |> 
#   group_by(gene_symbol, genotype) |> 
#   tally() |> 
#   pivot_wider(names_from = genotype,
#               values_from = n) |> 
#   filter(F2 == 5 & Vermont == 2 & `St. Kitts` == 2) |> 
#   pull(gene_symbol)



# Plot a specific gene
gene2plot <- "GstE9"
gene2plot <- "Hsp68"

# hsp_res <- maternal |> 
#   filter(gene_symbol == gene2plot) |> 
#   pull(v.h2_1)

# ## Permutation
# hsp_res[[1]]$v_perms |> 
#   as_tibble() |> 
#   dplyr::rename("v_perms" = "value") |> 
#   ggplot(aes(x = v_perms)) +
#   geom_histogram(color = "grey20",
#                  fill = "grey80") +
#   geom_vline(xintercept = hsp_res[[1]]$v,
#              color = "steelblue",
#              size = 1.1,
#              linetype = 2) +
#   scale_x_continuous(transform = "log10") +
#   theme_minimal()

## Density plot ----

# Filter specific stage and gene 
dat_plot <- dat_norm |> 
  filter(stage == "maternal") |> 
  #filter(!(sample %in% outlier_zygotic_samples)) |> 
  filter(gene_symbol == gene2plot) |> 
  mutate(genotype = 
           factor(genotype, levels = c("St. Kitts", "Vermont", "F2")))

# Plot
dat_plot |> 
  ggplot(aes(x = counts, 
             fill = genotype, 
             color = genotype)) +
  geom_density(
    data = filter(dat_plot, genotype == "F2"),
    aes(y = after_stat(scaled)),
    adjust = 1.5,
    alpha = 0.75) +
  geom_density(
    data = filter(dat_plot, genotype != "F2"),
    aes(y = after_stat(scaled) * 0.3),
    adjust = 1.5,
    alpha = 0.75) +
  geom_point(aes(x = counts, 
                 y = -0.05),
             shape = 21,
             alpha = 0.75,
             color = "grey80",
             size = 4) +
  scale_fill_manual(values = colors_genotypes[c(3, 1, 2)]) +
  scale_color_manual(values = colors_genotypes[c(3, 1, 2)]) +
  scale_x_continuous(name = "Normalized counts") +
  theme_minimal() +
  labs(title = gene2plot) +
  theme(legend.title = element_blank(),
        axis.text.y = element_blank(),
        plot.title = element_text(face = "italic"),
        axis.title.y = element_blank())
