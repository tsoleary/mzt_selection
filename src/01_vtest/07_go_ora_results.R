# ------------------------------------------------------------------------------
# Gene ontology overrepresentation results
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Load and compile GO ORA results from WebGestalt
go <- fs::dir_ls(here::here("output/go/results/"), 
                   recurse = TRUE, 
                   regexp = "/enrichment_results.*\\.txt$") |> 
  set_names() |> 
  map_dfr(read_tsv, .id = "filepath") |> 
  mutate(group = fs::path_file(fs::path_dir(filepath))) |> 
  select(-filepath) |> 
  mutate(selection_type = ifelse(str_detect(group, "dir"), 
                        "directional", "stabilizing")) |> 
  mutate(stage = ifelse(str_detect(group, "mat"), 
                        "Stage 2", "Stage 5")) |> 
  mutate(filt = ifelse(str_detect(group, "filt"),
                       TRUE, FALSE)) |> 
  mutate(dir = case_when(str_detect(group, "vt") ~ "Vermont",
                         str_detect(group, "sk") ~ "St. Kitts",
                         .default = NA)) |> 
  mutate(db = case_when(str_detect(group, "_cc$") ~ "CC",
                        str_detect(group, "_mf$") ~ "MF",
                         .default = "BP"))


# Save compiled results
saveRDS(
  go, 
  here::here("output/go/results/go_ora_results_combined.rds")
)
write_csv(
  go, 
  here::here("output/go/results/go_ora_results_combined.csv")
)

# Stage 2 & stage 5 stabilizing & directional GO results ----------------------

# Plot go results 
go_plot <- go |> 
  filter(stage == "Stage 2" | filt) |> 
  mutate(group = paste0(stage, " — ", selection_type)) |> 
  group_by(group) |> 
  mutate(description = ifelse(db != "BP", paste0(db, ": ", description), description)) |> 
  mutate(description = 
           fct_reorder(description, enrichmentRatio, .desc = FALSE)) |>  
  ungroup()

# Make go plot
p_stab <- go_plot |> 
  filter(selection_type == "stabilizing") |> 
  ggplot(aes(enrichmentRatio, 
             description, 
             size = size, 
             fill = FDR)) +
  geom_point(shape = 21) +
  scale_x_continuous(limits = c(1, 6.5), 
                     name = "Enrichment ratio") +
  scale_fill_gradient(low = "firebrick", 
                      high = "grey90", 
                      limits = c(0, 0.1)) +
  scale_size_continuous(limits = c(20, 500)) +
  scale_y_discrete(expand = expansion(add = 0.8)) +
  labs(size = "Gene set\nsize",
       title = "Stabilizing selection") +
  ggforce::facet_col(
    vars(stage),
    scales = "free_y",
    space = "free",
    strip.position = "top") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 18, hjust = 0.5),
    panel.spacing = unit(1, "lines"),
    strip.text = element_text(size = 16),
    axis.title.y = element_blank(),
    strip.placement = "outside")

# Extract legend
leg <- cowplot::get_legend(p_stab)
p_stab <- p_stab + theme(legend.position = "none")

# Shared in the stabilizing selection ------------------------------------------

# Maternal and zygotic genes both have positive regulation of RNA biosynthetic 
#   process as an overrepresented GO term in stabilizing selection genes
prRNA_genes <- go |> 
  filter(description == "positive regulation of RNA biosynthetic process") |> 
  pull(userId) |>
  strsplit(";")

# Shared genes represented in this GO category
prRNA_shared <- if (length(prRNA_genes) > 1) {
  base::intersect(prRNA_genes[[1]], prRNA_genes[[2]])
} else {
  character(0)
}

# Out of 18 and 10 genes there are no shared genes in this overrepresented GO 
#  category
lengths(prRNA_genes)


# Directional selection --------------------------------------------------------

# Vermont higher
p_vt <- go_plot |> 
  filter(dir == "Vermont") |> 
  ggplot(aes(enrichmentRatio, 
             description, 
             size = size, 
             fill = FDR)) +
  geom_point(shape = 21) +
  scale_x_continuous(limits = c(1, 12),
                     breaks = seq(2, 12, 2),
                     name = "Enrichment ratio") +
  scale_fill_gradient(low = "firebrick", 
                      high = "grey90", 
                      limits = c(0, 0.1)) +
  scale_size_continuous(limits = c(20, 500)) +
  scale_y_discrete(expand = expansion(add = 0.8)) +
  labs(size = "Gene set\nsize",
       title = "Directional selection for higher in VT") +
  ggforce::facet_col(
    vars(stage),
    scales = "free_y",
    space = "free",
    strip.position = "top") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 18, hjust = 0.5),
    panel.spacing = unit(1, "lines"),
    strip.text = element_text(size = 16),
    axis.title.y = element_blank(),
    strip.placement = "outside",
    legend.position = "none")


# St. Kitts higher
p_sk <- go_plot |> 
  filter(dir == "St. Kitts") |> 
  ggplot(aes(enrichmentRatio, 
             description, 
             size = size, 
             fill = FDR)) +
  geom_point(shape = 21) +
  scale_x_continuous(limits = c(1, 12),
                     breaks = seq(2, 12, 2),
                     name = "Enrichment ratio") +
  scale_fill_gradient(low = "firebrick", 
                      high = "grey90", 
                      limits = c(0, 0.1)) +
  scale_size_continuous(limits = c(20, 500)) +
  scale_y_discrete(expand = expansion(add = 0.8)) +
  labs(size = "Gene set\nsize",
       title = "Directional selection for higher in SK") +
  ggforce::facet_col(
    vars(stage),
    scales = "free_y",
    space = "free",
    strip.position = "top") +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 18, hjust = 0.5),
    panel.spacing = unit(1, "lines"),
    strip.text = element_text(size = 16),
    axis.title.y = element_blank(),
    strip.placement = "outside",
    legend.position = "none")


# Shared between VT high -------------------------------------------------------
# Organic acid metabolic process is overrepresented in the genes that have been
#   directionally selected for higher VT expression in both maternal and zygotic
#   stages. Which genes do they share in common?

# Get list of genes for each
oamp_genes <- go |> 
  filter(!is.na(dir)) |> 
  filter(description == "organic acid metabolic process") |> 
  pull(userId) |>
  strsplit(";")

# Shared
oamp_shared <- if (length(oamp_genes) > 1) {
  base::intersect(oamp_genes[[1]], oamp_genes[[2]])
} else {
  character(0)
}

# Out of 21 and 18 total genes they share 4 genes that are directionally 
#   selected in both
lengths(oamp_genes)


# Combine GO plot 
p <- cowplot::plot_grid(
  p_stab,
  p_vt,
  p_sk,
  labels = c("A", "B", "C"),
  nrow = 3,
  label_size = 18,
  rel_heights = c(1.8, 1.15, 0.6),
  align = "v"
)
sf_go <- cowplot::plot_grid(
  p,
  leg,
  nrow = 1,
  rel_widths = c(10, 1)
)

saveRDS(sf_go, here::here("output/figs/panels/sf_go.rds"))

ggsave(
  plot = sf_go,
  here::here("output/figs/go/sf_go_combined.pdf"),
  width = 8.5,
  height = 10,
  units = "in"
)
ggsave(
  plot = sf_go,
  here::here("output/figs/go/sf_go_combined.png"),
  width = 8.5,
  height = 10,
  units = "in"
)


