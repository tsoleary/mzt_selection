# ------------------------------------------------------------------------------
# Compiling some of the final figures
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)
source(here::here("src/color_theme.R"))

# Load data
dat_raw <- readRDS(here::here("data/processed/counts/dat_raw.rds"))
dat_norm <- readRDS(here::here("data/processed/counts/dat_norm.rds"))
maternal <- readRDS(here::here("output/v_test/summary/maternal.rds"))
zygotic <- readRDS(here::here("output/v_test/summary/zygotic.rds"))
outlier_zygotic_samples <- readRDS(
  here::here("output/qc/outlier_zygotic_samples.rds")
)

# GCN & development genes ------------------------------------------------------
genes2plot <- c("piwi", "rhi", "vas")

p_gcn <- dat_norm |> 
  filter(stage == "zygotic") |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  filter(gene_symbol %in% genes2plot) |> 
  mutate(gene_symbol = factor(gene_symbol, levels = genes2plot)) |> 
  mutate(genotype = 
           factor(genotype, levels = c("St. Kitts", "F2", "Vermont"))) |>
  ggplot(aes(y = counts,
             x = genotype,
             fill = genotype),
         color = "grey80") +
  geom_boxplot(alpha = 0.75) +
  ggbeeswarm::geom_beeswarm(shape = 21,
                            size = 2,
                            cex = 4,
                            alpha = 0.75) +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)]) +
  scale_y_continuous(name = "Normalized counts") +
  scale_x_discrete(labels = c("St. Kitts", expression(F[2]),
                              "Vermont")) +
  labs(title = "Directional selection in the germ cell nucleus genes") +
  theme_minimal(base_size = 14) +
  facet_wrap(~gene_symbol,
             scale = "free_y",
             nrow = 1) +
  theme(legend.title = element_blank(),
        axis.title.x = element_blank(),
        strip.text = element_text(face = "italic", size = 14),
        legend.position = "none") 




p_can_bar <- readRDS(here::here("output/figs/vignettes/canonical.rds"))


genes2plot <- c("ems", "sog", "oc")

p_zyg_stab <- dat_norm |> 
  filter(stage == "zygotic") |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  filter(gene_symbol %in% genes2plot) |> 
  mutate(gene_symbol = factor(gene_symbol, levels = genes2plot)) |> 
  mutate(genotype = 
           factor(genotype, levels = c("St. Kitts", "F2", "Vermont"))) |>
  ggplot(aes(y = counts,
             x = genotype,
             fill = genotype),
         color = "grey80") +
  geom_boxplot(alpha = 0.75) +
  ggbeeswarm::geom_beeswarm(shape = 21,
                            size = 2,
                            cex = 4,
                            alpha = 0.75) +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)]) +
  scale_y_continuous(name = "Normalized counts") +
  scale_x_discrete(labels = c("St. Kitts", expression(F[2]),
                              "Vermont")) +
  labs(title = "Canonical zygotic genes under stablizing selection") +
  theme_minimal(base_size = 14) +
  facet_wrap(~gene_symbol,
             scale = "free_y",
             nrow = 1) +
  theme(legend.title = element_blank(),
        axis.title.x = element_blank(),
        strip.text = element_text(face = "italic", size = 14),
        legend.position = "none") 



cowplot::plot_grid(
  p_gcn,
  p_can_bar,
  p_zyg_stab, 
  labels = c("A", "B", "C"),
  nrow = 3
)

ggsave(
  here::here("output/figs/final/gcn_dev.pdf"),
  height = 9,
  width = 7,
  units = "in"
)
ggsave(
  here::here("output/figs/final/gcn_dev.svg"),
  height = 9,
  width = 7,
  units = "in"
)



# Transcription factors --------------------------------------------------------
TFs <- read_tsv(here::here("data/raw/dmelanogaster_tfs.tsv")) |> 
  pull(SYMBOL)

# Maternal distribution
mat_TF_prop <- maternal |> 
  mutate(TF = ifelse(gene_symbol %in% TFs, TRUE, FALSE)) |> 
  group_by(selection_type, TF) |> 
  tally() |> 
  group_by(selection_type) |> 
  mutate(prop = n/sum(n))

# Fishers
set.seed(1); mat_TF_prop %>%
  xtabs(n ~ TF + selection_type, data = .) |> 
  fisher.test(simulate.p.value = TRUE, B = 1000000) |> 
  broom::tidy()

mat_TF_prop %>%
  xtabs(n ~ TF + selection_type, data = .) |> 
  vcd::assocstats()

# Zygotic enrichment
zyg_TF_prop <- zygotic |> 
  filter(!include_outliers) |> 
  mutate(TF = ifelse(gene_symbol %in% TFs, TRUE, FALSE)) |> 
  group_by(selection_type, TF) |> 
  tally() |> 
  group_by(selection_type) |> 
  mutate(prop = n/sum(n))

# Fishers
set.seed(1); zyg_TF_prop %>%
  xtabs(n ~ TF + selection_type, data = .) |> 
  fisher.test(simulate.p.value = TRUE, B = 1000000) |> 
  broom::tidy()

zyg_TF_prop %>%
  xtabs(n ~ TF + selection_type, data = .) |> 
  vcd::assocstats()

zygotic |> 
  filter(!include_outliers) |> 
  mutate(TF = ifelse(gene_symbol %in% TFs, TRUE, FALSE)) |> 
  filter(TF & selection_type == "stabilizing")

# Stabilizing
zyg_TF_prop |> 
  filter(selection_type != "directional") %>%
  xtabs(n ~ TF + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy()

# Directional
zyg_TF_prop %>%
  filter(selection_type != "stabilizing") |> 
  mutate(selection_type = factor(selection_type,
                                 levels = c("neutral evolution",
                                            "directional"))) %>%
  xtabs(n ~ TF + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy()


# Make bar plot of percentages
p_TF_bar <- bind_rows(list("maternal" = mat_TF_prop,
               "zygotic" = zyg_TF_prop),
          .id = "stage") |> 
  mutate(stage = factor(stage, levels = c("zygotic", "maternal"))) |> 
  filter(TF) |> 
  ggplot(aes(x = prop, 
           y = stage,
           fill = selection_type)) +
  geom_col(position = "dodge",
           color = "grey80",
           width = 0.8, 
           alpha = 0.85) +
  geom_text(aes(label = scales::percent(round(prop, digits = 3)),
                 x = prop - 0.0075),
             size = 3.25,
             position = position_dodge(width = 0.8),
             color = rep(c("grey90", "grey20", "grey20"), 2),
             show.legend = FALSE) +
  scale_x_continuous(position = "top",
                     labels = scales::percent,
                     expand = c(0, 0.0005)) +
  scale_fill_manual(values = c("directional" = colors_selection[1], 
                               "neutral evolution" = "grey80", 
                               "stabilizing" = colors_selection[2]),
                    breaks = c("stabilizing", "neutral evolution", "directional")) +
  labs(title = "Proportion of TFs in each selection class") +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 16),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_blank(),
        legend.position = "bottom",
        legend.box.spacing = unit(2, "pt"),
        legend.margin = margin(0, 0, 0, 0))

## Individual TFs -----

## Directional selection
zygotic |> 
  filter(!include_outliers) |> 
  mutate(TF = ifelse(gene_symbol %in% TFs, TRUE, FALSE)) |> 
  filter(TF) |> 
  filter(sig_dir)

# Stabilizing selection
genes2plot <- c("cad", "cas", "Lim1")

p_TFs_stab <- dat_norm |> 
  filter(stage == "zygotic") |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  filter(gene_symbol %in% genes2plot) |> 
  mutate(gene_symbol = factor(gene_symbol, levels = genes2plot)) |> 
  mutate(genotype = 
           factor(genotype, levels = c("St. Kitts", "F2", "Vermont"))) |>
  ggplot(aes(y = counts,
             x = genotype,
             fill = genotype),
         color = "grey80") +
  geom_boxplot(alpha = 0.75) +
  ggbeeswarm::geom_beeswarm(shape = 21,
                            size = 2,
                            cex = 4,
                            alpha = 0.75) +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)]) +
  scale_y_continuous(name = "Normalized counts") +
  scale_x_discrete(labels = c("St. Kitts", expression(F[2]),
                              "Vermont")) +
  labs(title = "Zygotic TFs under stabilizing selection") +
  theme_minimal(base_size = 14) +
  facet_wrap(~gene_symbol,
             scale = "free_y") +
  theme(legend.title = element_blank(),
        axis.title.x = element_blank(),
        strip.text = element_text(face = "italic", size = 14),
        legend.position = "none") 


genes2plot <- c("Paris", "fuss", "CG14860")

p_TFs_dir <- dat_norm |> 
  filter(stage == "zygotic") |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  filter(gene_symbol %in% genes2plot) |> 
  mutate(gene_symbol = factor(gene_symbol, levels = genes2plot)) |> 
  mutate(genotype = 
           factor(genotype, levels = c("St. Kitts", "F2", "Vermont"))) |>
  ggplot(aes(y = counts,
             x = genotype,
             fill = genotype),
         color = "grey80") +
  geom_boxplot(alpha = 0.75) +
  ggbeeswarm::geom_beeswarm(shape = 21,
                            size = 2,
                            cex = 4,
                            alpha = 0.75) +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)]) +
  scale_y_continuous(name = "Normalized counts") +
  scale_x_discrete(labels = c("St. Kitts", expression(F[2]),
                              "Vermont")) +
  labs(title = "Zygotic TFs under directional selection") +
  theme_minimal(base_size = 14) +
  facet_wrap(~gene_symbol,
             scale = "free_y") +
  theme(legend.title = element_blank(),
        axis.title.x = element_blank(),
        strip.text = element_text(face = "italic", size = 14),
        legend.position = "none") 

cowplot::plot_grid(
  p_TF_bar,
  p_TFs_stab,
  p_TFs_dir,
  label_size = 18,
  labels = c("A", "B", "C"),
  nrow = 3
)

ggsave(
  here::here("output/figs/final/tfs.pdf"),
  height = 9,
  width = 7,
  units = "in"
)

ggsave(
  here::here("output/figs/final/tfs.svg"),
  height = 9,
  width = 7,
  units = "in"
)



# Non-additivity ------

p_epi_sk_vt <- readRDS(here::here("output/figs/v_test/summary/fig_5a.rds"))


genes2plot <- c("otk2", "gd", "Bicra", "Ntf-2")

p_epi_genes <- dat_norm |> 
  filter(stage == "maternal") |> 
  filter(gene_symbol %in% genes2plot) |> 
  mutate(gene_symbol = factor(gene_symbol, levels = genes2plot)) |> 
  mutate(genotype = 
           factor(genotype, levels = c("St. Kitts", "F2", "Vermont"))) |>
  ggplot(aes(y = counts,
             x = genotype,
             fill = genotype),
         color = "grey80") +
  geom_boxplot(alpha = 0.75) +
  ggbeeswarm::geom_beeswarm(shape = 21,
                            size = 2,
                            cex = 4,
                            alpha = 0.75) +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)]) +
  scale_y_continuous(name = "Normalized counts") +
  scale_x_discrete(labels = c("St. Kitts", expression(F[2]),
                              "Vermont")) +
  theme_minimal(base_size = 14) +
  facet_wrap(~gene_symbol,
             scale = "free_y",
             nrow = 4) +
  theme(legend.title = element_blank(),
        axis.title.x = element_blank(),
        strip.text = element_text(face = "italic", size = 14),
        legend.position = "none") 

cowplot::plot_grid(
  p_epi_sk_vt,
  p_epi_genes,
  labels = c("A", "B"),
  rel_widths = c(2, 1.5),
  nrow = 1
)

ggsave(
  here::here("output/figs/final/epi_fig5.pdf"),
  height = 9,
  width = 7,
  units = "in"
)


ggsave(
  here::here("output/figs/final/epi_fig5.svg"),
  height = 9,
  width = 7,
  units = "in"
)

# Heat shock proteins ----------------------------------------------------------
hsps <- read_csv(here::here("data/raw/hsps_flybase.csv")) |> 
  mutate(HSP = TRUE)

## Bar plot -----
p_hsp_bar <- readRDS(here::here("output/figs/vignettes/hsps.rds"))

# Directional selection direction --- Higher in SK in 5 out of 6
maternal |> 
  full_join(hsps) |> 
  filter(HSP) |> 
  filter(selection_type != "neutral evolution") |> 
  mutate(par_lfc = ifelse(selection_type == "directional", 
                          log2(mean_sk/mean_vt), NA)) |> 
  select(gene_symbol, selection_type, par_lfc) |> 
  arrange(par_lfc)

## Maternal ----
genes2plot <- c("Hsp68", "ClpX", "Gp93")

hsp_mat <- dat_norm |> 
  filter(stage == "maternal") |> 
  filter(gene_symbol %in% genes2plot) |> 
  mutate(gene_symbol = factor(gene_symbol, levels = genes2plot)) |> 
  mutate(genotype = 
           factor(genotype, levels = c("St. Kitts", "F2", "Vermont"))) |>
  ggplot(aes(y = counts,
             x = genotype,
             fill = genotype),
         color = "grey80") +
  geom_boxplot(alpha = 0.75) +
  ggbeeswarm::geom_beeswarm(shape = 21,
                            size = 2,
                            cex = 4,
                            alpha = 0.75) +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)]) +
  scale_y_continuous(name = "Normalized counts") +
  scale_x_discrete(labels = c("St. Kitts", expression(F[2]),
                              "Vermont")) +
  labs(title = "Maternal HSPs under directional selection") +
  theme_minimal(base_size = 14) +
  facet_wrap(~gene_symbol,
             scales = "free_y") +
  theme(legend.title = element_blank(),
        axis.title.x = element_blank(),
        strip.text = element_text(face = "italic", size = 14),
        legend.position = "none") 


## Zygotic ----
genes2plot <- c("Hsp23", "Hsp70Ab", "Hsp70Bbb")

hsp_zyg <- dat_norm |> 
  filter(stage == "zygotic") |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  filter(gene_symbol %in% genes2plot) |> 
  mutate(gene_symbol = factor(gene_symbol, levels = genes2plot)) |> 
  mutate(genotype = 
           factor(genotype, levels = c("St. Kitts", "F2", "Vermont"))) |>
  ggplot(aes(y = counts,
             x = genotype,
             fill = genotype),
         color = "grey80") +
  geom_boxplot(alpha = 0.75) +
  ggbeeswarm::geom_beeswarm(shape = 21,
                            size = 2,
                            cex = 4,
                            alpha = 0.75) +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)]) +
  scale_y_continuous(name = "Normalized counts") +
  scale_x_discrete(labels = c("St. Kitts", expression(F[2]),
                              "Vermont")) +
  labs(title = "Zygotic HSPs under directional selection") +
  theme_minimal(base_size = 14) +
  facet_wrap(~gene_symbol,
             scales = "free_y") +
  theme(legend.title = element_blank(),
        axis.title.x = element_blank(),
        strip.text = element_text(face = "italic", size = 14),
        legend.position = "none") 

# Directional selection direction --- Higher in VT in 6 out of 7
zygotic |> 
  full_join(hsps) |> 
  filter(HSP) |> 
  filter(selection_type == "directional") |> 
  mutate(par_lfc = log2(mean_sk/mean_vt)) |> 
  select(gene_symbol, selection_type, par_lfc)


cowplot::plot_grid(
  p_hsp_bar,
  hsp_mat, 
  hsp_zyg,
  labels = c("A", "B", "C"),
  nrow = 3
)

ggsave(
  here::here("output/figs/final/hsp.pdf"),
  height = 9,
  width = 7,
  units = "in"
)
ggsave(
  here::here("output/figs/final/hsp.svg"),
  height = 9,
  width = 7,
  units = "in"
)

