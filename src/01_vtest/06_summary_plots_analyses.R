# ------------------------------------------------------------------------------
# Plotting v-test results
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Load data
dat_raw <- readRDS(here::here("data/processed/counts/dat_raw.rds"))
maternal <- readRDS(here::here("output/v_test/summary/maternal.rds")) |> 
  mutate(MDR = med_par_spread/med_f2_spread)
zygotic <- readRDS(here::here("output/v_test/summary/zygotic.rds")) |> 
  mutate(MDR = med_par_spread/med_f2_spread)
outlier_zygotic_samples <- readRDS(
  here::here("output/qc/outlier_zygotic_samples.rds")
)

# Plot colors
source(here::here("src/color_theme.R"))

# Read count histogram ---------------------------------------------------------
# Maternal
p_m <- dat_raw |> 
  filter(str_detect(sample, "M")) |> 
  filter(gene %in% maternal$gene) |> 
  group_by(gene) |> 
  summarize(total_counts = median(counts)) |> 
  ggplot(aes(x = total_counts)) +
  geom_histogram(fill = "grey80",
                 color = "grey20") +
  scale_x_continuous(transform = "log10",
                     breaks = c(1, 10, 100, 1000, 10000, 100000, 1000000),
                     labels = c("1", "10", "100", "1,000", "10k", "100k", "1M"),
                     name = "Median reads per maternal sample") +
  scale_y_continuous(limits = c(0, 1100),
                     name = "Number of genes",
                     breaks = c(0, 250, 500, 750, 1000)) +
  theme_minimal()

dat_raw |> 
  filter(str_detect(sample, "M")) |> 
  filter(gene %in% maternal$gene) |> 
  group_by(gene) |> 
  summarize(total_counts = median(counts)) |> 
  pull(total_counts) |> 
  median()

# Zygotic
p_z <- dat_raw |> 
  filter(str_detect(sample, "Z")) |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  filter(gene %in% zygotic$gene) |> 
  group_by(gene) |> 
  summarize(total_counts = median(counts)) |> 
  ggplot(aes(x = total_counts)) +
  geom_histogram(fill = "grey80",
                 color = "grey20") +
  scale_x_continuous(transform = "log10",
                     breaks = c(1, 10, 100, 1000, 10000, 100000, 1000000),
                     labels = c("1", "10", "100", "1,000", "10k", "100k", "1M"),
                     name = "Median reads per zygotic sample") +
  scale_y_continuous(limits = c(0, 1100),
                     name = "Number of genes",
                     breaks = c(0, 250, 500, 750, 1000)) +
  theme_minimal()

dat_raw |> 
  filter(str_detect(sample, "Z")) |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  filter(gene %in% zygotic$gene) |> 
  group_by(gene) |> 
  summarize(total_counts = median(counts)) |> 
  pull(total_counts) |> 
  median()

sf1_bottom <- cowplot::plot_grid(
  p_m,
  p_z,
  labels = c("E", "F"),
  nrow = 1
)

sf1 <- readRDS(here::here("output/figs/qc/sf1.rds"))

cowplot::plot_grid(
  sf1,
  sf1_bottom,
  rel_heights = c(3, 1),
  nrow = 2
)

ggsave(
  here::here("output/figs/v_test/summary/sf1.png"),
  height = 9.5,
  width = 7,
  units = "in"
)
ggsave(
  here::here("output/figs/v_test/summary/sf1.pdf"),
  height = 9.5,
  width = 7,
  units = "in"
)




# Correlation of selection maternal vs. zygotic scatterplot --------------------

# Join data together
mat_zyg_filt_dat <- maternal |> 
  full_join(zygotic |> 
              filter(!include_outliers),
            by = c("gene", "gene_symbol"),
            suffix = c(".mat", ".zyg")) |> 
  mutate(sig_stage = case_when(
    (sig_dir.mat & sig_dir.zyg) |
      (sig_stab.mat & sig_stab.zyg) ~ "maternal & zygotic",
    sig_dir.mat | sig_stab.mat ~ "maternal only",
    sig_dir.zyg | sig_stab.zyg ~ "zygotic only",
    .default = "n.s.")) |> 
  mutate(sig_stage = 
           factor(sig_stage, levels = c("n.s.", "maternal only",
                                        "zygotic only",
                                        "maternal & zygotic"))) |> 
  arrange(sig_stage)

dat_corr <- mat_zyg_filt_dat |> 
  filter(!is.na(MDR.mat),
         !is.na(MDR.zyg)) |> 
  select(MDR.mat, MDR.zyg)

cor.test(dat_corr$MDR.mat,
         dat_corr$MDR.zyg) |> 
  broom::tidy()

# Scatter plot
p_corr <- mat_zyg_filt_dat |>  
  ggplot(aes(x = MDR.mat,
             y = MDR.zyg)) +
  geom_hline(yintercept = 1,
             color = "grey20") +
  geom_vline(xintercept = 1,
             color = "grey20") +
  geom_point(aes(fill = sig_stage,
                 shape = sig_stage,
                 size = sig_stage),
             color = "grey70",
             alpha = 0.75) +
  scale_size_manual(values = c(1, 2, 2, 2)) +
  scale_shape_manual(values = c(21, 21, 21, 23)) +
  scale_fill_manual(values = c("grey80", colors_stage[1], 
                               colors_stage[2], "firebrick")) +
  scale_x_continuous(transform = "log2",
                     limits = c(1/30, 30),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Median dispersion ratio (MDR) — maternal") +
  scale_y_continuous(transform = "log2",
                     limits = c(1/30, 30),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Median dispersion ratio (MDR) — zygotic") +
  theme_minimal(base_size = 20) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE),
         shape = guide_legend(nrow = 2, byrow = TRUE),
         size = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(legend.title = element_blank(),
        legend.position = "top",
        legend.direction = "horizontal")

# Volcano type plot ------
maternal |> 
  ggplot() +
  geom_vline(xintercept = 1,
             color = "grey20") +
  geom_hline(yintercept = -log10(0.05),
             color = "grey20",
             linetype = 2) +
  geom_point(aes(y = -log10(padj),
                 x = MDR, 
                 fill = padj < 0.05),
             shape = 21,
             color = "grey50") +
  scale_y_continuous(name = expression(-log[10]*"(adj. p-value)")) +
  scale_x_continuous(transform = "log2",
                     limits = c(1/30, 30),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Median dispersion ratio (MDR)") +
  scale_fill_manual(values = c("grey80", "firebrick")) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "none")

zygotic |> 
  filter(!include_outliers) |> 
  ggplot() +
  geom_vline(xintercept = 1,
             color = "grey20") +
  geom_hline(yintercept = -log10(0.05),
             color = "grey20",
             linetype = 2) +
  geom_point(aes(y = -log10(padj),
                 x = MDR, 
                 fill = padj < 0.05),
             shape = 21,
             color = "grey50") +
  scale_y_continuous(name = expression(-log[10]*"(adj. p-value)")) +
  scale_x_continuous(transform = "log2",
                     limits = c(1/30, 30),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Median dispersion ratio (MDR)") +
  scale_fill_manual(values = c("grey80", "firebrick")) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "none")
  


# Venn diagrams ----------------------------------------------------------------

## Maternal vs. zygotic all genes ------------
grid::grid.newpage(); p_mat_zyg_venn <- VennDiagram::draw.pairwise.venn(
  area1 = nrow(maternal),
  area2 = nrow(zygotic |> filter(!include_outliers)),
  cross.area = length(
    base::intersect(maternal |> pull(gene_symbol), 
                    zygotic |> filter(!include_outliers) |> pull(gene_symbol))),
  category  = c("maternal", "zygotic"),
  fill = colors_stage,
  cat.col = colors_stage,
  fontfamily = rep("sans", 3),
  cat.fontfamily = rep("sans", 2),
  cat.fontface = rep("bold", 2),
  cat.pos = c(220, 135),
  alpha = c(0.5, 0.5),
  print.mode = c("raw", "percent"),
  margin = 0.025,
  ext.line.lty = "dashed"
)


## Venn diagram of sig stabilizing and directional selection genes -------------

### Stabilizing selection -----
grid::grid.newpage(); p_stab_venn <- VennDiagram::draw.pairwise.venn(
  area1 = maternal |> 
    filter(sig_stab) |>
    pull(gene) |> 
    length(),
  area2 = zygotic |> 
    filter(!include_outliers & sig_stab) |>
    pull(gene) |> 
    length(),
  cross.area = length(base::intersect(
    maternal |> 
      filter(sig_stab) |>
      pull(gene), 
    zygotic |> 
      filter(!include_outliers & sig_stab) |>
      pull(gene))),
  category  = c("maternal", "zygotic"),
  fill = c(colors_selection[2], colors_selection[2] |> 
             colorspace::desaturate(amount = 0.7)),
  cat.col = c(colors_selection[2], colors_selection[2] |> 
                colorspace::desaturate(amount = 0.7)),
  cat.pos = c(0, 0),
  fontfamily = rep("sans", 3),
  cat.fontfamily = rep("sans", 2),
  cat.fontface = rep("bold", 2),
  alpha = c(0.5, 0.5),
  print.mode = c("raw", "percent"),
  margin = 0,
  ext.line.lty = "dashed"
)

### Directional selection -----
grid::grid.newpage(); p_dir_venn <- VennDiagram::draw.pairwise.venn(
  area1 = maternal |> 
    filter(sig_dir) |>
    pull(gene) |> 
    length(),
  area2 = zygotic |> 
    filter(!include_outliers & sig_dir) |>
    pull(gene) |> 
    length(),
  cross.area = length(base::intersect(
    maternal |> 
      filter(sig_dir) |>
      pull(gene), 
    zygotic |> 
      filter(!include_outliers & sig_dir) |>
      pull(gene))),
  category  = c("maternal", "zygotic"),
  fill = c(colors_selection[1], colors_selection[1] |> 
             colorspace::desaturate(amount = 0.5)),
  cat.col = c(colors_selection[1], colors_selection[1] |> 
                colorspace::desaturate(amount = 0.5)),
  cat.pos = c(0, 0),
  fontfamily = rep("sans", 3),
  cat.fontfamily = rep("sans", 2),
  cat.fontface = rep("bold", 2),
  alpha = c(0.5, 0.5),
  print.mode = c("raw", "percent"),
  margin = 0,
  ext.line.lty = "dashed"
)

# Save the list of shared genes
base::intersect(
  maternal |> 
    filter(sig_dir) |>
    pull(gene_symbol), 
  zygotic |> 
    filter(!include_outliers & sig_dir) |>
    pull(gene_symbol)) |> 
  as_tibble() |> 
  write_tsv(here::here("output/go/shared_dir.txt"),
            col_names = FALSE)

p_stab_trim <- cowplot::ggdraw() +
  cowplot::draw_grob(p_stab_venn) +
  cowplot::draw_label(
    "Stabilizing selection",
    x = 0.5, y = 0.98,
    hjust = 0.5, vjust = 1,
    fontface = "bold",
    color = "grey20",
    size = 14
  ) +
  theme(plot.margin = margin(0,75,0,75, "pt"))

p_dir_trim <- cowplot::ggdraw() +
  cowplot::draw_grob(p_dir_venn) +
  cowplot::draw_label(
    "Directional selection",
    x = 0.5, y = 0.98,
    hjust = 0.5, vjust = 1,
    fontface = "bold",
    color = "grey20",
    size = 14
  ) +
  theme(plot.margin = margin(0,75,0,75, "pt"))

p_sig_venn <- cowplot::plot_grid(
  p_stab_trim,
  p_dir_trim,
  nrow = 2,
  labels = c("B", "C")
)

# Add all gene title and adjust plot to circle
p_mat_zyg_venn_title <- cowplot::ggdraw() +
  cowplot::draw_grob(p_mat_zyg_venn) +
  cowplot::draw_label(
    "All genes",
    x = 0.5, y = 0.98,
    hjust = 0.5, vjust = 1,
    fontface = "bold",
    color = "grey20",
    size = 14
  ) +
  theme(plot.margin = margin(0,0,0,0, "pt"))

# Put all venns together
fig1_colA <- cowplot::plot_grid(
  p_mat_zyg_venn_title,
  p_sig_venn,
  nrow = 2,
  labels = c("A", "")
)

ggsave(
  here::here("output/figs/v_test/summary/venns.pdf"),
  plot = fig1_colA,
  width = 5,
  height = 10,
  units = "in"
)

ggsave(
  here::here("output/figs/v_test/summary/venns.svg"),
  width = 5,
  height = 10,
  units = "in"
)

# Figure 1 ---------------------------------------------------------------------

## Tally number of genes under selection
mat_tally <- maternal |> 
  group_by(sig_dir, sig_stab) |> 
  tally() 

zyg_tally <- zygotic |>
  filter(!include_outliers) |> 
  group_by(sig_dir, sig_stab) |> 
  tally()

# Tally for chi-square test
mat_zyg_tally <- bind_rows(list(
  "maternal" = maternal |> 
    group_by(selection_type) |> 
    tally(),
  "zygotic" = zygotic |>
    filter(!include_outliers) |> 
    group_by(selection_type) |> 
    tally()),
  .id = "stage") 

## Fisher's exact test
set.seed(1); mat_zyg_tally %>%
  xtabs(n ~ stage + selection_type, data = .) |> 
  fisher.test(simulate.p.value = TRUE, B = 1000000) |> 
  broom::tidy()

mat_zyg_tally %>%
  xtabs(n ~ stage + selection_type, data = .) |> 
  vcd::assocstats()

# Stabilizing
mat_zyg_tally |> 
  filter(selection_type != "directional") %>%
  mutate(stage = factor(stage, levels = c("zygotic",
                                            "maternal"))) %>%
  xtabs(n ~ stage + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy()

# Directional
mat_zyg_tally %>%
  filter(selection_type != "stabilizing") |> 
  mutate(stage = factor(stage, levels = c("zygotic",
                                          "maternal"))) %>%
  mutate(selection_type = factor(selection_type,
                                 levels = c("neutral evolution",
                                            "directional"))) %>%
  xtabs(n ~ stage + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy() 


## Bar plot for number of genes under selection ----
p_sig_bars <- bind_rows(list("maternal" = mat_tally, 
                             "zygotic" = zyg_tally),
                        .id = "stage") |> 
  mutate(stage = factor(stage, levels = c("zygotic", "maternal"))) |> 
  filter(sig_stab | sig_dir) |> 
  mutate(selection_type = ifelse(
    sig_dir, "directional", "stabilizing")) |> 
  ggplot(aes(y = stage, 
             x = n, 
             fill = selection_type)) +
  geom_col(position = "dodge",
           color = "grey80",
           width = 0.8,
           alpha = 0.85) +
  geom_text(aes(label = scales::comma(n),
                 x = n - 25),
             size = 4.5,
             color = c("grey20", "grey95", "grey20", "grey95"),
             position = position_dodge(width = 0.8),
             show.legend = FALSE) +
  scale_x_continuous(position = "top",
                     expand = c(0, 0.0005)) +
  labs(title = "Number of genes under selection") +
  scale_fill_manual(values = c("directional" = colors_selection[1], 
                               "stabilizing" = colors_selection[2]),
                    breaks = c("stabilizing", "directional")) +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 16),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_blank(),
        legend.position = "bottom",
        legend.box.spacing = unit(2, "pt"),
        legend.margin = margin(0, 0, 0, 0))

## MDR or effect sizes ----
p_mdr_hist <- bind_rows(list("maternal" = maternal,
                             "zygotic" = zygotic |> filter(!include_outliers)),
                        .id = "stage") |> 
  mutate(selection_type = 
           factor(selection_type, levels = c("neutral evolution",
                                             "directional", 
                                             "stabilizing"))) |> 
  filter(selection_type != "neutral evolution") |> 
  ggplot(aes(x = MDR, 
             color = selection_type, 
             fill = selection_type)) +
  geom_histogram(color ="grey80",
                 alpha = 0.85) +
  theme_minimal(base_size = 14) +
  scale_y_continuous(name = "Number of genes") +
  scale_x_continuous(transform = "log2",
                     limits = c(1/30, 30),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Median dispersion ratio (MDR)") +
  scale_fill_manual(values = c(colors_selection)) +
  labs(title = "Distribution of selection effect sizes") +
  facet_wrap(~stage,
             nrow = 2) +
  theme(legend.position = "none",
        strip.text = element_text(size = 16))

## Parental-directional selection ----
p_dir_dentisty <- bind_rows(
    list("maternal" = maternal,
         "zygotic" = zygotic |> filter(!include_outliers)),
    .id = "stage") |> 
  mutate(par_l2FC = log2(mean_vt/mean_sk)) |>
  mutate(dir = case_when(selection_type == "directional" & par_l2FC > 0 ~ "higher in VT",
                         selection_type == "directional" & par_l2FC < 0 ~ "higher in SK",
                         selection_type == "stabilizing" ~ "stabilizing selection",
                         .default = "neutral evolution")) |>  
  mutate(dir = factor(dir, levels = c("stabilizing selection",
                                      "neutral evolution",
                                      "higher in SK",
                                      "higher in VT"))) |> 
  ggplot(aes(x = par_l2FC)) +
  geom_density(aes(fill = dir,
                   alpha = dir),
                 color = "grey99") +
  scale_x_continuous(limits = c(-1.2, 1.2),
                     name = expression("Parental log"[2]*"(fold-difference)")) +
  scale_y_continuous(name = "Density") +
  scale_fill_manual(values = c(colors_selection[2], "grey80",
                               colors_genotypes[1], colors_genotypes[2])) +
  scale_alpha_manual(values = c(0.75, 0.75, 0.85, 0.85)) +
  labs(title = "Effect of selection in parental genotypes") +
  theme_minimal(base_size = 14) +
  facet_wrap(~stage,
             nrow = 2,
             scales = "free_y") +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 16),
        legend.title = element_blank(),
        legend.box.spacing = unit(2, "pt"),
        legend.margin = margin(t = 5, b = 10, r = 0, l = 0)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE))


bind_rows(
  list("maternal" = maternal,
       "zygotic" = zygotic |> filter(!include_outliers)),
  .id = "stage") |> 
  mutate(par_l2FC = log2(mean_vt/mean_sk)) |>
  mutate(dir = case_when(selection_type == "directional" & par_l2FC > 0 ~ "higher in VT",
                         selection_type == "directional" & par_l2FC < 0 ~ "higher in SK",
                         selection_type == "stabilizing" ~ "stabilizing selection",
                         .default = "neutral evolution")) |> 
  filter(selection_type == "directional") |> 
  group_by(stage, dir) |> 
  tally() |> 
  group_by(stage) |> 
  mutate(prop = n/sum(n))


## Stage-unique genes enriched ----

mat_unique <- maternal |> 
  pull(gene_symbol) |> 
  setdiff(zygotic |> 
            filter(!include_outliers) |> 
            pull(gene_symbol))

mat_uni_tab <- maternal |> 
  mutate(unique = gene_symbol %in% mat_unique) |> 
  group_by(selection_type, unique) |> 
  tally() |> 
  group_by(selection_type) |>
  mutate(prop = n / sum(n)) |> 
  arrange(selection_type, unique)

set.seed(1); mat_uni_tab %>%
  xtabs(n ~ unique + selection_type, data = .) |> 
  fisher.test(simulate.p.value = TRUE, B = 1000000) |> 
  broom::tidy()

mat_uni_tab %>%
  xtabs(n ~ unique + selection_type, data = .) |> 
  vcd::assocstats()


zyg_unique <- zygotic |> 
  filter(!include_outliers) |> 
  pull(gene_symbol) |> 
  setdiff(maternal |> 
            pull(gene_symbol))


zyg_uni_tab <- zygotic |> 
  filter(!include_outliers) |> 
  mutate(unique = gene_symbol %in% zyg_unique) |> 
  group_by(selection_type, unique) |> 
  tally() |> 
  group_by(selection_type) |>
  mutate(prop = n / sum(n)) |> 
  arrange(selection_type, unique)

set.seed(1); zyg_uni_tab %>%
  xtabs(n ~ unique + selection_type, data = .) |> 
  fisher.test(simulate.p.value = TRUE, B = 1000000) |> 
  broom::tidy()

zyg_uni_tab %>%
  xtabs(n ~ unique + selection_type, data = .) |> 
  vcd::assocstats()


# Stabilizing
zyg_uni_tab |> 
  filter(selection_type != "directional") %>%
  xtabs(n ~ unique + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy() # p = 1.41e-11

# Directional
zyg_uni_tab %>%
  filter(selection_type != "stabilizing") |> 
  mutate(selection_type = factor(selection_type,
                                 levels = c("neutral evolution",
                                            "directional"))) %>%
  xtabs(n ~ unique + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy() # p = 0.000383 



p_uni_bars <- bind_rows(list("maternal" = mat_uni_tab,
                             "zygotic" = zyg_uni_tab),
                        .id = "stage") |>
  mutate(stage = factor(stage, levels = c("maternal", "zygotic")),
         selection_type = factor(selection_type,
                                 levels = c("directional", "neutral evolution", "stabilizing")),
         unique = factor(unique,
                         levels = c(FALSE, TRUE),
                         labels = c("shared", "stage-specific")),
         fill_var = factor(case_when(
           unique == "stage-specific" & stage == "maternal" ~ "maternal-specific",
           unique == "stage-specific" & stage == "zygotic" ~ "zygotic-specific",
           TRUE ~ "shared"),
           levels = c("maternal-specific", "zygotic-specific", "shared"))) |>
  group_by(stage, selection_type) |>
  mutate(prop_normalized = n / sum(n)) |>
  ungroup() |>
  ggplot(aes(x = n,
             y = selection_type,
             fill = fct_rev(fill_var))) +
  geom_col(position = position_fill(),
           color = "grey80",
           width = 0.9,
           alpha = 0.85) +
  geom_text(aes(label = scales::percent(prop_normalized, accuracy = 0.1)),
            position = position_fill(vjust = 0.5),
            size = 3.75,
            color = "grey20",
            show.legend = FALSE) +
  scale_x_continuous(position = "top",
                     labels = scales::percent) +
  scale_fill_manual(values = c("maternal-specific" = colors_stage[1] |> colorspace::desaturate(0.25),
                               "zygotic-specific" = colors_stage[2] |> colorspace::desaturate(0.25),
                               "shared" = "grey95"),
                    breaks = c("maternal-specific", "zygotic-specific", "shared"),
                    labels = c("maternal-specific", "zygotic-specific", "shared")) +
  facet_wrap(~ stage, ncol = 1) +
  labs(title = "Stage-specificity of genes in each selection class") +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 12),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_blank(),
        legend.position = "bottom",
        legend.box.spacing = unit(2, "pt"),
        legend.margin = margin(0, 0, 0, 0))

# p_uni_bars <- bind_rows(list("maternal" = mat_uni_tab,
#                              "zygotic" = zyg_uni_tab),
#                         .id = "stage") |> 
#   mutate(stage = factor(stage, levels = c("zygotic", "maternal"))) |> 
#   filter(unique) |> 
#   ggplot(aes(x = prop, 
#              y = stage,
#              fill = selection_type)) +
#   geom_col(position = "dodge",
#            color = "grey80",
#            width = 0.8,
#            alpha = 0.85) +
#   geom_text(aes(label = scales::percent(round(prop, digits = 3)),
#                  x = prop - 0.035),
#              size = 3.75,
#              position = position_dodge(width = 0.8),
#              color = rep(c("grey90", "grey20", "grey20"), 2),
#              show.legend = FALSE) +
#   scale_x_continuous(position = "top",
#                      labels = scales::percent,
#                      expand = c(0, 0.0005)) +
#   scale_fill_manual(values = c("directional" = colors_selection[1], 
#                                "neutral evolution" = "grey80", 
#                                "stabilizing" = colors_selection[2]),
#                     breaks = c("stabilizing", "neutral evolution", "directional")) +
#   labs(title = "Proportion of stage-specific genes\nin each selection class") +
#   theme_minimal(base_size = 14) +
#   theme(axis.text.y = element_text(size = 16),
#         axis.title.y = element_blank(),
#         axis.title.x = element_blank(),
#         legend.title = element_blank(),
#         legend.position = "bottom",
#         legend.box.spacing = unit(2, "pt"),
#         legend.margin = margin(0, 0, 0, 0))


# Compile fig. 1
p_lcol <- cowplot::plot_grid(
  p_sig_bars,
  p_mdr_hist,
  rel_heights = c(0.5, 1),
  labels = c("A", "C"),
  label_size = 18,
  nrow = 2
)

p_rcol <- cowplot::plot_grid(
  p_uni_bars,
  p_dir_dentisty,
  rel_heights = c(0.65, 1),
  labels = c("B", "D"),
  label_size = 18,
  nrow = 2
)


cowplot::plot_grid(
  p_lcol,
  p_rcol,
  nrow = 1
)


ggsave(
  here::here("output/figs/final/figure_1_new.pdf"),
  width = 10,
  height = 9,
  units = "in"
)
ggsave(
  here::here("output/figs/final/figure_1_new.svg"),
  width = 10,
  height = 9,
  units = "in"
)

# Epistasis --------------------------------------------------------------------

## Supplementary figure -----

### Maternal ----
p_m <- maternal |>
  #filter(sig_dir | sig_stab) |> 
  ggplot(aes(x = t.epi,
             y = -log10(padj.epi),
             fill = padj.epi < 0.05,
             label = gene_symbol)) +
  geom_vline(xintercept = 0,
             color = "grey20") +
  geom_hline(yintercept = -log10(0.05),
             color = "grey20",
             linetype = 2) +
  geom_point(shape = 21,
             color = "grey50") +
  # ggrepel::geom_label_repel(data = maternal |>
  #                             filter(sig_dir | sig_stab) |> 
  #                             filter(padj.epi > 0) |>
  #                             slice_min(padj.epi, n = 4),
  #                           alpha = 0.75) +
  labs(title = "Maternal expression") + 
  scale_x_continuous(breaks = c(-15, -10, -5, 0, 5, 10, 15),
                     limits = c(-16, 16),
                     name = "Non-additivity t-value") +
  scale_y_continuous(limits = c(0, 2.2),
                     name = expression("-log"[10]*"(adj. p-value)")) +
  scale_fill_manual(values = c("grey80", "firebrick")) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "none")

### Zygotic ----
p_z <- zygotic |> 
  filter(!include_outliers) |> 
  #filter(sig_dir | sig_stab) |> 
  ggplot(aes(x = t.epi,
           y = -log10(padj.epi),
           fill = padj.epi < 0.05,
           label = gene_symbol)) +
  geom_vline(xintercept = 0,
             color = "grey20") +
  geom_hline(yintercept = -log10(0.05),
             color = "grey20",
             linetype = 2) +
  geom_point(shape = 21,
             color = "grey50") +
  labs(title = "Zygotic expression") +
  scale_x_continuous(breaks = c(-15, -10, -5, 0, 5, 10, 15),
                     limits = c(-16, 16),
                     name = "Non-additivity t-value") +
  scale_y_continuous(limits = c(0, 2.2),
                     name = expression("-log"[10]*"(adj. p-value)")) +
  scale_fill_manual(values = c("grey80", "firebrick")) +
  theme_minimal(base_size = 16) +
  theme(legend.position = "none")


# Combine
cowplot::plot_grid(
  p_m,
  p_z,
  nrow = 2,
  labels = c("A", "B"),
  label_size = 18
)

# Save plot
ggsave(
  here::here("output/figs/v_test/summary/epistasis_volcano_sf.pdf"),
  width = 5,
  height = 8,
  units = "in"
)


## Epistasis main figure ---------------------
mat_epi_tab <- maternal |> 
  mutate(epi = padj.epi < 0.05) |> 
  group_by(selection_type, epi) |> 
  tally() %>% 
  group_by(selection_type) |>
  mutate(prop = n / sum(n))

mat_epi_tab %>% 
  xtabs(n ~ epi + selection_type, data = .) |> 
  fisher.test(simulate.p.value = TRUE, B = 1000000) |> 
  broom::tidy()

mat_epi_tab %>%
  xtabs(n ~ epi + selection_type, data = .) |> 
  vcd::assocstats()


# Stabilizing
mat_epi_tab |> 
  filter(selection_type != "directional") %>%
  xtabs(n ~ epi + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy()

# Directional
mat_epi_tab %>%
  filter(selection_type != "stabilizing") |> 
  mutate(selection_type = factor(selection_type,
                                 levels = c("neutral evolution",
                                            "directional"))) %>%
  xtabs(n ~ epi + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy()

# Bar plot for number of genes under selection
p_sig_bars <- mat_epi_tab |> 
  filter(epi) |> 
  ggplot(aes(y = selection_type, 
             x = prop, 
             fill = selection_type)) +
  geom_col(position = "dodge",
           color = "grey80",
           width = 0.8,
           alpha = 0.75) +
  geom_text(aes(label = scales::percent(round(prop, digits = 3)),
                 x = prop - 0.0075),
             size = 4.5,
             color = c("grey90", "grey20", "grey20"),
             position = position_dodge(width = 0.8),
             show.legend = FALSE) +
  scale_x_continuous(name = "Percent of maternal genes with non-additive genetic effects",
                     position = "top",
                     expand = c(0, 0.0005),
                     labels = scales::percent) +
  scale_fill_manual(values = c(colors_selection[1], "grey80", colors_selection[2])) +
  theme_minimal(base_size = 16) +
  theme(axis.title.y = element_blank(),
        legend.title = element_blank(),
        legend.position = "none") 


p_epi_hist <- maternal |>
  filter(sig_dir | sig_stab) |> 
  filter(padj.epi < 0.05) |> 
  ggplot()  +
  geom_vline(xintercept = 0,
             color = "grey20") +
  geom_histogram(aes(x = t.epi,
                     fill = selection_type),
                 color = "grey80") +
  theme_minimal(base_size = 16) +
  scale_y_continuous(name = "Number of genes") +
  scale_x_continuous(name = "Non-additivity t-statistic",
                     limits = c(-17, 17),
                     breaks = c(-15, -10, -5, 0, 5, 10, 15)) +
  scale_fill_manual(values = c(colors_selection)) +
  theme(legend.position = "none",
        axis.title.y = element_text(margin = margin(r = -25)),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        strip.background = element_rect(color = "grey95", fill = "grey95"))


maternal |> 
  filter(padj.epi < 0.05) |> 
  #group_by(t.epi < 0) |> 
  tally()

maternal |> 
  filter(sig_dir | sig_stab, padj.epi < 0.05) |> 
  group_by(t.epi < 0, selection_type) |> 
  tally()

p_epi_scatter <- ggplot()  +
  geom_hline(yintercept = 1,
             color = "grey20") +
  geom_vline(xintercept = 0,
             color = "grey20") +
  geom_point(data = maternal |>
               filter(!sig_dir | !sig_stab) |>
               filter(padj.epi > 0.05),
             aes(y = MDR, 
                 x = t.epi),
             fill = "grey90",
             stroke = 0,
             alpha = 0.5,
             shape = 21,
             size = 2) +
  geom_point(data = maternal |>
               filter(!sig_dir | !sig_stab) |>
               filter(padj.epi < 0.05),
             aes(y = MDR, 
                 x = t.epi),
             fill = "grey20",
             color = "grey80",
             alpha = 0.25,
             shape = 21,
             size = 2) +
  geom_point(data = maternal |>
               filter(sig_dir | sig_stab) |>
               filter(padj.epi < 0.05),
             aes(y = MDR, 
                 x = t.epi,
                 fill = selection_type),
             color = "grey40",
             alpha = 0.75,
             shape = 21,
             size = 3) +
  theme_minimal(base_size = 16) +
  scale_x_continuous(name = "Non-additivity t-statistic",
                     limits = c(-17, 17),
                     breaks = c(-15, -10, -5, 0, 5, 10, 15)) +
  scale_y_continuous(transform = "log2",
                     limits = c(1/30, 30),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Median dispersion ratio (MDR)") +
  scale_fill_manual(values = c(colors_selection)) +
  theme(legend.position = "none",
        strip.text = element_text(face = "bold", size = 12),
        strip.background = element_rect(color = "grey95", fill = "grey95"))
  
p_epi_BC <- cowplot::plot_grid(
  p_epi_hist,
  p_epi_scatter,
  align = "v",
  labels = c("B", ""),
  label_size = 18,
  rel_heights = c(1, 3.5),
  nrow = 2
)

cowplot::plot_grid(
  p_sig_bars,
  p_epi_BC,
  labels = c("A", ""),
  nrow = 2,
  label_size = 18,
  rel_heights = c(1, 3)
)



ggsave(
  here::here("output/figs/v_test/summary/epistasis.pdf"),
  height = 9,
  width = 8,
  units = "in"
)
ggsave(
  here::here("output/figs/v_test/summary/epistasis.svg"),
  height = 9,
  width = 8,
  units = "in"
)


# Directional selection epistasis in maternal ----------------------------------

epi_close <- maternal |> 
  filter(padj.epi < 0.05) |>
  mutate(
    diff_sk = abs(mean_f2 - mean_sk),
    diff_vt = abs(mean_f2 - mean_vt),
    closer_to = case_when(                 
      diff_sk < diff_vt ~ "SK",
      diff_vt < diff_sk ~ "VT",
      TRUE ~ "equal"))

epi_close |> 
  filter(selection_type == "directional") |> 
  count(closer_to)

p_epi_sk_vt <- epi_close |> 
  filter(selection_type == "directional") |> 
  mutate(pos = 2*((mean_f2 - mean_sk) / (mean_vt - mean_sk)) - 1) |> 
  mutate(gene_symbol = fct_reorder(gene_symbol, pos)) |> 
  ggplot(aes(y = gene_symbol, 
             x = pos)) +
  geom_vline(xintercept = -1,
             color = colors_genotypes[1],
             linetype = 2,
             size = 1.2) +
  geom_vline(xintercept = 1,
             color = colors_genotypes[2],
             linetype = 2,
             size = 1.2,
             alpha = 0.75) +
  geom_vline(xintercept = 0,
             color = "grey20") +
  geom_segment(aes(xend = 0,
                   yend = gene_symbol),
               color = colors_genotypes[3]) +
  geom_point(aes(fill = closer_to),
             size = 3,
             color = "grey20",
             shape = 21,
             alpha = 0.75) +
  scale_x_continuous(name = expression("Parental bias in F"[2]*" segregant mean"),
                     breaks = c(-1, 0, 1),
                     limits = c(-2, 2),
                     position = "top",
                     labels = c(expression(bar(F[2]) == bar(SK)),
                                "midparent",
                                expression(bar(F[2]) == bar(VT)))) +
  scale_fill_manual(values = c(colors_genotypes[1], colors_genotypes[2])) +
  theme_minimal(base_size = 16) +
  theme(axis.text.y = element_text(size = 8, face = "italic"),
        axis.text.x = element_text(size = 10),
        axis.title.y = element_blank(),
        axis.title.x = element_text(size = 14),
        panel.grid.major.y = element_line(linewidth = 0.2),
        legend.position = "none")

saveRDS(p_epi_sk_vt, here::here("output/figs/v_test/summary/fig_5a.rds"))

# Outlier vs. remove outliers --------------------------------------------------
grid::grid.newpage(); p_all_gene_venn_out <- VennDiagram::draw.pairwise.venn(
  area1 = zygotic |>
    filter(include_outliers) |> 
    pull(gene) |> 
    length(),
  area2 = zygotic |> 
    filter(!include_outliers) |>
    pull(gene) |> 
    length(),
  cross.area = length(base::intersect(
    zygotic |> 
      filter(include_outliers) |>
      pull(gene), 
    zygotic |> 
      filter(!include_outliers) |>
      pull(gene))),
  category  = c("All samples included", "Anomalous samples removed"),
  fill = c("grey80", "grey50"),
  cat.col = c("grey80", "grey50"),
  cat.pos = c(0, 0),
  fontfamily = rep("sans", 3),
  cat.fontfamily = rep("sans", 2),
  cat.fontface = rep("bold", 2),
  alpha = c(0.5, 0.5),
  print.mode = c("raw", "percent"),
  margin = 0,
  ext.line.lty = "dashed"
)


grid::grid.newpage(); p_stab_venn_out <- VennDiagram::draw.pairwise.venn(
  area1 = zygotic |>
    filter(include_outliers) |> 
    filter(sig_stab) |>
    pull(gene) |> 
    length(),
  area2 = zygotic |> 
    filter(!include_outliers) |>
    filter(sig_stab) |> 
    pull(gene) |> 
    length(),
  cross.area = length(base::intersect(
    zygotic |> 
      filter(include_outliers & sig_stab) |>
      pull(gene), 
    zygotic |> 
      filter(!include_outliers & sig_stab) |>
      pull(gene))),
  category  = c("All samples included", "Anomalous samples removed"),
  fill = c(colors_selection[2], colors_selection[2] |> 
             colorspace::desaturate(amount = 0.5)),
  cat.col = c(colors_selection[2], colors_selection[2] |> 
                colorspace::desaturate(amount = 0.5)),
  cat.pos = c(0, 0),
  fontfamily = rep("sans", 3),
  cat.fontfamily = rep("sans", 2),
  cat.fontface = rep("bold", 2),
  alpha = c(0.5, 0.5),
  print.mode = c("raw", "percent"),
  margin = 0,
  ext.line.lty = "dashed"
)


grid::grid.newpage(); p_dir_venn_out <- VennDiagram::draw.pairwise.venn(
  area1 = zygotic |>
    filter(include_outliers) |> 
    filter(sig_dir) |>
    pull(gene) |> 
    length(),
  area2 = zygotic |> 
    filter(!include_outliers) |>
    filter(sig_dir) |> 
    pull(gene) |> 
    length(),
  cross.area = length(base::intersect(
    zygotic |> 
      filter(include_outliers & sig_dir) |>
      pull(gene), 
    zygotic |> 
      filter(!include_outliers & sig_dir) |>
      pull(gene))),
  category  = c("All samples included", "Anomalous samples removed"),
  fill = c(colors_selection[1], colors_selection[1] |> 
             colorspace::desaturate(amount = 0.5)),
  cat.col = c(colors_selection[1], colors_selection[1] |> 
                colorspace::desaturate(amount = 0.5)),
  cat.pos = c(0, 0),
  fontfamily = rep("sans", 3),
  cat.fontfamily = rep("sans", 2),
  cat.fontface = rep("bold", 2),
  alpha = c(0.5, 0.5),
  print.mode = c("raw", "percent"),
  margin = 0,
  ext.line.lty = "dashed"
)

# Correlation with and without outliers in zygotics
zyg_corr_dat <- zygotic |>
  select(include_outliers, gene_symbol, MDR, sig_dir, sig_stab) |>
  pivot_wider(id_cols = gene_symbol, values_from = MDR, names_from = include_outliers) |>
  rename("MDR.all" = "TRUE",
         "MDR.filt" = "FALSE") |>
  left_join(zygotic |> 
              filter(!include_outliers) |> 
              select(gene_symbol, sig_dir, sig_stab),
            by = "gene_symbol") |> 
  mutate(sig = ifelse(sig_dir | sig_stab, TRUE, FALSE)) |> 
  arrange(sig)

zygotic |> 
  group_by(include_outliers) |> 
  tally()

zygotic |> 
  filter(include_outliers, sig_dir | sig_stab) |>
  anti_join(zygotic |>
              filter(!include_outliers),
            by = "gene") |> 
  group_by(selection_type) |> 
  tally()

zygotic |> 
  filter(!include_outliers, sig_dir | sig_stab) |>
  anti_join(zygotic |>
              filter(include_outliers),
            by = "gene") |> 
  group_by(selection_type) |> 
  tally()




p_zyg_corr_out <- zyg_corr_dat |> 
  ggplot(aes(x = MDR.all,
             y = MDR.filt)) +
  geom_hline(yintercept = 1,
             color = "grey20") +
  geom_vline(xintercept = 1,
             color = "grey20") +
  geom_point(aes(fill = sig,
                 size = sig),
             shape = 21,
             alpha = 0.75,
             color = "grey50") +
  stat_smooth(data = zyg_corr_dat |> 
                filter(sig),
              method = "lm",
              se = FALSE,
              color = "firebrick",
              fullrange = TRUE,
              linetype = 2) +
  ggpubr::stat_cor(data = zyg_corr_dat |> 
                     filter(sig),
                   aes(label = ..rr.label..),
                   geom = "label",
                   color = "firebrick",
                   method = "pearson",
                   label.x.npc = "left",
                   label.y.npc = "bottom") +
  scale_fill_manual(values = c("firebrick", "grey80"),
                    labels = c("both", "not sig.")) +
  scale_x_continuous(transform = "log2",
                     limits = c(1/30, 30),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Median dispersion ratio (MDR)\nall samples") +
  scale_y_continuous(transform = "log2",
                     limits = c(1/30, 30),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Median dispersion ratio (MDR)\noutliers removed") +
  scale_fill_manual(values = c("grey80", "firebrick")) +
  scale_size_manual(values = c(2, 3)) +
  theme_minimal(base_size = 16) +
  coord_cartesian(clip = "off") +
  theme(legend.position = "none",
        legend.title = element_blank())


cowplot::plot_grid(
  p_stab_venn_out,
  p_dir_venn_out,
  p_zyg_corr_out,
  nrow = 3,
  rel_heights = c(1,1,2)
)

ggsave(
  here::here("output/figs/qc/sf_zyg_outliers.svg"),
  height = 8,
  width = 4,
  units = "in"
)
ggsave(
  here::here("output/figs/qc/sf_zyg_outliers.png"),
  height = 8,
  width = 4,
  units = "in"
)
ggsave(
  here::here("output/figs/qc/sf_zyg_outliers.svg"),
  height = 8,
  width = 4,
  units = "in"
)
  

