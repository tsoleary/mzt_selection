# ------------------------------------------------------------------------------
# Plotting v-test results
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Load data
maternal <- readRDS(here::here("output/v_test/summary/maternal.rds")) |> 
  mutate(sig_dir_h2 = case_when(adj_p_dir_h2_1 < 0.05 & adj_p_dir_h2_est < 0.05 ~ "both",
                                adj_p_dir_h2_1 < 0.05 ~ "h2_1 only",
                                adj_p_dir_h2_est < 0.05 ~ "h2_est only",
                                .default = NA))
zygotic <- readRDS(here::here("output/v_test/summary/zygotic.rds")) |> 
  mutate(include_outliers = case_when(include_outliers ~ "Outliers included",
                                      .default = "Outliers removed")) |> 
  mutate(sig_dir_h2 = case_when(adj_p_dir_h2_1 < 0.05 & adj_p_dir_h2_est < 0.05 ~ "both",
                                adj_p_dir_h2_1 < 0.05 ~ "h2_1 only",
                                adj_p_dir_h2_est < 0.05 ~ "h2_est only",
                                .default = NA))

zygotic |> 
  group_by(include_outliers, sig_dir_h2) |> 
  tally() |> 
  filter(! is.na(sig_dir_h2))

maternal |> 
  group_by(sig_dir_h2) |> 
  tally()

# Venn diagrams ----------------------

## Maternal vs. zygotic all genes ------------
grid::grid.newpage(); VennDiagram::draw.pairwise.venn(
  area1 = length(genes_maternal),
  area2 = length(genes_zygotic),
  cross.area = length(base::intersect(genes_maternal, genes_zygotic)),
  category  = c("maternal", "zygotic"),
  fill = c("#1f78b4", "#33a02c"),
  cat.col = c("#1f78b4", "#33a02c"),
  fontfamily = rep("sans", 3),
  cat.fontfamily = rep("sans", 2),
  cat.fontface = rep("bold", 2),
  alpha = c(0.5, 0.5),
  print.mode = c("raw", "percent"),
  margin = 0.025,
  ext.line.lty = "dashed"
)

mat_zyg_vd <- cowplot::ggdraw() + 
  cowplot::draw_grob(grid::grid.grab())

## Outlier's removed h2_1 vs H2_est -----
grid::grid.newpage(); VennDiagram::draw.pairwise.venn(
  area1 = zygotic |> 
    filter(include_outliers == "Outliers removed",
           adj_p_dir_h2_1 < 0.05) |>
    pull(gene) |> 
    length(),
  area2 = zygotic |> 
    filter(include_outliers == "Outliers removed",
           adj_p_dir_h2_est < 0.05) |>
    pull(gene) |> 
    length(),
  cross.area = length(base::intersect(
    zygotic |> 
      filter(include_outliers == "Outliers removed",
             adj_p_dir_h2_1 < 0.05) |>
      pull(gene), 
    zygotic |> 
      filter(include_outliers == "Outliers removed",
             adj_p_dir_h2_est < 0.05) |>
      pull(gene))),
  category  = c(expression("H"^2*"= 1"), expression("H"^2*"= est.")),
  fill = c("#1f78b4", "#33a02c"),
  cat.col = c("#1f78b4", "#33a02c"),
  fontfamily = rep("sans", 3),
  cat.fontfamily = rep("sans", 2),
  cat.fontface = rep("bold", 2),
  alpha = c(0.5, 0.5),
  print.mode = c("raw", "percent"),
  margin = 0.025,
  ext.line.lty = "dashed"
)

zyg_h2_comp_vd <- cowplot::ggdraw() + 
  cowplot::draw_grob(grid::grid.grab())

## Maternal h2_1 vs. h2_est
grid::grid.newpage(); VennDiagram::draw.pairwise.venn(
  area1 = maternal |> 
    filter(adj_p_dir_h2_1 < 0.05) |>
    pull(gene) |> 
    length(),
  area2 = maternal |> 
    filter(adj_p_dir_h2_est < 0.05) |>
    pull(gene) |> 
    length(),
  cross.area = length(base::intersect(
    maternal |> 
      filter(adj_p_dir_h2_1 < 0.05) |>
      pull(gene), 
    maternal |> 
      filter(adj_p_dir_h2_est < 0.05) |>
      pull(gene))),
  category  = c(expression("H"^2*"= 1"), expression("H"^2*"= est.")),
  fill = c("#1f78b4", "#33a02c"),
  cat.col = c("#1f78b4", "#33a02c"),
  fontfamily = rep("sans", 3),
  cat.fontfamily = rep("sans", 2),
  cat.fontface = rep("bold", 2),
  cat.pos = c(180, 115),
  alpha = c(0.5, 0.5),
  print.mode = c("raw", "percent"),
  margin = 0.025,
  ext.line.lty = "dashed"
)

mat_h2_comp_vd <- cowplot::ggdraw() + 
  cowplot::draw_grob(grid::grid.grab())

grid::grid.newpage(); VennDiagram::draw.pairwise.venn(
  area1 = zygotic |> 
    filter(include_outliers == "Outliers included",
           adj_p_dir_h2_est < 0.05) |>
    pull(gene) |> 
    length(),
  area2 = zygotic |> 
    filter(include_outliers == "Outliers removed",
           adj_p_dir_h2_est < 0.05) |>
    pull(gene) |> 
    length(),
  cross.area = length(base::intersect(
    zygotic |> 
      filter(include_outliers == "Outliers included",
             adj_p_dir_h2_est < 0.05) |>
      pull(gene), 
    zygotic |> 
      filter(include_outliers == "Outliers removed",
             adj_p_dir_h2_est < 0.05) |>
      pull(gene))),
  category  = c("Outliers included", "Outliers removed"),
  fill = c("grey90", "grey60"),
  cat.col = c("grey60", "grey60"),
  cat.pos = c(0, 0),
  fontfamily = rep("sans", 3),
  cat.fontfamily = rep("sans", 2),
  cat.fontface = rep("bold", 2),
  alpha = c(0.5, 0.5),
  print.mode = c("raw", "percent"),
  margin = 0.025,
  ext.line.lty = "dashed"
)

zyg_outliers_comp_h2_est <- cowplot::ggdraw() + 
  cowplot::draw_grob(grid::grid.grab())

grid::grid.newpage(); VennDiagram::draw.pairwise.venn(
  area1 = zygotic |> 
    filter(include_outliers == "Outliers included",
           adj_p_dir_h2_1 < 0.05) |>
    pull(gene) |> 
    length(),
  area2 = zygotic |> 
    filter(include_outliers == "Outliers removed",
           adj_p_dir_h2_1 < 0.05) |>
    pull(gene) |> 
    length(),
  cross.area = length(base::intersect(
    zygotic |> 
      filter(include_outliers == "Outliers included",
             adj_p_dir_h2_1 < 0.05) |>
      pull(gene), 
    zygotic |> 
      filter(include_outliers == "Outliers removed",
             adj_p_dir_h2_1 < 0.05) |>
      pull(gene))),
  category  = c("Outliers included", "Outliers removed"),
  fill = c("grey90", "grey60"),
  cat.col = c("grey60", "grey60"),
  cat.pos = c(0, 0),
  fontfamily = rep("sans", 3),
  cat.fontfamily = rep("sans", 2),
  cat.fontface = rep("bold", 2),
  alpha = c(0.5, 0.5),
  print.mode = c("raw", "percent"),
  margin = 0.025,
  ext.line.lty = "dashed"
)

zyg_outliers_comp_h2_est <- cowplot::ggdraw() + 
  cowplot::draw_grob(grid::grid.grab())

# Histogram of Heritability ----------------------------------------------------

# Heritability stats
maternal |> 
  group_by(heritability.h2_est == 0) |> 
  tally()

maternal |> 
  filter(heritability.h2_est != 0) |> 
  summarise(median(heritability.h2_est))
zygotic |> 
  group_by(include_outliers, 
           heritability.h2_est == 0) |> 
  tally()

zygotic |> 
  group_by(include_outliers) |> 
  filter(heritability.h2_est != 0) |> 
  summarise(median(heritability.h2_est))


### Maternal ----
p_m <- maternal |> 
  ggplot(aes(x = heritability.h2_est)) +
  geom_histogram(color = "grey50",
                 fill = "grey90") +
  labs(x = "Broad-sense heritability (H²)",
       y = "Number of genes",
       title = "Maternal expression") +
  theme_bw() +
  ggforce::facet_zoom(ylim = c(0, 200),
                      zoom.size = 1.5)

## Zygotic ----
# All
p_z_a <- zygotic |> 
  filter(include_outliers == "Outliers included") |> 
  ggplot(aes(x = heritability.h2_est)) +
  geom_histogram(color = "grey50",
                 fill = "grey90") +
  labs(x = "Broad-sense heritability (H²)",
       y = "Number of genes",
       title = "Zygotic expression (all samples)") +
  theme_bw() +
  ggforce::facet_zoom(ylim = c(0, 200),
                      zoom.size = 1.5)

# Outliers removed
p_z_f <- zygotic |> 
  filter(include_outliers == "Outliers removed") |> 
  ggplot(aes(x = heritability.h2_est)) +
  geom_histogram(color = "grey50",
                 fill = "grey90") +
  labs(x = "Broad-sense heritability (H²)",
       y = "Number of genes",
       title = "Zygotic expression (anomalous samples removed)") +
  theme_bw() +
  ggforce::facet_zoom(ylim = c(0, 200),
                      zoom.size = 1.5)

# Combine
cowplot::plot_grid(
  p_m,
  p_z_a,
  p_z_f,
  nrow = 3,
  rel_heights = c(1, 1, 1),
  labels = c("A", "B", "C")
)

# Save plot
ggsave(
  here::here("output/figs/v_test/summary/heritability.pdf"),
  width = 6,
  height = 6,
  units = "in"
)
ggsave(
  here::here("output/figs/v_test/summary/heritability.png"),
  width = 6,
  height = 6,
  units = "in"
)

# Histogram of vs --------------------------------------------------------------

## H2 = 1 -----

### Maternal ----
p_m <- maternal |> 
  ggplot(aes(x = v.h2_1)) +
  geom_histogram(color = "grey50",
                 fill = "grey90") +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001","0.001","0.01","0.1","1","10","100","1,000","10,000"),
    name = "v") +
  labs(title = "Maternal expression",
       y = "Number of genes") +
  theme_minimal()

## Zygotic ----
p_z <- zygotic |>
  ggplot(aes(x = v.h2_1)) +
  geom_histogram(color = "grey50",
                 fill = "grey90") +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100),
    labels = c("0.0001","0.001","0.01","0.1","1","10","100"),
    name = "v") +
  labs(title = "Zygotic expression",
       y = "Number of genes") +
  theme_minimal() +
  facet_wrap(~include_outliers,
             nrow = 1)

# Combine
cowplot::plot_grid(
  p_m,
  p_z,
  nrow = 2,
  rel_heights = c(1.1, 2),
  labels = c("A", "B")
)

# Save plot
ggsave(
  here::here("output/figs/v_test/summary/v_h2_1_hist.pdf"),
  width = 4,
  height = 6,
  units = "in"
)

## H2 estimated -----

### Maternal ----
p_m <- maternal |> 
  ggplot(aes(x = v.h2_est)) +
  geom_histogram(color = "grey50",
                 fill = "grey90") +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001","0.001","0.01","0.1","1","10","100","1,000","10,000"),
    name = "v") +
  labs(title = "Stage 2",
       y = "Number of genes") +
  theme_minimal()

## Zygotic ----
p_z <- zygotic |> 
  ggplot(aes(x = v.h2_est)) +
  geom_histogram(color = "grey50",
                 fill = "grey90") +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001","0.001","0.01","0.1","1","10","100","1,000","10,000"),
    name = "v") +
  labs(title = "Stage 5",
       y = "Number of genes") +
  theme_minimal() +
  facet_wrap(~include_outliers, 
             nrow = 2)


# Combine
cowplot::plot_grid(
  p_m,
  p_z,
  nrow = 2,
  rel_heights = c(1.1, 2),
  labels = c("A", "B")
)

# Save plot
ggsave(
  here::here("output/figs/v_test/summary/v_h2_est_hist.pdf"),
  width = 4,
  height = 6,
  units = "in"
)

# Compare v's from H2_est and H2_1 ---------------------------------------------
p_mat <- maternal |> 
  filter(v.h2_est < Inf) |>  
  ggplot(aes(x = v.h2_est, 
             y = v.h2_1)) +
  geom_point(shape = 21,
             alpha = 0.25,
             color = "grey80",
             fill = "grey20") +
  geom_abline(slope = 1,
              intercept = 0,
              linetype = 2,
              color = "grey20") +
  scale_y_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001","0.001","0.01","0.1","1","10","100","1,000","10,000"),
    name = expression(italic(v)~"("*H^2*" = 1)"),
    limits = c(0.0001, 10000)) +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001","0.001","0.01","0.1","1","10","100","1,000","10,000"),
    name = expression(italic(v)~"("*H^2*" = estimated)"),
    limits = c(0.0001, 10000)) +
  theme_minimal() +
  theme(legend.position = "none")

p_mat_den <- ggExtra::ggMarginal(
  p_mat,
  type = "densigram",
  margins = "both",
  size = 6,
  alpha = 0.5
)

p_zyg_all <- zygotic |> 
  filter(v.h2_est < Inf) |> 
  filter(include_outliers == "Outliers included") |> 
  ggplot(aes(x = v.h2_est, 
             y = v.h2_1)) +
  geom_point(shape = 21,
             alpha = 0.25,
             color = "grey80",
             fill = "grey20") +
  geom_abline(slope = 1,
              intercept = 0,
              linetype = 2,
              color = "grey20") +
  scale_y_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001","0.001","0.01","0.1","1","10","100","1,000","10,000"),
    name = expression(italic(v)~"("*H^2*" = 1)"),
    limits = c(0.0001, 10000)) +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001","0.001","0.01","0.1","1","10","100","1,000","10,000"),
    name = expression(italic(v)~"("*H^2*" = estimated)"),
    limits = c(0.0001, 10000)) +
  theme_minimal() +
  theme(legend.position = "none")

p_zyg_all_den <- ggExtra::ggMarginal(
  p_zyg_all,
  type = "densigram",
  margins = "both",
  size = 6,
  alpha = 0.75
)

p_zyg_filt <- zygotic |> 
  filter(v.h2_est < Inf) |> 
  filter(include_outliers == "Outliers removed") |> 
  ggplot(aes(x = v.h2_est, 
             y = v.h2_1)) +
  geom_point(shape = 21,
             alpha = 0.25,
             color = "grey80",
             fill = "grey20") +
  geom_abline(slope = 1,
              intercept = 0,
              linetype = 2,
              color = "grey20") +
  scale_y_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001","0.001","0.01","0.1","1","10","100","1,000","10,000"),
    name = expression(italic(v)~"("*H^2*" = 1)"),
    limits = c(0.0001, 10000)) +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001","0.001","0.01","0.1","1","10","100","1,000","10,000"),
    name = expression(italic(v)~"("*H^2*" = estimated)"),
    limits = c(0.0001, 10000)) +
  theme_minimal() +
  theme(legend.position = "none")

p_zyg_filt_den <- ggExtra::ggMarginal(
  p_zyg_filt,
  type = "densigram",
  margins = "both",
  size = 6,
  alpha = 0.75
)

cowplot::plot_grid(
  p_mat_den,
  p_zyg_all_den,
  p_zyg_filt_den,
  nrow = 1,
  labels = c("A", "B", "C")
)

ggsave(
  here::here("output/figs/v_test/summary/v_h2_1_est_comparison.pdf"),
  width = 15,
  height = 5,
  units = "in"
)

# Epistasis -----

## Maternal ----
p_m <- maternal |> 
  #filter(adj_p_dir_h2_est < 0.05) |> 
  ggplot(aes(x =  t.epi,
             y = -log10(adj_p_value.epi), 
             fill = adj_p_value.epi < 0.05,
             label = gene_symbol)) +
  geom_point(shape = 21, 
             color = "grey50") +
  ggrepel::geom_label_repel(data = maternal |> 
                              filter(adj_p_value.epi > 0) |> 
                              slice_min(adj_p_value.epi, n = 10),
                            alpha = 0.75) +
  labs(title = "Maternal expression (stage 2)",
       x = "Epistasis t-value",
       y = "Number of genes") +
  scale_x_continuous(breaks = c(-15, -10, -5, 0, 5, 10, 15),
                     limits = c(-16, 16)) +
  scale_y_continuous(limits = c(0, 2.2)) +
  scale_fill_manual(values = c("grey80", "firebrick")) +
  theme_minimal() +
  theme(legend.position = "none")

## Zygotic ----
p_z <- zygotic |> 
  filter(adj_p_dir_h2_est < 0.05) |> 
  ggplot(aes(x =  t.epi)) +
  geom_histogram(color = "grey50",
                 fill = "grey90") +
  labs(title = "Zygotic expression (stage 5)",
       x = "Epistasis t-value",
       y = "Number of genes") +
  scale_x_continuous(breaks = c(-15, -10, -5, 0, 5, 10, 15),
                     limits = c(-16, 16)) +
  theme_minimal() +
  facet_wrap(~include_outliers, 
             nrow = 2)


# Combine
cowplot::plot_grid(
  p_m,
  p_z,
  nrow = 2,
  rel_heights = c(1.1, 2),
  labels = c("A", "B")
)

# Save plot
ggsave(
  here::here("output/figs/v_test/summary/epistasis.pdf"),
  width = 4,
  height = 6,
  units = "in"
)
# Save plot
ggsave(
  here::here("output/figs/v_test/summary/epistasis.png"),
  width = 4,
  height = 6,
  units = "in"
)

# Volcano plot -----------------------------------------------------------------

## H² estimated ----

### Maternal -----
p_m <- maternal |>
  filter(normal) |> 
  ggplot(aes(x = v.h2_est,
             y = -log10(adj_p_dir_h2_est))) +
  geom_point(shape = 21,
             color = "grey50",
             fill = "grey90",
             alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05)) +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001", "0.001", "0.01", "0.1", "1", 
               "10", "100", "1,000", "10,000"),
    name = "v") +
  scale_y_continuous(name = expression("-log"[10]*"(adj. p-value)")) +
  theme_minimal()

### Zygotic -----
p_z <- zygotic |>
  filter(normal) |>
  ggplot(aes(x = v.h2_est,
             y = -log10(adj_p_dir_h2_est))) +
  geom_point(shape = 21,
             color = "grey50",
             fill = "grey90",
             alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05),
             color = "grey50") +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001", "0.001", "0.01", "0.1", "1", 
               "10", "100", "1,000", "10,000"),
    name = "v") +
  scale_y_continuous(name = expression("-log"[10]*"(adj. p-value)")) +
  theme_minimal() +
  facet_wrap(~include_outliers, 
             nrow = 2)

# Combine
cowplot::plot_grid(
  p_m,
  p_z,
  nrow = 2,
  rel_heights = c(1.1, 2),
  labels = c("A", "B")
)

# Save plot
ggsave(
  here::here("output/figs/v_test/summary/volcano_h2_est.pdf"),
  width = 4,
  height = 6,
  units = "in"
)


## H² = 1 ----

### Maternal -----
p_m <- maternal |>
  filter(normal) |>
  ggplot(aes(x = v.h2_1,
             y = -log10(adj_p_dir_h2_1))) +
  geom_point(shape = 21,
             color = "grey50",
             fill = "grey90",
             alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05)) +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001", "0.001", "0.01", "0.1", "1", 
               "10", "100", "1,000", "10,000"),
    name = "v") +
  scale_y_continuous(name = expression("-log"[10]*"(adj. p-value)")) +
  theme_minimal()

### Zygotic -----
p_z <- zygotic |>
  filter(normal) |>
  ggplot(aes(x = v.h2_1,
             y = -log10(adj_p_dir_h2_1))) +
  geom_point(shape = 21,
             color = "grey50",
             fill = "grey90",
             alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05),
             color = "grey50") +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001", "0.001", "0.01", "0.1", "1", 
               "10", "100", "1,000", "10,000"),
    name = "v") +
  scale_y_continuous(name = expression("-log"[10]*"(adj. p-value)")) +
  theme_minimal() +
  facet_wrap(~include_outliers, 
             nrow = 2)

# Combine
cowplot::plot_grid(
  p_m,
  p_z,
  nrow = 2,
  rel_heights = c(1.1, 2),
  labels = c("A", "B")
)

# Save plot
ggsave(
  here::here("output/figs/v_test/summary/volcano_h2_1.pdf"),
  width = 4,
  height = 6,
  units = "in"
)

## Non-parametric ----

### Maternal -----
p_m <- maternal |>
  filter(!normal) |>
  ggplot(aes(x = obs_kw,
             y = -log10(adj_p_dir_h2_1))) +
  geom_point(shape = 21,
             color = "grey50",
             fill = "grey90",
             alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05)) +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001", "0.001", "0.01", "0.1", "1", 
               "10", "100", "1,000", "10,000"),
    name = "Kruskal-Wallis test statistic") +
  scale_y_continuous(name = expression("-log"[10]*"(adj. p-value)")) +
  theme_minimal()

### Zygotic -----
p_z <- zygotic |>
  filter(!normal) |>
  ggplot(aes(x = obs_kw,
             y = -log10(adj_p_dir_h2_1))) +
  geom_point(shape = 21,
             color = "grey50",
             fill = "grey90",
             alpha = 0.5) +
  geom_hline(yintercept = -log10(0.05),
             color = "grey50") +
  scale_x_continuous(
    transform = "log10",
    breaks = c(0.0001, 0.001, 0.01, 0.1, 1, 10, 100, 1000, 10000),
    labels = c("0.0001", "0.001", "0.01", "0.1", "1", 
               "10", "100", "1,000", "10,000"),
    name = "Kruskal-Wallis test statistic") +
  scale_y_continuous(name = expression("-log"[10]*"(adj. p-value)")) +
  theme_minimal() +
  facet_wrap(~include_outliers, 
             nrow = 2)

# Combine
cowplot::plot_grid(
  p_m,
  p_z,
  nrow = 2,
  rel_heights = c(1.1, 2),
  labels = c("A", "B")
)

# Save plot
ggsave(
  here::here("output/figs/v_test/summary/volcano_np.pdf"),
  width = 4,
  height = 6,
  units = "in"
)
