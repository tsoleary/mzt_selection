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
                     name = "Median reads per Stage 2 sample") +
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
                     name = "Median reads per Stage 5 sample") +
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

sf_qc <- cowplot::plot_grid(
  sf1,
  sf1_bottom,
  rel_heights = c(3, 1),
  nrow = 2
)

saveRDS(sf_qc, here::here("output/figs/panels/sf_qc.rds"))

ggsave(
  plot = sf_qc,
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
      (sig_stab.mat & sig_stab.zyg) ~ "both stages",
    sig_dir.mat | sig_stab.mat ~ "stage 2 only",
    sig_dir.zyg | sig_stab.zyg ~ "stage 5 only",
    .default = "n.s.")) |> 
  mutate(sig_stage = 
           factor(sig_stage, levels = c("n.s.", "stage 2 only",
                                        "stage 5 only",
                                        "both stages"))) |> 
  arrange(sig_stage)

dat_corr <- mat_zyg_filt_dat |> 
  filter(!is.na(MDR.mat),
         !is.na(MDR.zyg)) |> 
  dplyr::select(MDR.mat, MDR.zyg)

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
                     name = "Median dispersion ratio (MDR) — Stage 2") +
  scale_y_continuous(transform = "log2",
                     limits = c(1/30, 30),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Median dispersion ratio (MDR) — Stage 5") +
  theme_minimal(base_size = 13) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE),
         shape = guide_legend(nrow = 2, byrow = TRUE),
         size = guide_legend(nrow = 2, byrow = TRUE)) +
  theme(legend.title = element_blank(),
        legend.position = "top",
        legend.direction = "horizontal")

saveRDS(p_corr, here::here("output/figs/panels/p_corr.rds"))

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
venn_circle <- function(x0, r = 1, n = 361) {
  tibble(
    theta = seq(0, 2 * pi, length.out = n),
    x = x0 + r * cos(theta),
    y = r * sin(theta)
  )
}

venn_geometry <- function(area1, area2, n_ab) {
  r1 <- sqrt(area1 / pi)
  r2 <- sqrt(area2 / pi)

  lens <- function(d) {
    if (d >= r1 + r2) return(0)
    if (d <= abs(r1 - r2)) return(pi * min(r1, r2)^2)
    r1^2 * acos((d^2 + r1^2 - r2^2) / (2 * d * r1)) +
      r2^2 * acos((d^2 + r2^2 - r1^2) / (2 * d * r2)) -
      0.5 * sqrt((-d + r1 + r2) * (d + r1 - r2) *
                   (d - r1 + r2) * (d + r1 + r2))
  }

  d <- if (n_ab == 0) {
    r1 + r2
  } else if (n_ab >= min(area1, area2)) {
    abs(r1 - r2)
  } else {
    uniroot(function(x) lens(x) - n_ab,
            interval = c(abs(r1 - r2) + 1e-6, r1 + r2 - 1e-6))$root
  }

  list(r1 = r1, r2 = r2, d = d)
}

venn_plot <- function(set_a, set_b, title, fills,
                      labels = c("stage 2", "stage 5")) {
  n_a <- length(base::setdiff(set_a, set_b))
  n_b <- length(base::setdiff(set_b, set_a))
  n_ab <- length(base::intersect(set_a, set_b))
  total <- n_a + n_ab + n_b

  g <- venn_geometry(n_a + n_ab, n_b + n_ab, n_ab)
  k <- 1 / max(g$r1, g$r2)
  r1 <- g$r1 * k
  r2 <- g$r2 * k
  c1 <- -g$d * k / 2
  c2 <- g$d * k / 2

  left <- c1 - r1
  right <- c2 + r2
  inner_l <- max(left, c2 - r2)
  inner_r <- min(right, c1 + r1)

  y_out <- -(max(r1, r2) + 0.62)

  regions <- tibble(
    n = c(n_a, n_ab, n_b),
    x = c(mean(c(left, inner_l)),
          mean(c(inner_l, inner_r)),
          mean(c(inner_r, right))),
    w = c(inner_l - left, inner_r - inner_l, right - inner_r)
  ) |>
    mutate(
      pct = 100 * n / total,
      lab_n = scales::comma(n),
      lab_p = ifelse(pct < 0.5, "<1%", paste0(round(pct), "%")),
      outside = w < 0.34,
      y_n = ifelse(outside, y_out, 0.11),
      y_p = ifelse(outside, y_out - 0.32, -0.26)
    )

  circles <- bind_rows(
    venn_circle(c1, r1),
    venn_circle(c2, r2),
    .id = "set"
  ) |>
    mutate(set = labels[as.integer(set)])

  leaders <- regions |>
    filter(outside) |>
    mutate(y_start = -0.06,
           y_end = y_out + 0.28)

  ggplot() +
    geom_polygon(
      data = circles,
      aes(x = x, y = y, fill = set),
      alpha = 0.55,
      color = "grey30",
      linewidth = 0.4
    ) +
    geom_segment(
      data = leaders,
      aes(x = x, xend = x, y = y_start, yend = y_end),
      linetype = 2,
      linewidth = 0.3,
      color = "grey35"
    ) +
    geom_text(
      data = regions,
      aes(x = x, y = y_n, label = lab_n),
      size = 5.4,
      fontface = "bold",
      color = "grey10"
    ) +
    geom_text(
      data = regions,
      aes(x = x, y = y_p, label = lab_p),
      size = 3.3,
      color = "grey35"
    ) +
    annotate(
      "text",
      x = c(c1 - 0.5 * r1, c2 + 0.5 * r2),
      y = c(0.866 * r1 + 0.52, 0.866 * r2 + 0.52),
      label = labels,
      color = fills,
      fontface = "bold",
      size = 4.2
    ) +
    scale_fill_manual(values = setNames(fills, labels)) +
    coord_fixed(
      xlim = c(left - (0.4 + 0.055 * max(nchar(labels))),
               right + (0.4 + 0.055 * max(nchar(labels)))),
      ylim = c(ifelse(any(regions$outside), y_out - 0.58, -max(r1, r2) - 0.35),
               max(r1, r2) + 1.0)
    ) +
    labs(title = title) +
    theme_void(base_size = 14) +
    theme(
      legend.position = "none",
      plot.title = element_text(hjust = 0.5, face = "bold",
                                color = "grey20", size = 14,
                                margin = margin(b = 2))
    )
}


p_all_venn <- venn_plot(
  maternal |> pull(gene),
  zygotic |> filter(!include_outliers) |> pull(gene),
  "All genes",
  colors_stage
)

p_stab_venn <- venn_plot(
  maternal |> filter(sig_stab) |> pull(gene),
  zygotic |> filter(!include_outliers & sig_stab) |> pull(gene),
  "Stabilizing selection",
  c(colors_selection[2],
    colors_selection[2] |> colorspace::desaturate(amount = 0.7))
)

p_dir_venn <- venn_plot(
  maternal |> filter(sig_dir) |> pull(gene),
  zygotic |> filter(!include_outliers & sig_dir) |> pull(gene),
  "Directional selection",
  c(colors_selection[1],
    colors_selection[1] |> colorspace::desaturate(amount = 0.5))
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

# Put all venns together
fig1_colA <- cowplot::plot_grid(
  p_all_venn,
  p_stab_venn,
  p_dir_venn,
  nrow = 3,
  labels = c("A", "B", "C"),
  label_size = 18
)

fig1_colAB <- cowplot::plot_grid(
  fig1_colA,
  p_corr,
  nrow = 1,
  rel_widths = c(1,2),
  labels = c("", "D"),
  label_size = 18
)

saveRDS(fig1_colAB, here::here("output/figs/panels/sf_venns.rds"))

ggsave(
  here::here("output/figs/v_test/summary/venns.pdf"),
  plot = fig1_colA,
  width = 9,
  height = 8,
  units = "in"
)

ggsave(
  here::here("output/figs/v_test/summary/venns.svg"),
  plot = fig1_colA,
  width = 9,
  height = 8,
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
                                 levels = c("no detectable selection",
                                            "directional"))) %>%
  xtabs(n ~ stage + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy() 


## Bar plot for number of genes under selection ----
p_sig_bars <- bind_rows(list("maternal" = mat_tally, 
                             "zygotic" = zyg_tally),
                        .id = "stage") |> 
  mutate(stage = factor(stage, levels = c("zygotic", "maternal"),
                        labels = c("Stage 5", "Stage 2"))) |> 
  filter(sig_stab | sig_dir) |> 
  mutate(selection_type = ifelse(
    sig_dir, "directional", "stabilizing")) |> 
  ggplot(aes(y = stage, 
             x = n, 
             fill = selection_type)) +
  geom_col(position = "dodge",
           color = "grey80",
           width = 0.8,
           alpha = 0.6) +
  geom_text(aes(label = scales::comma(n),
                 x = 12),
             size = 4.5,
             hjust = 0,
             color = "grey20",
             position = position_dodge(width = 0.8),
             show.legend = FALSE) +
  scale_x_continuous(position = "top",
                     expand = c(0, 0.0005)) +
  labs(title = "Number of genes under selection") +
  scale_fill_manual(values = c("directional" = colors_selection[1], 
                               "stabilizing" = colors_selection[2]),
                    breaks = c("stabilizing", "directional")) +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 14),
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
  mutate(stage = factor(stage, levels = c("maternal", "zygotic"),
                        labels = c("Stage 2", "Stage 5"))) |> 
  mutate(selection_type = 
           factor(selection_type, levels = c("no detectable selection",
                                             "directional", 
                                             "stabilizing"))) |> 
  filter(selection_type != "no detectable selection") |> 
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

## MDR and p-value distributions by stage ----
dat_mdr <- bind_rows(
  maternal |> mutate(stage = "Stage 2"),
  zygotic |> filter(!include_outliers) |> mutate(stage = "Stage 5")
) |> 
  mutate(stage = factor(stage, levels = c("Stage 2", "Stage 5")))

medians_stage <- dat_mdr |> 
  summarise(med_mdr = median(MDR),
            med_p = median(p_value),
            .by = stage)

medians_stage

dat_mdr |> 
  summarise(n = n(),
            prop_mdr_above_1 = mean(MDR > 1),
            prop_p_at_floor = mean(p_value == 0),
            .by = stage)

p_mdr <- ggplot(dat_mdr, aes(x = MDR, fill = stage, color = stage)) +
  geom_vline(xintercept = 1, color = "grey20") +
  geom_density(alpha = 0.4, linewidth = 0.6) +
  geom_vline(data = medians_stage, aes(xintercept = med_mdr, color = stage),
             linetype = "dotted", linewidth = 0.8, show.legend = FALSE) +
  scale_fill_manual(values = colors_stage) +
  scale_color_manual(values = colors_stage) +
  scale_x_continuous(transform = "log2",
                     limits = c(1/30, 30),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Median dispersion ratio (MDR)") +
  scale_y_continuous(name = "Density") +
  theme_minimal(base_size = 14) +
  theme(legend.title = element_blank(),
        legend.position = "top")

dat_call <- dat_mdr |> 
  mutate(call = case_when(sig_dir  ~ "directional",
                          sig_stab ~ "stabilizing",
                          .default = "no detectable selection") |> 
           factor(levels = c("stabilizing", "no detectable selection",
                             "directional")))

dat_call |> 
  summarise(n = n(), med_mdr = median(MDR), .by = c(stage, call)) |> 
  arrange(stage, call)

call_n <- dat_call |> 
  summarise(x = median(MDR),
            y = max(density(log2(MDR))$y) * 1.16,
            label = paste0("n = ", scales::comma(n())),
            .by = c(stage, call)) |> 
  mutate(label_color = case_when(
    call == "directional" ~ colors_selection[1],
    call == "stabilizing" ~ colors_selection[2],
    .default = "grey40"
  ))

p_mdr_call <- ggplot(dat_call, aes(x = MDR, fill = call, color = call)) +
  geom_vline(xintercept = 1, color = "grey20") +
  geom_density(alpha = 0.6, linewidth = 0.6) +
  geom_text(data = call_n, aes(x = x, y = y, label = label),
            inherit.aes = FALSE, size = 3.5, color = call_n$label_color,
            show.legend = FALSE) +
  scale_fill_manual(values = c("stabilizing" = colors_selection[2],
                               "no detectable selection" = "grey80",
                               "directional" = colors_selection[1])) +
  scale_color_manual(values = c("stabilizing" = colors_selection[2],
                                "no detectable selection" = "grey80",
                                "directional" = colors_selection[1])) +
  scale_x_continuous(transform = "log2",
                     limits = c(1/30, 30),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Median dispersion ratio (MDR)") +
  scale_y_continuous(name = "Density",
                     expand = expansion(mult = c(0.02, 0.10))) +
  labs(title = "Effect of selection on expression variance") +
  facet_wrap(~ stage, ncol = 1) +
  theme_minimal(base_size = 14) +
  theme(legend.title = element_blank(),
        legend.position = "bottom",
        strip.text = element_text(size = 14),
        legend.box.spacing = unit(2, "pt"),
        legend.margin = margin(0, 0, 0, 0))

p_pval <- ggplot(dat_mdr, aes(x = p_value, fill = stage)) +
  geom_histogram(aes(y = after_stat(density)),
                 bins = 15, boundary = 0,
                 position = "identity", alpha = 0.5) +
  scale_fill_manual(values = colors_stage) +
  scale_x_continuous(name = "v-test p-value") +
  scale_y_continuous(name = "Density") +
  theme_minimal(base_size = 14) +
  theme(legend.position = "none")

p_mdr_dist <- cowplot::plot_grid(p_mdr, p_pval,
                                 ncol = 1,
                                 labels = c("A", "B"),
                                 rel_heights = c(1, 1))

saveRDS(p_mdr_dist, here::here("output/figs/panels/p_mdr_dist.rds"))

ggsave(
  here::here("output/figs/v_test/mdr_distribution_by_stage.pdf"),
  p_mdr_dist,
  height = 14,
  width = 6,
  units = "in"
)
ggsave(
  here::here("output/figs/v_test/mdr_distribution_by_stage.png"),
  p_mdr_dist,
  height = 14,
  width = 6,
  units = "in",
  dpi = 300
)

## Parental-directional selection ----
p_dir_dentisty <- bind_rows(
    list("maternal" = maternal,
         "zygotic" = zygotic |> filter(!include_outliers)),
    .id = "stage") |> 
  mutate(stage = factor(stage, levels = c("maternal", "zygotic"),
                        labels = c("Stage 2", "Stage 5"))) |> 
  mutate(par_l2FC = log2(mean_vt/mean_sk)) |>
  mutate(dir = case_when(selection_type == "directional" & par_l2FC > 0 ~ "higher in VT",
                         selection_type == "directional" & par_l2FC < 0 ~ "higher in SK",
                         selection_type == "stabilizing" ~ "stabilizing",
                         .default = "no detectable selection")) |>  
  mutate(dir = factor(dir, levels = c("stabilizing",
                                      "no detectable selection",
                                      "higher in SK",
                                      "higher in VT"))) |> 
  ggplot(aes(x = par_l2FC)) +
  geom_density(aes(fill = dir,
                   color = dir),
               alpha = 0.6,
               linewidth = 0.6) +
  scale_x_continuous(limits = c(-1.2, 1.2),
                     name = expression("Parental log"[2]*"(fold-difference)")) +
  scale_y_continuous(name = "Density") +
  scale_fill_manual(values = c(colors_selection[2], "grey80",
                               colors_genotypes[1], colors_genotypes[2])) +
  scale_color_manual(values = c(colors_selection[2], "grey80",
                                colors_genotypes[1], colors_genotypes[2])) +
  labs(title = "Effect of selection in parental genotypes") +
  theme_minimal(base_size = 14) +
  facet_wrap(~stage,
             nrow = 2,
             scales = "free_y") +
  theme(legend.position = "bottom",
        strip.text = element_text(size = 14),
        legend.title = element_blank(),
        legend.box.spacing = unit(2, "pt"),
        legend.margin = margin(t = 5, b = 10, r = 0, l = 0)) +
  guides(fill = guide_legend(nrow = 2, byrow = TRUE),
         color = guide_legend(nrow = 2, byrow = TRUE))


bind_rows(
  list("maternal" = maternal,
       "zygotic" = zygotic |> filter(!include_outliers)),
  .id = "stage") |> 
  mutate(par_l2FC = log2(mean_vt/mean_sk)) |>
  mutate(dir = case_when(selection_type == "directional" & par_l2FC > 0 ~ "higher in VT",
                         selection_type == "directional" & par_l2FC < 0 ~ "higher in SK",
                         selection_type == "stabilizing" ~ "stabilizing",
                         .default = "no detectable selection")) |> 
  filter(selection_type == "directional") |> 
  group_by(stage, dir) |> 
  tally() |> 
  group_by(stage) |> 
  mutate(prop = n/sum(n))


## Stage-unique genes enriched ----

mat_unique <- maternal |> 
  pull(gene_symbol) |> 
  base::setdiff(zygotic |> 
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
  base::setdiff(maternal |> 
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
                                 levels = c("no detectable selection",
                                            "directional"))) %>%
  xtabs(n ~ unique + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy() # p = 0.000383 



p_uni_bars <- bind_rows(list("maternal" = mat_uni_tab,
                             "zygotic" = zyg_uni_tab),
                        .id = "stage") |>
  mutate(stage = factor(stage, levels = c("maternal", "zygotic")),
         selection_type = factor(selection_type,
                                 levels = c("directional", "no detectable selection", "stabilizing")),
         unique = factor(unique,
                         levels = c(FALSE, TRUE),
                         labels = c("shared", "stage-specific")),
         fill_var = factor(case_when(
           unique == "stage-specific" & stage == "maternal" ~ "maternal only",
           unique == "stage-specific" & stage == "zygotic" ~ "zygotic only",
           TRUE ~ "shared"),
           levels = c("maternal only", "zygotic only", "shared"))) |>
  group_by(stage, selection_type) |>
  mutate(prop_normalized = n / sum(n),
         n_total = sum(n)) |>
  ungroup() |>
  ggplot(aes(x = n,
             y = selection_type,
             fill = fct_rev(fill_var))) +
  geom_col(position = position_fill(),
           color = "grey80",
           width = 0.9,
           alpha = 0.85) +
  ggtext::geom_richtext(
    data = ~ dplyr::filter(.x, fill_var != "shared"),
    aes(x = 0.01,
        fill = NULL,
        label = paste0(
          scales::percent(prop_normalized, accuracy = 0.1),
          "<span style='font-size:6.5pt'> (", scales::comma(n), "/",
          scales::comma(n_total), ")</span>")),
    hjust = 0,
    size = 3.4,
    color = "grey20",
    fill = NA,
    label.color = NA,
    label.padding = unit(0, "pt"),
    show.legend = FALSE) +
  geom_text(data = ~ dplyr::filter(.x, fill_var == "shared"),
            aes(x = 0.99,
                label = scales::percent(prop_normalized, accuracy = 0.1)),
            hjust = 1,
            size = 3.75,
            color = "grey20",
            show.legend = FALSE) +
  scale_x_continuous(position = "top",
                     labels = scales::percent) +
  scale_fill_manual(values = c("maternal only" = colors_stage[1] |> colorspace::desaturate(0.25),
                               "zygotic only" = colors_stage[2] |> colorspace::desaturate(0.25),
                               "shared" = "grey95"),
                    breaks = c("maternal only", "zygotic only", "shared"),
                    labels = c("maternal only", "zygotic only", "shared")) +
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
#                                "no detectable selection" = "grey80", 
#                                "stabilizing" = colors_selection[2]),
#                     breaks = c("stabilizing", "no detectable selection", "directional")) +
#   labs(title = "Proportion of stage-specific genes\nin each selection class") +
#   theme_minimal(base_size = 14) +
#   theme(axis.text.y = element_text(size = 16),
#         axis.title.y = element_blank(),
#         axis.title.x = element_blank(),
#         legend.title = element_blank(),
#         legend.position = "bottom",
#         legend.box.spacing = unit(2, "pt"),
#         legend.margin = margin(0, 0, 0, 0))


saveRDS(p_sig_bars, here::here("output/figs/panels/p_sig_bars.rds"))
saveRDS(p_mdr_call, here::here("output/figs/panels/p_mdr_call.rds"))
saveRDS(p_dir_dentisty, here::here("output/figs/panels/p_dir_dentisty.rds"))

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
  here::here("output/figs/pre_revision/figure_1_new.pdf"),
  width = 10,
  height = 9,
  units = "in"
)
ggsave(
  here::here("output/figs/pre_revision/figure_1_new.svg"),
  width = 10,
  height = 9,
  units = "in"
)

# Epistasis --------------------------------------------------------------------

## Supplementary figure -----

### Maternal ----
p_m <- maternal |>
  #filter(sig_dir | sig_stab) |> 
  mutate(capped = -log10(padj.epi) > 2.15) |> 
  ggplot(aes(x = t.epi,
             y = pmin(-log10(padj.epi), 2.15),
             fill = padj.epi < 0.05,
             shape = capped,
             label = gene_symbol)) +
  geom_vline(xintercept = 0,
             color = "grey20") +
  geom_hline(yintercept = -log10(0.05),
             color = "grey20",
             linetype = 2) +
  geom_point(color = "grey50") +
  # ggrepel::geom_label_repel(data = maternal |>
  #                             filter(sig_dir | sig_stab) |> 
  #                             filter(padj.epi > 0) |>
  #                             slice_min(padj.epi, n = 4),
  #                           alpha = 0.75) +
  labs(title = "Stage 2 expression") + 
  scale_x_continuous(breaks = c(-15, -10, -5, 0, 5, 10, 15),
                     limits = c(-16, 16),
                     name = "Non-additivity t-value") +
  scale_y_continuous(limits = c(0, 2.2),
                     name = expression("-log"[10]*"(adj. p-value)")) +
  scale_fill_manual(values = c("grey80", "firebrick")) +
  scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24), guide = "none") +
  theme_minimal(base_size = 16) +
  theme(legend.position = "none")

### Zygotic ----
p_z <- zygotic |> 
  filter(!include_outliers) |> 
  #filter(sig_dir | sig_stab) |> 
  mutate(capped = -log10(padj.epi) > 2.15) |> 
  ggplot(aes(x = t.epi,
           y = pmin(-log10(padj.epi), 2.15),
           fill = padj.epi < 0.05,
           shape = capped,
           label = gene_symbol)) +
  geom_vline(xintercept = 0,
             color = "grey20") +
  geom_hline(yintercept = -log10(0.05),
             color = "grey20",
             linetype = 2) +
  geom_point(color = "grey50") +
  labs(title = "Stage 5 expression") +
  scale_x_continuous(breaks = c(-15, -10, -5, 0, 5, 10, 15),
                     limits = c(-16, 16),
                     name = "Non-additivity t-value") +
  scale_y_continuous(limits = c(0, 2.2),
                     name = expression("-log"[10]*"(adj. p-value)")) +
  scale_fill_manual(values = c("grey80", "firebrick")) +
  scale_shape_manual(values = c(`FALSE` = 21, `TRUE` = 24), guide = "none") +
  theme_minimal(base_size = 16) +
  theme(legend.position = "none")


# Combine
sf_epi_volcano <- cowplot::plot_grid(
  p_m,
  p_z,
  nrow = 2,
  labels = c("A", "B"),
  label_size = 18
)

saveRDS(sf_epi_volcano, here::here("output/figs/panels/sf_epi_volcano.rds"))

# Save plot
ggsave(
  plot = sf_epi_volcano,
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
  mutate(prop = n / sum(n),
         n_total = sum(n))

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
                                 levels = c("no detectable selection",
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
             hjust = 1,
             color = c("grey90", "grey20", "grey20"),
             position = position_dodge(width = 0.8),
             show.legend = FALSE) +
  geom_text(aes(label = paste0(" (", scales::comma(n), "/",
                               scales::comma(n_total), ")"),
                 x = prop - 0.0075),
             size = 3.6,
             hjust = 0,
             color = "grey20",
             position = position_dodge(width = 0.8),
             show.legend = FALSE) +
  scale_x_continuous(name = "Percent of Stage 2 genes with non-additive genetic effects",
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
  theme_minimal(base_size = 14) +
  scale_y_continuous(name = "Number of genes") +
  scale_x_continuous(name = "Non-additivity t-statistic",
                     limits = c(-17, 17),
                     breaks = c(-15, -10, -5, 0, 5, 10, 15)) +
  scale_fill_manual(values = c(colors_selection)) +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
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
                 x = t.epi,
                 fill = "neither"),
             stroke = 0,
             alpha = 0.5,
             shape = 21,
             size = 2) +
  geom_point(data = maternal |>
               filter(!sig_dir | !sig_stab) |>
               filter(padj.epi < 0.05),
             aes(y = MDR, 
                 x = t.epi,
                 fill = "non-additive only"),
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
  theme_minimal(base_size = 14) +
  scale_x_continuous(name = "Non-additivity t-statistic",
                     limits = c(-17, 17),
                     breaks = c(-15, -10, -5, 0, 5, 10, 15)) +
  scale_y_continuous(transform = "log2",
                     limits = c(1/30, 30),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Median dispersion ratio (MDR)") +
  scale_fill_manual(
    values = c("stabilizing" = colors_selection[2],
               "directional" = colors_selection[1],
               "non-additive only" = "grey20",
               "neither" = "grey90"),
    breaks = c("stabilizing", "directional",
               "non-additive only", "neither")) +
  theme(legend.position = "bottom",
        legend.title = element_blank(),
        strip.text = element_text(face = "bold", size = 12),
        strip.background = element_rect(color = "grey95", fill = "grey95"))
  
p_epi_BC <- cowplot::plot_grid(
  p_epi_hist + theme(plot.margin = margin(5.5, 5.5, 5.5, 26)),
  p_epi_scatter + theme(plot.margin = margin(5.5, 5.5, 5.5, 26)),
  align = "v",
  labels = c("B", "C"),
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



saveRDS(p_epi_BC, here::here("output/figs/panels/p_epi_BC.rds"))

ggsave(
  plot = p_epi_BC,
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
  dplyr::count(closer_to)

genes_epi_examples <- c("otk2", "gd", "Bicra", "Ntf-2")

dat_epi_sk_vt <- epi_close |> 
  filter(selection_type == "directional") |> 
  mutate(pos = 2*((mean_f2 - mean_sk) / (mean_vt - mean_sk)) - 1) |> 
  mutate(gene_symbol = fct_reorder(gene_symbol, pos))

hl_epi <- levels(dat_epi_sk_vt$gene_symbol) %in% genes_epi_examples

p_epi_sk_vt <- dat_epi_sk_vt |> 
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
                                expression(bar(F[2]) == bar(VT))),
                     sec.axis = dup_axis(name = NULL,
                                         labels = c("-1", "0", "1"))) +
  scale_fill_manual(values = c(colors_genotypes[1], colors_genotypes[2])) +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 8,
                                   face = ifelse(hl_epi, "bold.italic", "italic"),
                                   color = ifelse(hl_epi, colors_stage[1], "grey30")),
        axis.text.x = element_text(size = 10),
        axis.title.y = element_blank(),
        axis.title.x = element_text(size = 14),
        panel.grid.major.y = element_line(linewidth = 0.2),
        legend.position = "none")

saveRDS(p_epi_sk_vt, here::here("output/figs/v_test/summary/fig_5a.rds"))
saveRDS(p_epi_sk_vt, here::here("output/figs/panels/p_epi_sk_vt.rds"))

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


p_stab_venn_out <- venn_plot(
  zygotic |> filter(include_outliers & sig_stab) |> pull(gene),
  zygotic |> filter(!include_outliers & sig_stab) |> pull(gene),
  "Stabilizing selection",
  c(colors_selection[2],
    colors_selection[2] |> colorspace::desaturate(amount = 0.7)),
  labels = c("all samples", "anomalous removed")
)

p_dir_venn_out <- venn_plot(
  zygotic |> filter(include_outliers & sig_dir) |> pull(gene),
  zygotic |> filter(!include_outliers & sig_dir) |> pull(gene),
  "Directional selection",
  c(colors_selection[1],
    colors_selection[1] |> colorspace::desaturate(amount = 0.5)),
  labels = c("all samples", "anomalous removed")
)


# Correlation with and without outliers in zygotics
zyg_corr_dat <- zygotic |>
  dplyr::select(include_outliers, gene_symbol, MDR, sig_dir, sig_stab) |>
  pivot_wider(id_cols = gene_symbol, values_from = MDR, names_from = include_outliers) |>
  dplyr::rename("MDR.all" = "TRUE",
         "MDR.filt" = "FALSE") |>
  left_join(zygotic |> 
              filter(!include_outliers) |> 
              dplyr::select(gene_symbol, sig_dir, sig_stab),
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


sf_zyg_outliers <- cowplot::plot_grid(
  p_stab_venn_out,
  p_dir_venn_out,
  p_zyg_corr_out,
  nrow = 3,
  rel_heights = c(1, 1, 1.3),
  labels = c("A", "B", "C"),
  label_size = 18
)

saveRDS(sf_zyg_outliers, here::here("output/figs/panels/sf_zyg_outliers.rds"))

ggsave(
  plot = sf_zyg_outliers,
  here::here("output/figs/qc/sf_zyg_outliers.svg"),
  height = 8,
  width = 4,
  units = "in"
)
ggsave(
  plot = sf_zyg_outliers,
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
  

