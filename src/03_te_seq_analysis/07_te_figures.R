# ------------------------------------------------------------------------------
# TE analysis supplemental figures
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)
library(ggrepel)
library(cowplot)

# Load color theme
source(here::here("src/color_theme.R"))

# Load data --------------------------------------------------------------------
res_all <- read_csv(
  here::here("output/te/deseq_te_results.csv"),
  show_col_types = FALSE
)
te_totals <- read_csv(
  here::here("output/te/te_totals_per_sample.csv"),
  show_col_types = FALSE
)
outlier_zygotic_samples <- readRDS(
  here::here("output/qc/outlier_zygotic_samples.rds")
)

stage_labs <- c("stage 2: VT vs SK" = "Stage 2",
                "stage 5: VT vs SK" = "Stage 5")

dat_geno <- res_all |> 
  filter(comparison %in% names(stage_labs), !is.na(padj)) |> 
  mutate(stage = factor(stage_labs[comparison], levels = stage_labs))

# TE reads as a percent of assigned reads --------------------------------------
dat_pct <- te_totals |> 
  filter(!(sample %in% outlier_zygotic_samples)) |> 
  mutate(stage = factor(stage, levels = c("maternal", "zygotic"),
                        labels = c("Stage 2", "Stage 5")),
         genotype = factor(genotype, levels = c("SK", "F2", "VT"),
                           labels = c("St. Kitts", "F2", "Vermont"))) |> 
  arrange(stage, genotype, sample) |> 
  mutate(sample = fct_rev(fct_inorder(sample)))

p_a <- ggplot(dat_pct, aes(x = pct_te, y = sample, fill = genotype)) +
  geom_col(width = .75) +
  geom_text(aes(label = sprintf("%.2f%%", pct_te)),
            hjust = -0.2, size = 2.8, color = "grey20") +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)]) +
  scale_x_continuous(name = "TE reads (% of assigned reads)",
                     expand = expansion(mult = c(0, 0.2))) +
  facet_grid(stage ~ ., scales = "free_y", space = "free_y",
             switch = "y") +
  labs(y = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.title = element_blank(),
        legend.position = "top",
        panel.grid.major.y = element_blank(),
        strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0))

# distribution of log2 fold difference by stage --------------------------------
# medians 
med_geno <- dat_geno |> 
  summarise(med = median(log2FoldChange), .by = stage)

# Range of density curves
xr_b <- dat_geno |> 
  reframe(x = range(density(log2FoldChange)$x), .by = stage) |> 
  pull(x) |> 
  range()

p_b <- ggplot(dat_geno, aes(x = log2FoldChange, fill = stage, color = stage)) +
  geom_vline(xintercept = 0, color = "grey30", linewidth = .6) +
  geom_density(alpha = .35, linewidth = .7) +
  geom_vline(data = med_geno, aes(xintercept = med, color = stage),
             linetype = "dotted", linewidth = .7, show.legend = FALSE) +
  scale_fill_manual(values = colors_stage) +
  scale_color_manual(values = colors_stage) +
  scale_x_continuous(limits = xr_b, expand = c(0, 0)) +
  labs(x = expression("log"[2]*"(fold-difference)"),
       y = "Density",
       title = "Parental difference in transposable element expression") +
  theme_minimal(base_size = 12) +
  theme(legend.title = element_blank(),
        legend.position = "top",
        axis.title.x = element_text(margin = margin(t = 4, b = 0)))

arrows_b <- tibble(
  x     = c(-0.02, 0.02) * diff(xr_b),
  xend  = xr_b * 0.97,
  label = c("higher TE expression in St. Kitts",
            "higher TE expression in Vermont"),
  # darken st. kitts color
  color = c(colorspace::darken(colors_genotypes[1], 0.35),
            colors_genotypes[2])
) |> 
  mutate(xmid = (x + xend) / 2)

p_b_arrows <- ggplot(arrows_b) +
  geom_segment(aes(x = x, xend = xend, y = 0.2, yend = 0.2),
               arrow = arrow(length = unit(5, "pt"), type = "closed"),
               color = arrows_b$color, linewidth = 0.5) +
  geom_text(aes(x = xmid, y = 0.55, label = label),
            vjust = 0, size = 3.1, color = arrows_b$color) +
  scale_x_continuous(limits = xr_b, expand = c(0, 0)) +
  scale_y_continuous(limits = c(0, 1), expand = c(0, 0)) +
  theme_void()

p_b <- plot_grid(p_b, p_b_arrows,
                 ncol = 1,
                 align = "v",
                 axis = "lr",
                 rel_heights = c(1, 0.14))

# volcano of within-stage parental comparisons ---------------------------------
cap <- 20

dat_volc <- dat_geno |> 
  mutate(
    neglog10 = pmin(-log10(padj), cap),
    capped   = -log10(padj) > cap,
    status = case_when(
      padj >= 0.05       ~ "n.s.",
      log2FoldChange > 0 ~ "Higher in Vermont",
      TRUE               ~ "Higher in St. Kitts"
    ) |> factor(levels = c("Higher in St. Kitts",
                           "Higher in Vermont", "n.s."))
  )

xmax <- max(abs(dat_volc$log2FoldChange)) * 1.05

p_c <- ggplot(dat_volc, aes(x = log2FoldChange, y = neglog10)) +
  geom_vline(xintercept = 0, color = "grey30", linewidth = .6) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed",
             color = "grey50", linewidth = .5) +
  geom_point(aes(color = status, shape = capped), size = 2, alpha = .85) +
  geom_text_repel(
    data = slice_min(filter(dat_volc, padj < 0.05), padj, n = 8, by = stage),
    aes(label = te_name), size = 3, color = "grey20",
    min.segment.length = 0, segment.color = "grey60", max.overlaps = Inf
  ) +
  scale_color_manual(
    values = c("Higher in St. Kitts" = colors_genotypes[1],
               "Higher in Vermont"   = colors_genotypes[2],
               "n.s."                = "grey75"),
    breaks = c("Higher in St. Kitts", "Higher in Vermont")) +
  scale_shape_manual(values = c(`FALSE` = 16, `TRUE` = 2), guide = "none") +
  scale_x_continuous(limits = c(-xmax, xmax)) +
  facet_wrap(~ stage) +
  labs(x = expression("log"[2]*"(fold-difference)"),
       y = expression("-log"[10]*"(adj. p-value)")) +
  theme_minimal(base_size = 12) +
  theme(legend.title = element_blank(),
        legend.position = "top",
        panel.spacing = unit(1.2, "lines"))

# direction of difference ------------------------------------------------------
dat_dir <- bind_rows(
  dat_geno |> mutate(set = "All tested families"),
  dat_geno |> filter(padj < 0.05) |> mutate(set = "Significant (padj < 0.05)")
) |> 
  mutate(set = factor(set, levels = c("All tested families",
                                      "Significant (padj < 0.05)")),
         higher_in = factor(if_else(log2FoldChange > 0,
                                    "Vermont", "St. Kitts"),
                            levels = c("St. Kitts", "Vermont"))) |> 
  summarise(n = n(), .by = c(set, stage, higher_in)) |> 
  mutate(prop = n / sum(n), .by = c(set, stage))

dat_dir_lab <- dat_dir |> 
  mutate(x = if_else(higher_in == "St. Kitts", 0, 1),
         lab_hjust = if_else(higher_in == "St. Kitts", -0.5, 1.5))

p_d <- ggplot(dat_dir, aes(x = prop, y = fct_rev(stage), fill = higher_in)) +
  geom_col(width = .7, position = position_stack(reverse = TRUE)) +
  geom_text(data = dat_dir_lab,
            aes(x = x, label = n, color = higher_in, hjust = lab_hjust),
            size = 3.5, show.legend = FALSE) +
  geom_vline(xintercept = .5, linetype = "dashed", color = "grey30") +
  scale_fill_manual(values = c("St. Kitts" = colors_genotypes[1],
                               "Vermont" = colors_genotypes[2])) +
  scale_color_manual(values = c("St. Kitts" = "grey20",
                                "Vermont" = "white")) +
  scale_x_continuous(name = "Proportion of TE families",
                     labels = scales::percent, expand = c(0, 0)) +
  facet_wrap(~ set, ncol = 1) +
  labs(y = NULL, fill = "Higher in") +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top",
        panel.grid.major.y = element_blank())

# one bar per stage with significance shown by transparency --------------------
dat_alpha <- dat_geno |> 
  mutate(higher_in = factor(if_else(log2FoldChange > 0,
                                    "Vermont", "St. Kitts"),
                            levels = c("St. Kitts", "Vermont")),
         sig = padj < 0.05,
         block = factor(paste(higher_in, sig),
                        levels = c("St. Kitts TRUE", "St. Kitts FALSE",
                                   "Vermont FALSE", "Vermont TRUE"))) |> 
  summarise(n = n(), .by = c(stage, higher_in, sig, block)) |> 
  mutate(prop = n / sum(n), .by = stage)

dat_alpha_lab <- dat_alpha |> 
  filter(sig) |> 
  mutate(x = if_else(higher_in == "St. Kitts", 0, 1),
         lab_hjust = if_else(higher_in == "St. Kitts", -0.6, 1.6))

p_d_alt <- ggplot(dat_alpha,
                  aes(x = prop, y = fct_rev(stage),
                      fill = higher_in, alpha = sig, group = block)) +
  geom_col(width = .7, position = position_stack(reverse = TRUE)) +
  geom_vline(xintercept = .5, linetype = "dashed", color = "grey30") +
  geom_text(data = dat_alpha_lab,
            aes(x = x, y = fct_rev(stage), label = n,
                color = higher_in, hjust = lab_hjust),
            inherit.aes = FALSE, size = 3.5, show.legend = FALSE) +
  scale_fill_manual(values = c("St. Kitts" = colors_genotypes[1],
                               "Vermont" = colors_genotypes[2])) +
  scale_color_manual(values = c("St. Kitts" = "grey20",
                                "Vermont" = "white"), guide = "none") +
  scale_alpha_manual(values = c(`FALSE` = 0.4, `TRUE` = 1),
                     labels = c(`FALSE` = "n.s.", `TRUE` = "padj < 0.05")) +
  scale_x_continuous(name = "Proportion of TE families",
                     labels = scales::percent,
                     expand = expansion(mult = c(0, 0.02))) +
  labs(y = NULL, fill = "Higher in", alpha = NULL) +
  theme_minimal(base_size = 12) +
  theme(legend.position = "top",
        panel.grid.major.y = element_blank())

# Combine ----------------------------------------------------------------------
p_supp <- plot_grid(p_a,
                    p_c + theme(legend.position = "none"),
                    ncol = 2,
                    labels = c("A", "B"),
                    label_size = 18,
                    rel_widths = c(1, 1.4))

# Save -------------------------------------------------------------------------
ggsave(here::here("output/figs/te/te_percent_assigned.pdf"),
       plot = p_a, height = 8, width = 6)
ggsave(here::here("output/figs/te/te_log2fc_density.pdf"),
       plot = p_b, height = 5, width = 6)
ggsave(here::here("output/figs/te/te_volcano.pdf"),
       plot = p_c, height = 5, width = 9)
ggsave(here::here("output/figs/te/te_direction.pdf"),
       plot = p_d, height = 4, width = 6)
ggsave(here::here("output/figs/te/te_direction_alt.pdf"),
       plot = p_d_alt, height = 3, width = 6)
ggsave(here::here("output/figs/te/te_supplementary.pdf"),
       plot = p_supp, height = 11, width = 14)

# Save panels for the final figures ----
saveRDS(p_b, here::here("output/figs/panels/p_b.rds"))
saveRDS(p_supp, here::here("output/figs/panels/sf_te.rds"))
