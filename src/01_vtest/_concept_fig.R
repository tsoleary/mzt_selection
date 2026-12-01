# ------------------------------------------------------------------------------
# Conceptual figure
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Plot colors
source(here::here("src/color_theme.R"))
source(here::here("src/functions.R"))


# Directional selection -----
# Means
n_par <- 100
n_f2 <- 1000
mean_par <- 3
sd_par <- 1

# Set up full data
set.seed(3); dat <- 
  tibble(
    genotype = c(rep("Vermont", n_par), 
                 rep("St. Kitts", n_par), 
                 rep("F2", n_f2)),
    counts = c(rnorm(n_par, mean = -mean_par, sd = sd_par), 
               rnorm(n_par, mean = mean_par, sd = sd_par), 
               rnorm(n_f2, mean = 0, sd = 1))
)

# Sample samples from the above distribution
sample_n <- c(F2 = 9, `St. Kitts` = 3, Vermont = 3)
set.seed(4); dat_plot <- dat |> 
  group_by(genotype) |> 
  group_modify(~ {slice_sample(.x, n = sample_n[.y$genotype])}) |> 
  ungroup()

# Check if data is significant
v_test_nonparametric(
  parent1 = dat_plot |> filter(genotype == "Vermont") |> pull(counts),
  parent2 = dat_plot |> filter(genotype == "St. Kitts") |> pull(counts),
  F2 = dat_plot |> filter(genotype == "F2") |> pull(counts),
  n_perm = 20000)[-c(6)]

# Plot directional selection
set.seed(4); p_dir <- dat |> 
  ggplot(aes(x = counts, 
             fill = genotype, 
             color = genotype)) +
  geom_density(
    data = filter(dat, genotype == "F2"),
    aes(y = after_stat(scaled)),
    adjust = 5,
    alpha = 0.75) +
  geom_density(
    data = filter(dat, genotype != "F2"),
    aes(y = after_stat(scaled) * 0.3),
    adjust = 5,
    alpha = 0.75) +
  # annotate(geom = "text",
  #          x = -0, y = 0.75,
  #          label = expression("F"[2]),
  #          color = "grey20") +
  # annotate(geom = "text",
  #          x = -2.65, y = 0.35,
  #          label = "Vermont",
  #          color = "grey20") +
  # annotate(geom = "text",
  #          x = 2.65, y = 0.35,
  #          label = "St. Kitts",
  #          color = "grey20") +
  geom_point(data = dat_plot,
             aes(x = counts, 
                 y = -0.05),
             shape = 21,
             alpha = 0.75,
             color = "grey80",
             size = 4) +
  labs(title = "      Directional selection") +
  scale_fill_manual(values = colors_genotypes[c(3, 1, 2)]) +
  scale_color_manual(values = colors_genotypes[c(3, 1, 2)]) +
  scale_x_continuous(limits = c(-5, 5)) +
  theme_minimal() +
  theme(legend.title = element_blank(),
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        legend.position = "none")


p_dir_box <- dat_plot |>
  mutate(genotype = 
           factor(genotype, levels = c("St. Kitts", "F2", "Vermont"))) |>
  ggplot(aes(y = counts,
             x = genotype,
             fill = genotype),
         color = "grey80") +
  geom_boxplot(alpha = 0.75) +
  ggbeeswarm::geom_beeswarm(shape = 21,
                            size = 4,
                            cex = 3,
                            alpha = 0.75) +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)]) +
  scale_y_continuous(name = "Normalized counts",
                     labels = c()) +
  scale_x_discrete(labels = c("St. Kitts", expression(F[2]),
                              "Vermont")) +
  theme_minimal(base_size = 16) +
  theme(legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        strip.text = element_text(face = "bold.italic"),
        strip.background = element_rect(fill = "grey90", color = "grey90"),
        legend.position = "none") 


# Stabilizing selection -----

# Means
n_par <- 10
n_f2 <- 100
mean_par <- 0
sd_par <- 0.25

# Create distribution
set.seed(1); dat <- 
  tibble(
    genotype = c(rep("Vermont", n_par), 
                 rep("St. Kitts", n_par), 
                 rep("F2", n_f2)),
    counts = c(rnorm(n_par, mean = -mean_par, sd = sd_par), 
               rnorm(n_par, mean = mean_par, sd = sd_par), 
               rnorm(n_f2, mean = 0, sd = 1))
  )

# Sample samples from the above distribution
sample_n <- c(F2 = 9, `St. Kitts` = 3, Vermont = 3)
set.seed(1); dat_plot <- dat |> 
  group_by(genotype) |> 
  group_modify(~ {slice_sample(.x, n = sample_n[.y$genotype])}) |> 
  ungroup()

# Check if data is significant
v_test_nonparametric(
  parent1 = dat_plot |> filter(genotype == "Vermont") |> pull(counts),
  parent2 = dat_plot |> filter(genotype == "St. Kitts") |> pull(counts),
  F2 = dat_plot |> filter(genotype == "F2") |> pull(counts),
  n_perm = 20000)[-c(6)]

# Plot directional selection
set.seed(5); p_stab <- dat |> 
  ggplot(aes(x = counts, 
             fill = genotype, 
             color = genotype)) +
  geom_density(
    data = filter(dat, genotype == "F2"),
    aes(y = after_stat(scaled)),
    adjust = 5,
    alpha = 0.75) +
  geom_density(
    data = filter(dat, genotype != "F2"),
    aes(y = after_stat(scaled) * 0.3),
    adjust = 5,
    alpha = 0.75) +
  # annotate(geom = "text",
  #          x = -0, y = 0.75,
  #          label = expression("F"[2]),
  #          color = "grey20") +
  # annotate(geom = "text",
  #          x = 1, y = 0.25,
  #          label = "Vermont",
  #          color = "grey20") +
  # annotate(geom = "text",
  #          x = -1, y = 0.25,
  #          label = "St. Kitts",
  #          color = "grey20") +
  geom_point(data = dat_plot,
             aes(x = counts, 
                 y = -0.05),
             shape = 21,
             alpha = 0.75,
             color = "grey80",
             size = 4) +
  labs(title = "      Stabilizing selection") +
  scale_fill_manual(values = colors_genotypes[c(3, 1, 2)]) +
  scale_color_manual(values = colors_genotypes[c(3, 1, 2)]) +
  scale_x_continuous(limits = c(-5, 5)) +
  theme_minimal() +
  theme(legend.title = element_blank(),
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        legend.position = "none")


p_stab_box <- dat_plot |>
  mutate(genotype = 
           factor(genotype, levels = c("St. Kitts", "F2", "Vermont"))) |>
  ggplot(aes(y = counts,
             x = genotype,
             fill = genotype),
         color = "grey80") +
  geom_boxplot(alpha = 0.75) +
  ggbeeswarm::geom_beeswarm(shape = 21,
                            size = 4,
                            cex = 3,
                            alpha = 0.75) +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)]) +
  scale_y_continuous(name = "Normalized counts",
                     labels = c()) +
  scale_x_discrete(labels = c("St. Kitts", expression(F[2]),
                              "Vermont")) +
  theme_minimal(base_size = 16) +
  theme(legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        strip.text = element_text(face = "bold.italic"),
        strip.background = element_rect(fill = "grey90", color = "grey90"),
        legend.position = "none") 


# Neutral evolution -----

# Means
n_par <- 10
n_f2 <- 100
mean_par <- 0
sd_par <- 0.75

# Create distribution
set.seed(1); dat <- 
  tibble(
    genotype = c(rep("Vermont", n_par), 
                 rep("St. Kitts", n_par), 
                 rep("F2", n_f2)),
    counts = c(rnorm(n_par, mean = -mean_par, sd = sd_par), 
               rnorm(n_par, mean = mean_par, sd = sd_par), 
               rnorm(n_f2, mean = 0, sd = 1))
  )

# Sample samples from the above distribution
sample_n <- c(F2 = 9, `St. Kitts` = 3, Vermont = 3)
set.seed(7); dat_plot <- dat |> 
  group_by(genotype) |> 
  group_modify(~ {slice_sample(.x, n = sample_n[.y$genotype])}) |> 
  ungroup()

# Check if data is significant
v_test_nonparametric(
  parent1 = dat_plot |> filter(genotype == "Vermont") |> pull(counts),
  parent2 = dat_plot |> filter(genotype == "St. Kitts") |> pull(counts),
  F2 = dat_plot |> filter(genotype == "F2") |> pull(counts),
  n_perm = 20000)[-c(6)]

# Plot neutral evolution
set.seed(3); p_nut <- dat |> 
  ggplot(aes(x = counts, 
             fill = genotype, 
             color = genotype)) +
  geom_density(
    data = filter(dat, genotype == "F2"),
    aes(y = after_stat(scaled)),
    adjust = 5,
    alpha = 0.75) +
  geom_density(
    data = filter(dat, genotype != "F2"),
    aes(y = after_stat(scaled) * 0.3),
    adjust = 5,
    alpha = 0.75) +
  annotate(geom = "text",
           x = -0, y = 0.75,
           label = expression("F"[2]),
           color = "grey20") +
  annotate(geom = "text",
           x = -1.25, y = 0.35,
           label = "Vermont",
           color = "grey20") +
  annotate(geom = "text",
           x = 1.25, y = 0.35,
           label = "St. Kitts",
           color = "grey20") +
  geom_point(data = dat_plot,
             aes(x = counts, 
                 y = -0.05),
             shape = 21,
             alpha = 0.75,
             color = "grey80",
             size = 4) +
  labs(title = "      Neutral evolution") +
  scale_fill_manual(values = colors_genotypes[c(3, 1, 2)]) +
  scale_color_manual(values = colors_genotypes[c(3, 1, 2)]) +
  scale_x_continuous(limits = c(-5, 5)) +
  theme_minimal() +
  theme(legend.title = element_blank(),
        axis.text.y = element_blank(),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        axis.text.x = element_blank(),
        legend.position = "none")


p_nut_box <- dat_plot |>
  mutate(genotype = 
           factor(genotype, levels = c("St. Kitts", "F2", "Vermont"))) |>
  ggplot(aes(y = counts,
             x = genotype,
             fill = genotype),
         color = "grey80") +
  geom_boxplot(alpha = 0.75) +
  ggbeeswarm::geom_beeswarm(shape = 21,
                            size = 4,
                            cex = 3,
                            alpha = 0.75) +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)]) +
  scale_y_continuous(name = "Normalized counts",
                     labels = c()) +
  scale_x_discrete(labels = c("St. Kitts", expression(F[2]),
                              "Vermont")) +
  theme_minimal(base_size = 16) +
  theme(legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        strip.text = element_text(face = "bold.italic"),
        strip.background = element_rect(fill = "grey90", color = "grey90"),
        legend.position = "none") 

# Grid together neutral for presentation --------
p_den_nut <- cowplot::plot_grid(
  p_dir,
  p_nut,
  nrow = 1,
  labels = c("X", "X")
)
# Grid together
p_box_nut <- cowplot::plot_grid(
  p_dir_box,
  p_nut_box,
  nrow = 1
)
cowplot::plot_grid(
  p_den_nut, 
  p_box_nut,
  nrow = 2
)
ggsave(
  here::here("output/figs/conceptual/selection_test_neutral.pdf"),
  height = 5,
  width = 6,
  units = "in"
)





# Grid together Dir & Stab -------- 
p_den <- cowplot::plot_grid(
  p_dir,
  p_stab,
  nrow = 1,
  labels = c("C", "D")
)

# Save 
ggsave(
  plot = p_den,
  here::here("output/figs/conceptual/selection_test_density.svg"),
  height = 2.5,
  width = 6,
  units = "in"
)
ggsave(
  plot = p_den,
  here::here("output/figs/conceptual/selection_test_density.png"),
  height = 2.5,
  width = 6,
  units = "in"
)

# Grid together
p_box <- cowplot::plot_grid(
  p_dir_box,
  p_stab_box,
  nrow = 1,
  labels = c("E", "F")
)


# Save 
ggsave(
  plot = p_box,
  here::here("output/figs/conceptual/selection_test_box.svg"),
  height = 2.5,
  width = 6,
  units = "in"
)
ggsave(
  plot = p_box,
  here::here("output/figs/conceptual/selection_test_box.png"),
  height = 2.5,
  width = 6,
  units = "in"
)

sf_concept <- cowplot::plot_grid(
  p_den, 
  p_box,
  nrow = 2
)

saveRDS(sf_concept, here::here("output/figs/panels/sf_concept.rds"))

ggsave(
  plot = sf_concept,
  here::here("output/figs/conceptual/selection_test_box_density.svg"),
  height = 5,
  width = 6,
  units = "in"
)
ggsave(
  plot = sf_concept,
  here::here("output/figs/conceptual/selection_test_box_density.png"),
  height = 5,
  width = 6,
  units = "in"
)



# Non-additivity ---------------------


# Directional selection
# Means
n_par <- 100
n_f2 <- 1000
mean_par <- 3
sd_par <- 1

# Set up full data
set.seed(3); dat <- 
  tibble(
    genotype = c(rep("Vermont", n_par), 
                 rep("St. Kitts", n_par), 
                 rep("F2", n_f2)),
    counts = c(rnorm(n_par, mean = -mean_par, sd = sd_par), 
               rnorm(n_par, mean = mean_par, sd = sd_par), 
               rnorm(n_f2, mean = 0, sd = 1))
  )

# Sample samples from the above distribution
sample_n <- c(F2 = 9, `St. Kitts` = 3, Vermont = 3)
set.seed(4); dat_plot1 <- dat |> 
  group_by(genotype) |> 
  group_modify(~ {slice_sample(.x, n = sample_n[.y$genotype])}) |> 
  ungroup()


# Set up full data
set.seed(3); dat <- 
  tibble(
    genotype = c(rep("Vermont", n_par), 
                 rep("St. Kitts", n_par), 
                 rep("F2", n_f2)),
    counts = c(rnorm(n_par, mean = -mean_par, sd = sd_par), 
               rnorm(n_par, mean = mean_par, sd = sd_par), 
               rnorm(n_f2, mean = mean_par, sd = 1))
  )

# Sample samples from the above distribution
sample_n <- c(F2 = 9, `St. Kitts` = 3, Vermont = 3)
set.seed(4); dat_plot2 <- dat |> 
  group_by(genotype) |> 
  group_modify(~ {slice_sample(.x, n = sample_n[.y$genotype])}) |> 
  ungroup()


# Set up full data
set.seed(3); dat <- 
  tibble(
    genotype = c(rep("Vermont", n_par), 
                 rep("St. Kitts", n_par), 
                 rep("F2", n_f2)),
    counts = c(rnorm(n_par, mean = -mean_par, sd = sd_par), 
               rnorm(n_par, mean = mean_par, sd = sd_par), 
               rnorm(n_f2, mean = -mean_par, sd = 1))
  )

# Sample samples from the above distribution
sample_n <- c(F2 = 9, `St. Kitts` = 3, Vermont = 3)
set.seed(4); dat_plot3 <- dat |> 
  group_by(genotype) |> 
  group_modify(~ {slice_sample(.x, n = sample_n[.y$genotype])}) |> 
  ungroup()


dat_plot <- bind_rows(
  dat_plot2,
  dat_plot1,
  dat_plot3,
  .id = "id"
)


dat_plot |>
  mutate(genotype = 
           factor(genotype, levels = c("St. Kitts", "F2", "Vermont"))) |>
  ggplot(aes(y = counts,
             x = genotype,
             fill = genotype),
         color = "grey80") +
  geom_boxplot(alpha = 0.75) +
  ggbeeswarm::geom_beeswarm(shape = 21,
                            size = 4,
                            cex = 3,
                            alpha = 0.75) +
  scale_fill_manual(values = colors_genotypes[c(1, 3, 2)]) +
  scale_y_continuous(name = "Normalized counts",
                     labels = c()) +
  scale_x_discrete(labels = c("St. Kitts", expression(F[2]),
                              "Vermont")) +
  theme_minimal(base_size = 16) +
  theme(legend.title = element_blank(),
        axis.title.x = element_blank(),
        axis.title.y = element_blank(),
        strip.text = element_blank(),
        strip.background = element_blank(),
        legend.position = "none") +
  facet_wrap(~id)





ggsave(
  here::here("output/figs/conceptual/selection_test_box_nonadd.pdf"),
  bg = "white",
  height = 4,
  width = 9,
  units = "in"
)

