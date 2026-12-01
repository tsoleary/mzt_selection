# ------------------------------------------------------------------------------
# Cannonical Maternal & Zygotic
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Plot colors
source(here::here("src/color_theme.R"))

# Load data
maternal <- readRDS(here::here("output/v_test/summary/maternal.rds")) 
zygotic <- readRDS(here::here("output/v_test/summary/zygotic.rds")) |> 
  filter(!include_outliers)
canonical_maternal <- read_csv(here::here("data/raw/canonical_maternal.csv"))
canonical_zygotic <- read_csv(here::here("data/raw/canonical_zygotic.csv"))

# Maternal ----
# Calculate proportion of selection type
mat <- maternal |> 
  full_join(canonical_maternal) |> 
  mutate(canonical = ifelse(is.na(group), FALSE, TRUE)) |> 
  group_by(canonical, selection_type) |> 
  tally() |> 
  filter(!is.na(selection_type)) |> 
  group_by(selection_type) |> 
  mutate(prop = n / sum(n),
         n_total = sum(n))

# Calculate Fisher's exact test of enrichment
set.seed(1); mat %>%
  xtabs(n ~ canonical + selection_type, data = .) |> 
  fisher.test(simulate.p.value = TRUE, B = 1000000) |> 
  broom::tidy()

mat %>%
  xtabs(n ~ canonical + selection_type, data = .) |> 
  vcd::assocstats()

# Zygotic ----
# Calculate proportion of selection type
zyg <- zygotic |> 
  full_join(canonical_zygotic) |> 
  mutate(canonical = ifelse(is.na(group), FALSE, TRUE)) |> 
  group_by(canonical, selection_type) |> 
  tally() |> 
  filter(!is.na(selection_type)) |> 
  group_by(selection_type) |> 
  mutate(prop = n / sum(n),
         n_total = sum(n))

# Calculate Fisher's exact test of enrichment
set.seed(1); zyg %>%
  xtabs(n ~ canonical + selection_type, data = .) |> 
  fisher.test(simulate.p.value = TRUE, B = 1000000) |> 
  broom::tidy()

zyg %>%
  xtabs(n ~ canonical + selection_type, data = .) |> 
  vcd::assocstats()

# Stabilizing
zyg |> 
  filter(selection_type != "directional") %>%
  xtabs(n ~ canonical + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy()

# Directional
zyg %>%
  filter(selection_type != "stabilizing") |> 
  mutate(selection_type = factor(selection_type,
    levels = c("no detectable selection",
               "directional"))) %>%
  xtabs(n ~ canonical + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy()



# The five zygotic stabilizing genes
zygotic |> 
  full_join(canonical_zygotic) |> 
  mutate(canonical = ifelse(is.na(group), FALSE, TRUE)) |> 
  filter(canonical) |> 
  filter(selection_type == "stabilizing") |> 
  select(gene_symbol, selection_type, padj, group)


p_can_bar <- bind_rows(list("maternal" = mat,
                            "zygotic" = zyg),
                       .id = "stage") |> 
  mutate(stage = factor(stage, levels = c("zygotic", "maternal"),
                        labels = c("Stage 5", "Stage 2"))) |> 
  filter(canonical) |> 
  ggplot(aes(x = prop, 
           y = stage,
           fill = selection_type)) +
  geom_col(position = "dodge",
           color = "grey80",
           width = 0.8,
           alpha = 0.85) +
geom_text(aes(label = scales::percent(round(prop, digits = 3)),
              x = prop - c(-0.003, 0.003, 0.003, -0.003, 0.003, 0.003)),
          size = 3.25,
          hjust = 1,
          position = position_dodge(width = 0.8),
          color = "grey20",
          show.legend = FALSE) +
geom_text(aes(label = paste0(" (", scales::comma(n), "/",
                             scales::comma(n_total), ")"),
              x = prop - c(-0.003, 0.003, 0.003, -0.003, 0.003, 0.003)),
          size = 2.6,
          hjust = 0,
          position = position_dodge(width = 0.8),
          color = "grey20",
          show.legend = FALSE) +
  scale_x_continuous(position = "top",
                     labels = scales::percent,
                     expand = c(0, 0.0005)) +
  scale_fill_manual(values = c("directional" = colors_selection[1], 
                               "no detectable selection" = "grey80", 
                               "stabilizing" = colors_selection[2]),
                    breaks = c("stabilizing", "no detectable selection", "directional")) +
  labs(title = "Proportion of canonical embryogensis genes in each class") +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 16),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_blank(),
        legend.position = "bottom",
        legend.box.spacing = unit(2, "pt"),
        legend.margin = margin(0, 0, 0, 0))


saveRDS(p_can_bar, here::here("output/figs/vignettes/canonical.rds"))

