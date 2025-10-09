# ------------------------------------------------------------------------------
# Heat shock proteins
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Load data
maternal <- readRDS(here::here("output/v_test/summary/maternal.rds")) 
zygotic <- readRDS(here::here("output/v_test/summary/zygotic.rds")) |> 
  filter(!include_outliers)
hsps <- read_csv(here::here("data/raw/hsps_flybase.csv")) |> 
  mutate(HSP = TRUE)


# Count number of HSPs in maternal & zygotic
mat_hsps <- maternal |> 
  filter(gene_symbol %in% hsps$gene_symbol) |> 
  pull(gene_symbol) #|> length()

zyg_hsps <- zygotic |> 
  filter(gene_symbol %in% hsps$gene_symbol) |> 
  pull(gene_symbol) #|> length()

# Amount of overlap
intersect(mat_hsps, zyg_hsps) |> length()

union(mat_hsps, zyg_hsps) |> length()


# Count number of HSPs in maternal & zygotic
no_mat_hsps <- hsps |> 
  filter(!(gene_symbol %in% maternal$gene_symbol)) |> 
  pull(gene_symbol)

no_zyg_hsps <- hsps |> 
  filter(!(gene_symbol %in% maternal$gene_symbol)) |> 
  pull(gene_symbol)

union(no_mat_hsps, no_zyg_hsps)

# Maternal ----
# Calculate proportion of selection type
mat <- maternal |> 
  full_join(hsps) |> 
  mutate(HSP = ifelse(is.na(HSP), FALSE, TRUE)) |> 
  group_by(HSP, selection_type) |> 
  tally() |> 
  filter(!is.na(selection_type)) |> 
  group_by(selection_type) |> 
  mutate(prop = n / sum(n))

maternal |> 
  full_join(hsps) |> 
  filter(HSP) |> 
  filter(selection_type != "neutral evolution") |> 
  select(gene_symbol, selection_type, contains("mean")) |> 
  mutate(mean_sk/mean_vt) |> 
  arrange(selection_type)
# 5 of the 6 directional selections are higher in SK

# Calculate Fisher's exact test of enrichment
set.seed(1); mat %>%
  xtabs(n ~ HSP + selection_type, data = .) |> 
  fisher.test(simulate.p.value = TRUE, B = 1000000) |> 
  broom::tidy()

mat %>%
  xtabs(n ~ HSP + selection_type, data = .) |> 
  vcd::assocstats()

# Zygotic ----
# Calculate proportion of selection type
zyg <- zygotic |> 
  full_join(hsps) |> 
  mutate(HSP = ifelse(is.na(HSP), FALSE, TRUE)) |> 
  group_by(HSP, selection_type) |> 
  tally() |> 
  filter(!is.na(selection_type)) |> 
  group_by(selection_type) |>
  mutate(prop = n / sum(n))

# Calculate Fisher's exact test of enrichment
set.seed(1); zyg %>%
  xtabs(n ~ HSP + selection_type, data = .) |> 
  fisher.test(simulate.p.value = TRUE, B = 1000000) |> 
  broom::tidy()

zyg %>%
  xtabs(n ~ HSP + selection_type, data = .) |> 
  vcd::assocstats()

# Stabilizing
zyg |> 
  filter(selection_type != "directional") %>%
  xtabs(n ~ HSP + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy()

# Directional
zyg %>%
  filter(selection_type != "stabilizing") |> 
  mutate(selection_type = factor(selection_type,
                                 levels = c("neutral evolution",
                                            "directional"))) %>%
  xtabs(n ~ HSP + selection_type, data = .) |> 
  fisher.test() |> 
  broom::tidy() 



p_hsp_bar <- bind_rows(list("maternal" = mat,
                           "zygotic" = zyg),
                      .id = "stage") |> 
  mutate(stage = factor(stage, levels = c("zygotic", "maternal"))) |> 
  filter(HSP) |> 
  ggplot(aes(x = prop, 
           y = stage,
           fill = selection_type)) +
  geom_col(position = "dodge",
           color = "grey80",
           width = 0.8,
           alpha = 0.85) +
  geom_text(aes(label = scales::percent(round(prop, digits = 3)),
                x = prop - 0.0015),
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
  labs(title = "Proportion of HSPs in each selection class") +
  theme_minimal(base_size = 14) +
  theme(axis.text.y = element_text(size = 16),
        axis.title.y = element_blank(),
        axis.title.x = element_blank(),
        legend.title = element_blank(),
        legend.position = "bottom",
        legend.box.spacing = unit(2, "pt"),
        legend.margin = margin(0, 0, 0, 0))


saveRDS(p_hsp_bar, here::here("output/figs/vignettes/hsps.rds"))
