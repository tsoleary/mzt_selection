# ------------------------------------------------------------------------------
# Enrichment odds-ratios across gene sets for stage 2 and stage 5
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
hsps <- read_csv(here::here("data/raw/hsps_flybase.csv"))
TFs <- read_tsv(here::here("data/raw/dmelanogaster_tfs.tsv")) |> 
  pull(SYMBOL)

# Gene set membership ----
mat_unique <- base::setdiff(maternal$gene_symbol, zygotic$gene_symbol)
zyg_unique <- base::setdiff(zygotic$gene_symbol, maternal$gene_symbol)

label_gene_sets <- function(dat, canonical, unique_genes, canonical_label) {
  dat |> 
    transmute(
      gene_symbol,
      selection_type,
      "{canonical_label}" := gene_symbol %in% canonical$gene_symbol,
      `heat shock proteins` = gene_symbol %in% hsps$gene_symbol,
      `transcription factor` = gene_symbol %in% TFs,
      `stage-specific` = gene_symbol %in% unique_genes,
      `non-additive` = replace_na(padj.epi < 0.05, FALSE)) |> 
    pivot_longer(cols = -c(gene_symbol, selection_type),
                 names_to = "gene_set",
                 values_to = "member")
}

dat_sets <- bind_rows(
  "Stage 2" = label_gene_sets(maternal, canonical_maternal, mat_unique,
                        "canonical maternal"),
  "Stage 5" = label_gene_sets(zygotic, canonical_zygotic, zyg_unique,
                        "canonical zygotic"),
  .id = "stage")

# Fisher's exact tests ----
test_enrichment <- function(d, focal) {
  d <- d |> filter(selection_type %in% c("no detectable selection", focal))
  tab <- table(factor(d$member, levels = c(FALSE, TRUE)),
               factor(d$selection_type,
                      levels = c("no detectable selection", focal)))
  if (sum(tab[2, ]) == 0) {
    return(tibble(selection_type = focal,
                  n_set = 0L, n_class = sum(tab[, 2]),
                  or = NA_real_, lo = NA_real_, hi = NA_real_,
                  p_value = NA_real_))
  }
  ft <- fisher.test(tab)
  tibble(selection_type = focal,
         n_set = tab[2, 2],
         n_class = sum(tab[, 2]),
         or = unname(ft$estimate),
         lo = ft$conf.int[1],
         hi = ft$conf.int[2],
         p_value = ft$p.value)
}

res <- dat_sets |> 
  nest(.by = c(stage, gene_set)) |> 
  mutate(fit = map(data, \(d) bind_rows(test_enrichment(d, "directional"),
                                        test_enrichment(d, "stabilizing")))) |> 
  select(-data) |> 
  unnest(fit) |> 
  mutate(padj = p.adjust(p_value, method = "BH")) |> 
  mutate(selection_type = factor(selection_type,
                                 levels = c("stabilizing", "directional")),
         gene_set = factor(gene_set,
                           levels = c("non-additive", "heat shock proteins",
                                      "transcription factor",
                                      "canonical zygotic", "canonical maternal",
                                      "stage-specific")))

res |> 
  arrange(stage, gene_set, selection_type) |> 
  print(n = Inf)

write_csv(res, here::here("output/v_test/summary/enrichment_odds_ratios.csv"))

# Parental direction ----

parental_dir <- bind_rows("Stage 2" = maternal,
                          "Stage 5" = zygotic,
                          .id = "stage") |> 
  filter(selection_type == "directional", !is.na(dir_dir))

parental_split <- parental_dir |> 
  summarise(.by = stage,
            n       = n(),
            sk_high = sum(dir_dir == "sk_high")) |> 
  mutate(test = map2(sk_high, n, \(x, n) broom::tidy(binom.test(x, n)))) |> 
  unnest(test)

hsp_split <- parental_dir |> 
  summarise(.by = stage,
            n_hsp  = sum(gene_symbol %in% hsps$gene_symbol),
            hsp_vt = sum(gene_symbol %in% hsps$gene_symbol &
                           dir_dir == "vt_high"),
            bg_vt  = mean(dir_dir == "vt_high")) |> 
  mutate(test = pmap(list(hsp_vt, n_hsp, bg_vt),
                     \(x, n, p) broom::tidy(binom.test(x, n, p = p)))) |> 
  unnest(test)

print(parental_split, n = Inf)
print(hsp_split, n = Inf)

# Stage comparison ----

stage_tally <- bind_rows("Stage 2" = maternal,
                         "Stage 5" = zygotic,
                         .id = "stage") |> 
  summarise(.by = stage,
            stabilizing = sum(sig_stab),
            directional = sum(sig_dir),
            neutral     = sum(!sig_stab & !sig_dir))

stage_or <- c("stabilizing", "directional") |> 
  set_names() |> 
  map(\(type) {
    m <- cbind(hit = stage_tally[[type]], neutral = stage_tally$neutral)
    rownames(m) <- stage_tally$stage
    broom::tidy(fisher.test(m))
  }) |> 
  list_rbind(names_to = "selection_type")

print(stage_tally)
print(stage_or, n = Inf)

# Forest plot ----
or_floor <- 1/32
or_ceiling <- 32

p_forest <- res |> 
  filter(gene_set != "non-additive") |> 
  mutate(or = pmin(pmax(or, or_floor), or_ceiling),
         lo = pmax(lo, or_floor),
         hi = pmin(hi, or_ceiling)) |> 
  ggplot(aes(x = or, y = gene_set, color = selection_type)) +
  geom_vline(xintercept = 1, color = "grey20") +
  geom_linerange(aes(xmin = lo, xmax = hi,
                     alpha = padj < 0.05,
                     group = selection_type),
                 position = position_dodge(width = 0.6),
                 linewidth = 0.5) +
  geom_point(aes(shape = padj < 0.05,
                 alpha = padj < 0.05,
                 group = selection_type),
             position = position_dodge(width = 0.6),
             size = 2.2,
             fill = "white") +
  scale_x_continuous(transform = "log2",
                     limits = c(or_floor, or_ceiling),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Odds ratio (± 95% C.I.)") +
  scale_color_manual(values = c("stabilizing" = colors_selection[2],
                                "directional" = colors_selection[1])) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21)) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.55)) +
  facet_wrap(~ stage, ncol = 1, scales = "free_y") +
  guides(color = guide_legend(reverse = TRUE),
         shape = "none",
         alpha = "none") +
  labs(title = "Enrichment of curated gene sets in each selection class") +
  theme_minimal(base_size = 9) +
  theme(axis.title.y = element_blank(),
        axis.title.x = element_text(margin = margin(t = 5)),
        plot.title.position = "plot",
        plot.title = element_text(size = 10, hjust = 0.5),
        legend.title = element_blank(),
        legend.position = "right",
        legend.margin = margin(0, 0, 0, 0),
        legend.box.spacing = unit(4, "pt"),
        legend.key.size = unit(9, "pt"),
        panel.spacing = unit(5, "pt"),
        plot.margin = margin(4, 6, 4, 2),
        strip.text = element_text(size = 10,
                                  margin = margin(b = 2)))

ggsave(
  here::here("output/figs/v_test/enrichment.pdf"),
  p_forest,
  height = 3.3,
  width = 4.2,
  units = "in"
)
ggsave(
  here::here("output/figs/v_test/enrichment.png"),
  p_forest,
  height = 3.3,
  width = 4.2,
  units = "in",
  dpi = 300
)

p_forest_nonadd <- res |> 
  filter(gene_set == "non-additive" & stage == "Stage 2") |> 
  mutate(or = pmin(pmax(or, or_floor), or_ceiling),
         lo = pmax(lo, or_floor),
         hi = pmin(hi, or_ceiling)) |> 
  ggplot(aes(x = or, y = selection_type, color = selection_type)) +
  geom_vline(xintercept = 1, color = "grey20") +
  geom_linerange(aes(xmin = lo, xmax = hi,
                     alpha = padj < 0.05),
                 linewidth = 0.7) +
  geom_point(aes(shape = padj < 0.05,
                 alpha = padj < 0.05),
             size = 3.1,
             fill = "white") +
  scale_x_continuous(transform = "log2",
                     limits = c(or_floor, or_ceiling),
                     breaks = c(1/16, 0.25, 1, 4, 16),
                     labels = c("1/16", "1/4", "1", "4", "16"),
                     name = "Odds ratio (\u00b1 95% C.I.)") +
  scale_color_manual(values = c("stabilizing" = colors_selection[2],
                                "directional" = colors_selection[1])) +
  scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 21)) +
  scale_alpha_manual(values = c(`TRUE` = 1, `FALSE` = 0.55)) +
  guides(color = "none", shape = "none", alpha = "none") +
  labs(title = "Non-additive genes, stage 2") +
  theme_minimal(base_size = 12) +
  theme(axis.title.y = element_blank(),
        plot.title = element_text(size = 13, hjust = 0.5))

saveRDS(p_forest_nonadd, here::here("output/figs/panels/p_forest_nonadd.rds"))

# Save panels for the final figures ----
saveRDS(p_forest, here::here("output/figs/panels/p_forest.rds"))
