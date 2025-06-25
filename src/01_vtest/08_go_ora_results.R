# ------------------------------------------------------------------------------
# Gene ontology overrepresentation results
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

# Load data
go <- fs::dir_ls(here::here("output/go/results/"), 
                   recurse = TRUE, 
                   regexp = "/enrichment_results.*\\.txt$") |> 
  set_names() |> 
  map_dfr(read_tsv, .id = "filepath") |> 
  mutate(group = fs::path_file(fs::path_dir(filepath))) |> 
  select(-filepath) |> 
  mutate(stage = ifelse(str_detect(group, "maternal"), 
                        "maternal", "zygotic")) |> 
  mutate(h2 = ifelse(str_detect(group, "h2_1"),
                     "H^2==1", "H^2==estimated")) |> 
  mutate(filt = ifelse(str_detect(group, "filt"),
                       TRUE, FALSE))

# Save compiled results
saveRDS(
  go, 
  here::here("output/go/results/go_ora_results_combined.rds")
)
write_csv(
  go, 
  here::here("output/go/results/go_ora_results_combined.csv")
)
  

# Plot go results
go |> 
  mutate(stage_filt = case_when(stage == "maternal" ~ "maternal",
                                stage == "zygotic" & !filt ~ "zygotic[all]",
                                stage == "zygotic" & filt ~ "zygotic[filt.]")) |> 
  ggplot(aes(x = enrichmentRatio,
             y = fct_reorder(description, enrichmentRatio, .desc = FALSE),
             size = size,
             fill = FDR)) +
  geom_point(shape = 21) +

  scale_x_continuous(limits = c(1, NA),
                     name = "Enrichment ratio") +
  scale_fill_gradient(low = "firebrick", high = "grey90",
                      limits = c(0, 0.1)) +
  theme_bw() +
  labs(size = "Gene set\nsize") + 
  facet_grid(stage_filt ~ h2, 
             scales = "free_y", 
             space  = "free_y",
             labeller = label_parsed) +
  theme(panel.spacing = unit(1, "lines"),
        strip.text.y = element_text(angle = 0),
        axis.title.y = element_blank())


ggsave(
  here::here("output/figs/go/sf_go.pdf"),
  width = 8,
  height = 4,
  units = "in"
)
ggsave(
  here::here("output/figs/go/sf_go.png"),
  width = 8,
  height = 4,
  units = "in"
)
