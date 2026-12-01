# ------------------------------------------------------------------------------
# Put together the final figures for publication from panels saved earlier
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(tidyverse)

panel <- function(x) {
  readRDS(here::here("output/figs/panels", paste0(x, ".rds")))
}

save_fig <- function(plot, n, width, height, supp = FALSE,
                     exts = c("pdf", "png")) {
  stem <- if (supp) "figure_s%02d.%s" else "figure_%02d.%s"
  for (ext in exts) {
    ggsave(
      here::here("output/figs/final", sprintf(stem, n, ext)),
      plot,
      width = width,
      height = height,
      units = "in",
      dpi = 300,
      bg = "white"
    )
  }
}

# Figure 1. Crossing design and the variance test ------------------------------
schematic <- function(file, title) {
  ggplot() +
    cowplot::draw_image(here::here("output/figs/panels", file),
                        x = 0, y = 0, width = 1, height = 1) +
    coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
    labs(title = paste0("      ", title)) +
    theme_void(base_size = 11) +
    theme(plot.title = element_text(hjust = 0,
                                    margin = margin(t = 0, b = 5.5)))
}

figure_01 <- cowplot::plot_grid(
  cowplot::plot_grid(
    schematic("crossing_schematic_a.png", "Stage 2 expression"),
    schematic("crossing_schematic_b.png", "Stage 5 expression"),
    ncol = 2,
    labels = c("A", "B")
  ),
  panel("sf_concept"),
  ncol = 1,
  rel_heights = c(4.37, 5.2)
)

save_fig(figure_01, 1, width = 7, height = 9.57,
         exts = c("pdf", "png", "svg"))

# Figure 2. Sample clustering and the selection landscape ----------------------
figure_02 <- cowplot::plot_grid(
  cowplot::plot_grid(
    panel("p_pca_filt"),
    panel("p_sig_bars"),
    ncol = 2,
    labels = c("A", "B"),
    label_size = 18
  ),
  cowplot::plot_grid(
    panel("p_mdr_call"),
    panel("p_dir_dentisty"),
    ncol = 2,
    labels = c("C", "D"),
    label_size = 18
  ),
  ncol = 1,
  rel_heights = c(1, 1.5)
)

save_fig(figure_02, 2, width = 11, height = 10)

# Figure 3. Enrichment ---------------------------------------------------------
figure_03 <- panel("p_forest")

save_fig(figure_03, 3, width = 4.2, height = 3.3)

# Figure 4. Canonical development genes & transcription factors ----------------
figure_04 <- cowplot::plot_grid(
  panel("p_zyg_stab"),
  panel("p_TFs_stab"),
  panel("p_TFs_dir"),
  nrow = 3,
  labels = c("A", "B", "C"),
  label_size = 18
)

save_fig(figure_04, 4, width = 7, height = 9)

# Figure 5. Heat shock proteins ------------------------------------------------
figure_05 <- cowplot::plot_grid(
  panel("hsp_mat"),
  panel("hsp_zyg"),
  nrow = 2,
  labels = c("A", "B"),
  label_size = 18
)

save_fig(figure_05, 5, width = 7, height = 6.5)

# Figure 6. Non-additive genetic effects ---------------------------------------
figure_06 <- cowplot::plot_grid(
  panel("p_epi_sk_vt"),
  panel("p_epi_genes"),
  nrow = 1,
  rel_widths = c(2, 1.5),
  labels = c("A", "B"),
  label_size = 18
)

save_fig(figure_06, 6, width = 7, height = 9)

# Figure 7. Germline defense ---------------------------------------------------
figure_07 <- cowplot::plot_grid(
  panel("p_gcn"),
  panel("p_b"),
  nrow = 2,
  labels = c("A", "B"),
  label_size = 18
)

save_fig(figure_07, 7, width = 7, height = 7,
         exts = c("pdf", "png", "svg"))

# Figure S1. Sequencing quality control ----------------------------------------
figure_s01 <- panel("sf_qc")

save_fig(figure_s01, 1, width = 7, height = 9.5, supp = TRUE)

# Figure S2. PCA, all samples --------------------------------------------------
figure_s02 <- panel("sf2")

save_fig(figure_s02, 2, width = 9, height = 4.5, supp = TRUE)

# Figure S3. Stage-specific PCA ------------------------------------------------
figure_s03 <- panel("sf3")

save_fig(figure_s03, 3, width = 7, height = 11, supp = TRUE)

# Figure S4. Sex assignment ----------------------------------------------------
figure_s04 <- panel("sf_sex")

save_fig(figure_s04, 4, width = 8, height = 3, supp = TRUE)

# Figure S5. Shared and stage-specific genes -----------------------------------
figure_s05 <- panel("sf_venns")

save_fig(figure_s05, 5, width = 9, height = 8, supp = TRUE,
         exts = c("pdf", "png", "svg"))

# Figure S6. Impact of the anomalous samples -----------------------------------
figure_s06 <- panel("sf_zyg_outliers")

save_fig(figure_s06, 6, width = 5, height = 11, supp = TRUE,
         exts = c("pdf", "png", "svg"))

# Figure S7. Effect size and significance of the variance test -----------------
figure_s07 <- panel("p_mdr_dist")

save_fig(figure_s07, 7, width = 6, height = 8, supp = TRUE)

# Figure S8. Gene ontology -----------------------------------------------------
figure_s08 <- panel("sf_go")

save_fig(figure_s08, 8, width = 8.5, height = 10, supp = TRUE)

# Figure S9. Non-additivity volcano plots --------------------------------------
figure_s09 <- panel("sf_epi_volcano")

save_fig(figure_s09, 9, width = 5, height = 8, supp = TRUE)

# Figure S10. Non-additive genetic effects -------------------------------------
figure_s10 <- cowplot::plot_grid(
  panel("p_forest_nonadd"),
  panel("p_epi_BC"),
  nrow = 2,
  rel_heights = c(1, 3),
  labels = c("A", ""),
  label_size = 18
)

save_fig(figure_s10, 10, width = 7, height = 9, supp = TRUE)

# Figure S11. Transposable element expression ----------------------------------
figure_s11 <- panel("sf_te")

save_fig(figure_s11, 11, width = 9, height = 7, supp = TRUE)

# Between-stage variance comparison, not currently in the figure set -----------
# figure_s12 <- panel("sf_variance")
#
# save_fig(figure_s12, 12, width = 7, height = 7, supp = TRUE)
