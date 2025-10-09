# ------------------------------------------------------------------------------
# Shiny app with results
# TS O'Leary
# ------------------------------------------------------------------------------

# Load libraries
library(shiny)
library(shinyThings)
library(DT)
library(ggplot2)
library(ggbeeswarm)
library(colorspace)
library(dplyr)
library(here)

# Load data
dat_norm <- readRDS(here::here("data/processed/counts/dat_norm.rds"))
maternal <- readRDS(here::here("output/v_test/summary/maternal.rds"))
zygotic <- readRDS(here::here("output/v_test/summary/zygotic.rds"))
outlier_zygotic_samples <- readRDS(
  here::here("output/qc/outlier_zygotic_samples.rds")
)

# Define genotype colors
genotype_levels <- c("St. Kitts", "F2", "Vermont")
colors_genotypes <- c(
  "#FFD100", 
  colorspace::desaturate("#8a8c1a", amount = 0.5),
  "#154734"
)

# Switch-style radio buttons
shinyThings::radioSwitchButtons_default_style(selected_background = "#00589a")

ui <- navbarPage(
  title = "Variance Test Results",
  id = "navbar",
  tabPanel(
    "Results",
    fluidPage(
      sidebarLayout(
        sidebarPanel(
          shinyThings::radioSwitchButtons(
            inputId = "result_stage",
            label = "Stage",
            choices = c("maternal", "zygotic"),
            selected = "maternal"
          ),
          conditionalPanel(
            condition = "input.result_stage == 'zygotic'",
            checkboxInput("include_outliers", "Include outliers", FALSE)
          ),
          plotOutput("results_gene_plot", height = "300px")
        ),
        mainPanel(
          DTOutput("results_table")
        )
      )
    )
  ),
  tabPanel(
    "Plot multiple genes",
    fluidPage(
      sidebarLayout(
        sidebarPanel(
          shinyThings::radioSwitchButtons(
            inputId = "rand_stage",
            label = "Stage",
            choices = c("maternal", "zygotic"),
            selected = "maternal"
          ),
          shinyThings::radioSwitchButtons(
            inputId = "selection_type",
            label = "Selection type",
            choices = c("directional", "stabilizing"),
            selected = "directional"
          ),
          conditionalPanel(
            condition = "input.rand_stage == 'zygotic'",
            checkboxInput("rand_include_outliers", "Include outliers", FALSE)
          ),
          selectizeInput(
            inputId = "manual_genes",
            label = "Select genes (optional)",
            choices = NULL,
            multiple = TRUE,
            options = list(
              placeholder = 'Type to search genes...'
            )
          ),
          actionButton("resample", "Sample random sig. genes"),
          width = 3
        ),
        mainPanel(
          plotOutput("random_gene_plots", height = "600px", width = "100%")
        )
      )
    )
  )
)

server <- function(input, output, session) {
  rv <- reactiveValues(selectedGene = NULL)
  
  # Table data for Results
  table_data <- reactive({
    req(input$result_stage)
    df_raw <- if (input$result_stage == "maternal") {
      maternal
    } else {
      tmp <- zygotic
      if (!input$include_outliers) tmp <- filter(tmp, include_outliers == FALSE)
      tmp
    }
    df <- df_raw %>%
      { if (input$result_stage == "maternal") select(., gene, gene_symbol, selection_type,
                                                     med_par_spread, med_f2_spread, padj)
        else select(., gene, gene_symbol, include_outliers, selection_type,
                    med_par_spread, med_f2_spread, padj) } %>%
      arrange(padj) %>%
      mutate(across(c(med_par_spread, med_f2_spread, padj), ~signif(., 4)))
    df
  })
  
  output$results_table <- renderDT({
    datatable(table_data(), filter = "top", selection = "single",
              options = list(pageLength = 25))
  })
  
  observeEvent(input$results_table_rows_selected, {
    sel <- input$results_table_rows_selected
    if (length(sel)) rv$selectedGene <- table_data()$gene_symbol[sel]
  })
  
  output$results_gene_plot <- renderPlot({
    req(rv$selectedGene)
    df <- dat_norm %>%
      filter(stage == input$result_stage,
             gene_symbol == rv$selectedGene)
    if (input$result_stage == "zygotic" && !input$include_outliers) {
      df <- filter(df, !(sample %in% outlier_zygotic_samples))
    }
    df <- mutate(df, genotype = factor(genotype, levels = genotype_levels))
    ggplot(df, aes(x = genotype, y = counts, fill = genotype)) +
      geom_boxplot(alpha = .75, size = .6, outlier.shape = NA) +
      ggbeeswarm::geom_beeswarm(shape = 21, size = 6, cex = 3, alpha = .8) +
      scale_fill_manual(values = colors_genotypes) +
      scale_y_continuous(name = "Normalized counts") +
      scale_x_discrete(labels = c("St. Kitts", expression(F[2]), "Vermont")) +
      theme_minimal(base_size = 16) +
      theme(legend.position = "none",
            plot.title = element_text(face = "italic"),
            axis.title.x = element_blank()) +
      labs(title = rv$selectedGene)
  })
  
  # Manual gene selector choices
  observeEvent(input$rand_stage, {
    genes <- if (input$rand_stage == "maternal") maternal$gene_symbol else zygotic$gene_symbol
    updateSelectizeInput(session, "manual_genes",
                         choices = sort(unique(genes)), server = TRUE)
  }, ignoreInit = FALSE)
  
  observeEvent(input$resample, {
    updateSelectizeInput(session, "manual_genes", selected = character(0))
  })
  
  random_genes <- eventReactive(input$resample, {
    tbl <- if (input$rand_stage == "maternal") maternal else zygotic
    sig_col <- if (input$selection_type == "directional") "sig_dir" else "sig_stab"
    tbl %>% filter(.data[[sig_col]] == TRUE) %>% pull(gene_symbol) %>% unique() %>%
      sample(min(12, length(.)))
  }, ignoreNULL = FALSE)
  
  gene_set <- reactive({
    if (!is.null(input$manual_genes) && length(input$manual_genes) > 0) input$manual_genes else random_genes()
  })
  
  output$random_gene_plots <- renderPlot({
    genes <- gene_set()
    req(genes)
    df <- dat_norm %>% filter(stage == input$rand_stage,
                              gene_symbol %in% genes)
    if (input$rand_stage == "zygotic" && !input$rand_include_outliers) {
      df <- filter(df, !(sample %in% outlier_zygotic_samples))
    }
    # Build summary table for facet labels, filtered by outliers if zygotic
    summary_tbl <- if (input$rand_stage == "maternal") {
      maternal
    } else {
      tmp <- zygotic
      if (!input$rand_include_outliers) tmp <- filter(tmp, include_outliers == FALSE)
      tmp
    }
    # Ensure only one row per gene_symbol
    summary_tbl <- summary_tbl %>%
      group_by(gene_symbol) %>%
      summarize(selection_type = first(selection_type), .groups = "drop")
    # Join for annotation (many-to-one)
    df <- left_join(df, summary_tbl, by = "gene_symbol")
    df <- mutate(df,
                 genotype = factor(genotype, levels = genotype_levels),
                 gene_label = factor(paste0(gene_symbol, " (", selection_type, ")"),
                                     levels = paste0(genes, " (",
                                                     summary_tbl$selection_type[match(genes, summary_tbl$gene_symbol)],")"))
    )
    ggplot(df, aes(x = genotype, y = counts, fill = genotype)) +
      geom_boxplot(alpha = .75, size = .8, outlier.shape = NA) +
      ggbeeswarm::geom_beeswarm(shape = 21, size = 3, cex = 3, alpha = .85) +
      scale_fill_manual(values = colors_genotypes) +
      scale_y_continuous(name = "Normalized counts") +
      scale_x_discrete(labels = c("St. Kitts", expression(F[2]), "Vermont")) +
      facet_wrap(~gene_label, ncol = 4, scales = "free_y") +
      theme_bw(base_size = 16) +
      theme(legend.position = "none",
            axis.title.x = element_blank(),
            strip.text = element_text(face = "italic"))
  })
}

shinyApp(ui, server)
