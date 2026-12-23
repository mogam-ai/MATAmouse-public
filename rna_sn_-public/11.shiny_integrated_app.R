# Ensure working directory has Data/ folder (support running from subfolder)
if (!dir.exists("Data") && dir.exists("../Data")) setwd("..")

library(shiny)
library(shinyjs)
library(DT)
library(shinydashboard)
library(tidyverse)
library(plotly)
library(heatmaply)
library(data.table)
library(readxl)

# Load pre-computed Bulk DEG data (same as Bulk app)
load('Data/DEG_results_hb.Rdata') # deg.full.df
load('Data/gene_info.Rdata')        # ginfo1
ginfo2 <- ginfo1[!is.na(ginfo1$Symbol), ]

# Define UI
ui <- dashboardPage(
  title = "MATAmouse - Integrated RNA-seq",
  skin = "blue",
  dashboardHeader(title = span(img(src = "assets/logo.png", height = "40px", style = "margin-right: 8px; vertical-align: middle;"), "MATAmouse"), titleWidth = 260),
  
  dashboardSidebar(
    width = 260,
    sidebarMenu(
      menuItem("Data Summary", tabName = "data_summary", icon = icon("table-list")),
      menuItem("Heatmap for DEGs", tabName = "deg_heatmap", icon = icon("table-cells"))
    )
  ),
  
  dashboardBody(
    useShinyjs(),
    tags$head(
      tags$style(HTML("    :root{
      --bg: #F6F8FB;
      --panel: #FFFFFF;
      --text: #121417;
      --muted: #6B7280;
      --border: #E6EAF0;
      --primary: #1F6FEB;
      --primary-2: #0B5BD3;
      --shadow: 0 8px 24px rgba(18, 20, 23, 0.06);
      --radius: 16px;
    }

    body{
      font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, 'Apple SD Gothic Neo', 'Noto Sans KR', sans-serif;
      background: var(--bg);
      color: var(--text);
    }
    .content-wrapper, .right-side { background: var(--bg); padding-top: 50px; }
    .main-header { position: fixed !important; width: 100%; z-index: 1030; }

    .main-header .navbar{
      background: var(--panel) !important;
      border-bottom: 1px solid var(--border) !important;
      box-shadow: none !important;
    }
    .main-header .logo{
      background: var(--panel) !important;
      border-bottom: 1px solid var(--border) !important;
      color: var(--text) !important;
      font-weight: 700;
      letter-spacing: -0.2px;
    }
    .main-header .logo:hover{ background: var(--panel) !important; }

    .main-sidebar{
      background: var(--panel) !important;
      border-right: 1px solid var(--border);
      box-shadow: none;
      position: fixed !important;
      height: 100vh;
      overflow-y: auto;
    }
    .sidebar-menu > li > a{
      color: var(--muted) !important;
      padding: 12px 18px;
      border-left: 3px solid transparent;
      font-weight: 500;
    }
    .sidebar-menu > li.active > a,
    .sidebar-menu > li > a:hover{
      background: rgba(31,111,235,0.06) !important;
      color: var(--primary) !important;
      border-left-color: var(--primary) !important;
    }

    .page{
      max-width: 1200px;
      margin: 0 auto;
    }

    .hero{
      padding: 26px 20px 32px 0px;
    }
    .hero-inner{
      max-width: 1200px;
      margin-left: 0;
      margin-right: auto;
    }
    .hero-title{
      font-size: 44px;
      font-weight: 800;
      letter-spacing: -1px;
      line-height: 1.05;
      margin: 0;
    }
    .hero-subtitle{
      margin-top: 10px;
      font-size: 16px;
      color: var(--muted);
    }
    .hero-meta{
      margin-top: 14px;
      display: flex;
      gap: 10px;
      flex-wrap: wrap;
    }
    .pill{
      display: inline-block;
      padding: 6px 10px;
      border: 1px solid var(--border);
      border-radius: 999px;
      background: var(--panel);
      color: var(--muted);
      font-size: 12px;
      font-weight: 600;
    }

    .box{
      background: var(--panel);
      border: 1px solid var(--border);
      border-radius: var(--radius);
      box-shadow: var(--shadow);
      margin-bottom: 18px;
    }
    .box-header{
      border-bottom: 1px solid var(--border);
      padding: 14px 16px;
      background: var(--panel);
      border-top-left-radius: var(--radius);
      border-top-right-radius: var(--radius);
    }
    .box-title{
      font-weight: 600;
      color: var(--text);
      font-size: 14px;
      letter-spacing: -0.2px;
    }
    .box.box-primary > .box-header .box-title{
    color: #ffffff !important;
    }
    .box-body{ padding: 14px 16px; }

    .btn{
      border-radius: 12px;
      font-weight: 700;
      border: 1px solid transparent;
      padding: 9px 14px;
    }
    .btn-primary{
      background: var(--primary) !important;
      color: #fff !important;
    }
    .btn-primary:hover{
      background: var(--primary-2) !important;
      color: #fff !important;
    }

    .form-control, .selectize-input{
      border: 1px solid var(--border) !important;
      border-radius: 12px !important;
      box-shadow: none !important;
    }
    .form-control:focus, .selectize-input.focus{
      border-color: rgba(31,111,235,0.55) !important;
      box-shadow: 0 0 0 4px rgba(31,111,235,0.10) !important;
    }

    #logfc_scale { text-align: center !important; }
    [for='logfc_scale'] { text-align: center !important; width: 100%; }

    .nav-tabs > li > a{ color: var(--muted) !important; font-weight: 700; }
    .nav-tabs > li.active > a,
    .nav-tabs > li.active > a:focus,
    .nav-tabs > li.active > a:hover{ color: var(--text) !important; }

    .table > thead > tr > th{
      background: #F3F6FA !important;
      border-bottom: 1px solid var(--border) !important;
      font-weight: 800;
      color: var(--text);
    }

    .box.no-header {
        border-top: 4px solid var(--primary) !important;
    }
    .content{ padding-top: 0px; }
    .progress-container { padding: 10px; margin-top: 10px; color: #e53e3e; font-weight: 600; font-size: 13px; }
    .js-plotly-plot .plotly text { font-family: -apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, 'Apple SD Gothic Neo', 'Noto Sans KR', sans-serif !important; }
    #shiny-notification-panel { top: 50%; bottom: unset; left: calc(50% + 130px); transform: translate(-50%, -50%); right: unset; width: auto; }
    "))
      ,tags$script(HTML("
$(document).ready(function() {
  $('input[type=number]').each(function() { this.dataset.defaultVal = this.value; });
});
$(document).on('input change', 'input[type=number]', function() {
  var val = this.value;
  if (val === '' || isNaN(parseFloat(val))) {
    this.value = this.dataset.defaultVal || this.defaultValue || 0;
    $(this).trigger('change');
  }
});
"))
    ),
    
    div(class = "hero",
        div(class = "hero-inner",
            div(class = "hero-title", "Integrated RNA-seq Data"),
            div(class = "hero-subtitle", "Cross-model transcriptome comparison")
        )
    ),
    tabItems(
      # Data Summary Tab
      tabItem(tabName = "data_summary",
              fluidRow(
                box(title = "Bulk RNA-seq Data Distribution", status = "primary", solidHeader = TRUE, width = 6,
                    plotlyOutput("bulk_sunburst", height = "600px")),
                box(title = "Single nucleus RNA-seq Data Distribution", status = "primary", solidHeader = TRUE, width = 6,
                    plotlyOutput("scrna_sunburst", height = "600px"))
              ),
              fluidRow(
                box(title = "Available Data in MATAmouse Integrated",
                    status = "primary", solidHeader = TRUE, width = 12,
                    DT::dataTableOutput("data_summary_table"),
                    tags$p(style = "margin-top: 10px; font-size: 11px; color: #666; padding-top: 8px;",
                           "GA: Gastrocnemius | TA: Tibialis anterior | SOL: Soleus | DP: Diaphragm | EDL: Extensor digitorum longus"))
              )
      ),
      
      # Heatmap for DEGs Tab
      tabItem(tabName = "deg_heatmap",
              # Options Box
              fluidRow(
                column(12,
                       actionButton("show_dataset_info_btn", "Dataset Info", 
                                    icon = icon("info-circle"),
                                    class = "btn-primary", style = "margin-bottom: 10px;"),
                       span("Click to view/hide dataset information", style = "margin-left: 10px; color: #888; font-size: 13px;"),
                       div(id = "dataset_info_panel", style = "display: none;",
                           box(title = NULL, width = 12,
                               DTOutput("selected_datasets_table")))
                )
              ),
              
              fluidRow(
                box(title = "DEG Heatmap Options", status = "primary", solidHeader = TRUE, width = 12,
                    fluidRow(
                      column(3, selectInput("data_type", "Data Type:",
                                            choices = c("All" = "All", "Bulk" = "Bulk", "snRNA-seq" = "snRNA-seq"))),
                      column(3, selectInput("deg_dataset", "Dataset:", choices = NULL, multiple = TRUE)),
                      column(3, selectInput("celltype", "Cell Type:", choices = c("All"), selected = "All", multiple = TRUE))
                    ),
                    div(style = "border-top: 2px solid #ddd; margin: 15px 0;"),
                    fluidRow(
                      column(3, radioButtons("gene_input_method", "Gene Input:",
                                             choices = list("Top Differentially Expressed Genes" = "auto",
                                                            "Manual Gene List" = "manual",
                                                            "Upload Gene File" = "upload",
                                                            "Genes in Selected Gene Set" = "pathway"), selected = "auto")),
                      column(6, conditionalPanel(condition = "input.gene_input_method == 'auto'",
                                                 fluidRow(
                                                   column(4, numericInput("top_genes", "Number of Top DEGs:",
                                                                          value = 20, min = 5, max = 100, step = 5)),
                                                   column(4, numericInput("pval_threshold", "Adj.P-value Threshold:",
                                                                          value = 0.05, min = 0.001, max = 0.1, step = 0.01)),
                                                   column(4, numericInput("logfc", "|Log2FC| Threshold:",
                                                                          value = 1, min = 0, max = 5, step = 0.1))
                                                 )),
                             conditionalPanel(condition = "input.gene_input_method == 'manual'",
                                              textAreaInput("manual_genes", "Gene Symbols (Click 'Validate Genes' before generating the heatmap):",
                                                            placeholder = "Examples: Actb, Gapdh, Myh1", height = "80px")),
                             conditionalPanel(condition = "input.gene_input_method == 'upload'",
                                              fileInput("gene_file", "Gene List File (.txt) (Click 'Validate Genes' before generating the heatmap): ", accept = c(".txt"))),
                             conditionalPanel(condition = "input.gene_input_method == 'pathway'",
                                              selectizeInput("heatmap_pathways", "Gene Set:",
                                                             choices = NULL, multiple = FALSE,
                                                             options = list(maxOptions = 20000,
                                                                            placeholder = "Select a C2 or Hallmark gene set")),
                                              fluidRow(
                                                column(4, numericInput("pathway_top_genes", "Number of Top DEGs:", value = 20, min = 5, max = 100, step = 5)),
                                                column(4, numericInput("pathway_pval_threshold", "Adj.P-value Threshold:", value = 0.05, min = 0.001, max = 0.1, step = 0.001)),
                                                column(4, numericInput("pathway_logfc", "|Log2FC| Threshold:", value = 1, min = 0, max = 5, step = 0.1))
                                              ))),
                      column(3, conditionalPanel(condition = "input.gene_input_method == 'manual' || input.gene_input_method == 'upload'",
                                                 actionButton("validate_genes_btn", "Validate Genes", icon = icon("check"),
                                                              class = "btn-primary", style = "margin-top: 25px;")))
                    ),
                    conditionalPanel(condition = "input.gene_input_method == 'manual' || input.gene_input_method == 'upload'",
                                     fluidRow(
                                       column(12, uiOutput("gene_validation_info"))
                                     )),
                    div(style = "border-top: 2px solid #ddd; margin: 15px 0;"),
                    fluidRow(
                      column(6, actionButton("generate_heatmap_btn", "Generate Heatmap", icon = icon("chart-column"),
                                             class = "btn-primary", style = "margin: 10px 0;"))
                    ),
                    div(id = "heatmap_progress", class = "progress-container", style = "display: none;",
                        "Generating heatmap, this may take a few moments...")
                )
              ),
              
              # 보라색 요약 + 초록색 legend (별도 row)
              fluidRow(
                box(width = 12, solidHeader = FALSE,
                    uiOutput("dataset_selection_info"),
                    div(style = "margin-top: 15px;",
                        div(style = "background: linear-gradient(135deg, #28a745 0%, #20c997 100%); color: white; padding: 15px; border-radius: 8px; margin-bottom: 15px;",
                            h5("\U0001f52c Cell Type Legend", style = "margin: 0 0 15px 0; font-size: 16px;"),
                            p("Reference for cell type abbreviations used in heatmap row names:",
                              style = "margin: 0 0 10px 0; font-size: 12px; opacity: 0.9;"),
                            fluidRow(
                              column(6,
                                     div(style = "background: rgba(255,255,255,0.15); padding: 10px; border-radius: 5px;",
                                         tags$ul(style = "margin: 0; padding-left: 20px; font-size: 13px; line-height: 1.6;",
                                                 tags$li(HTML("<strong>Type I/IIA/IIB/IIX:</strong> Myonuclei subtypes")),
                                                 tags$li(HTML("<strong>MuSC:</strong> Muscle stem cell")),
                                                 tags$li(HTML("<strong>MTJ:</strong> Myotendinous junction")),
                                                 tags$li(HTML("<strong>NMJ:</strong> Neuromuscular junction")),
                                                 tags$li(HTML("<strong>Tenocyte:</strong> Tenocyte")),
                                                 tags$li(HTML("<strong>Pericyte:</strong> Pericyte")),
                                                 tags$li(HTML("<strong>EC:</strong> Endothelial cell"))
                                         )
                                     )
                              ),
                              column(6,
                                     div(style = "background: rgba(255,255,255,0.15); padding: 10px; border-radius: 5px;",
                                         tags$ul(style = "margin: 0; padding-left: 20px; font-size: 13px; line-height: 1.6;",
                                                 tags$li(HTML("<strong>FB:</strong> Fibroblast")),
                                                 tags$li(HTML("<strong>SMC:</strong> Smooth muscle cell")),
                                                 tags$li(HTML("<strong>MAC:</strong> Macrophage")),
                                                 tags$li(HTML("<strong>LymphEC:</strong> Lymphatic endothelial cell")),
                                                 tags$li(HTML("<strong>Adipocyte:</strong> Adipocyte")),
                                                 tags$li(HTML("<strong>Catabolic:</strong> Catabolic myonuclei")),
                                                 tags$li(HTML("<strong>Denervated:</strong> Denervated myonuclei"))
                                         )
                                     )
                              )
                            )
                        )
                    )
                )
              ),
              
              # Heatmap Box
              fluidRow(
                box(title = "Interactive Differential Expression Heatmap", status = "primary", align = "center", solidHeader = TRUE, width = 12,
                    fluidRow(
                      column(12,
                             div(style = "background-color: #f8f9fa; padding: 15px; border-radius: 5px; margin-bottom: 15px; border-left: 4px solid #17a2b8;",
                                 h5("Heatmap Settings", style = "color: #1F6FEB; margin: 0 0 15px 0;"),
                                 fluidRow(
                                   column(3, selectInput("row_cluster_dist", "Distance Method (Gene):", selected = "Euclidean",
                                                         choices = c("None", "Spearman", "Pearson", "Euclidean"))),
                                   column(3, selectInput("col_cluster_dist", "Distance Method (Dataset):", selected = "Euclidean",
                                                         choices = c("None", "Spearman", "Pearson", "Euclidean"))),
                                   column(3, selectInput("heatmaply_colors", "Color Palette:",
                                                         choices = c("RdBu" = "RdBu", "RdPu"="RdPu", "viridis" = "viridis", "plasma" = "plasma", "Blues" = "Blues"),
                                                         selected = "RdBu")),
                                   column(3, numericInput("logfc_scale", "|Log2FC| Scale:", value = 2, min = 0.5, max = 5, step = 0.1))
                                 ),
                                 div(style = "border-top: 1px solid #dee2e6; margin: 15px 0 10px 0; padding-top: 15px;"),
                                 h5("Clustering Display", style = "color: #1F6FEB; margin: 0 0 10px 0;"),
                                 fluidRow(
                                   column(3, checkboxInput("show_gene_clustering", "Gene Dendrogram", value = TRUE)),
                                   column(3, checkboxInput("show_sample_clustering", "Dataset Dendrogram", value = TRUE)),
                                   column(3, checkboxInput("hide_gene_names", "Auto-hide Gene Names (>20)", value = TRUE)),
                                   column(3, radioButtons("side_color_type", "Color Bar:", choices = c("Model", "Cell Type"), selected = "Model", inline = TRUE))
                                 )
                             )
                      )
                    ),
                    div(style = "overflow-x: auto; overflow-y: auto; max-height: 1180px; width: 100%; padding-bottom: 8px;",
                        uiOutput("deg_heatmap_interactive_ui"))
                )
              )
      )
    )
  )
)

# Define server logic
www_path <- if (dir.exists("www")) "www" else if (dir.exists("../www")) "../www" else "www"
addResourcePath("assets", normalizePath(www_path, mustWork = FALSE))

server <- function(input, output, session) {
  
  model_abbr <- c(Dexamethasone = "dex", Cachexia = "cancer", Aging = "aging",
                  Denervation = "denerve", Cardiotoxin = "ctx", Disuse = "disuse")
  tissue_abbr <- c(Gastrocnemius = "GA", `Tibialis anterior` = "TA", Soleus = "SOL",
                   Diaphragm = "DP", `Extensor digitorum longus` = "EDL")
  add_abbr <- function(names, mapping) {
    sapply(names, function(n) { a <- mapping[trimws(n)]; if (!is.na(a)) paste0(n, " (", a, ")") else n }, USE.NAMES = FALSE)
  }
  
  unified_font <- list(family = "-apple-system, BlinkMacSystemFont, 'Segoe UI', Roboto, 'Apple SD Gothic Neo', 'Noto Sans KR', sans-serif")
  
  # Pathway name formatting
  term_exchange_df <- tryCatch(read.csv("Data/term_exchange.csv"), error = function(e) data.frame(orig = character(0), to = character(0)))
  pathway_bio_term_case <- setNames(term_exchange_df[,2], term_exchange_df[,1])
  
  title_case_word <- function(x) paste0(toupper(substr(tolower(x), 1, 1)), substr(tolower(x), 2, nchar(x)))
  
  format_bio_pathway_word <- function(word) {
    if (is.na(word) || !nzchar(word)) return(word)
    upper_word <- toupper(word)
    if (upper_word %in% names(pathway_bio_term_case)) return(unname(pathway_bio_term_case[upper_word]))
    if (grepl("^[A-Z0-9]+$", upper_word) && grepl("[0-9]", upper_word) && nchar(upper_word) <= 12) return(upper_word)
    if (upper_word %in% c("I", "II", "III", "IV", "V", "VI", "VII", "VIII", "IX", "X")) return(upper_word)
    title_case_word(word)
  }
  
  format_bio_pathway_token <- function(token) {
    if (is.na(token) || !nzchar(token)) return(token)
    pieces <- regmatches(token, gregexpr("[A-Za-z0-9]+|[^A-Za-z0-9]+", token, perl = TRUE))[[1]]
    paste0(vapply(pieces, function(piece) {
      if (grepl("^[A-Za-z0-9]+$", piece)) format_bio_pathway_word(piece) else piece
    }, character(1)), collapse = "")
  }
  
  # Pathway ID mapping (gs_name → new.id)
  pathway_id_mapping <- tryCatch({
    m <- read.csv("Data/C2_HM_ID_mapping.csv", stringsAsFactors = FALSE)
    setNames(m$new.id, m$gs_name)
  }, error = function(e) character(0))
  
  format_pathway_name <- function(pathway_names) {
    vapply(pathway_names, function(name) {
      name <- as.character(name)
      if (name %in% names(pathway_id_mapping)) return(pathway_id_mapping[[name]])
      if (grepl("^KEGG_", name)) { db <- "[KEGG]"; rest <- sub("^KEGG_", "", name) }
      else if (grepl("^WIKIPATHWAYS_|^WP_", name)) { db <- "[WP]"; rest <- sub("^WIKIPATHWAYS_|^WP_", "", name) }
      else if (grepl("^REACTOME_", name)) { db <- "[REACTOME]"; rest <- sub("^REACTOME_", "", name) }
      else if (grepl("^HALLMARK_", name)) { db <- "[HALLMARK]"; rest <- sub("^HALLMARK_", "", name) }
      else { db <- ""; rest <- name }
      rest <- gsub("_", " ", trimws(gsub("\\s+", " ", rest)))
      if (!nzchar(rest)) return(db)
      formatted <- paste(vapply(strsplit(rest, "\\s+")[[1]], format_bio_pathway_token, character(1)), collapse = " ")
      if (nzchar(db)) paste(db, formatted) else formatted
    }, character(1), USE.NAMES = FALSE)
  }
  
  # Pathway gene table for DEG heatmap
  heatmap_pathway_gene_table <- reactiveVal(NULL)
  load_heatmap_pathway_gene_table <- function() {
    tbl <- heatmap_pathway_gene_table()
    if (!is.null(tbl)) return(tbl)
    c2_path <- "Data/C2_pathway_2026.1.Hs.csv"
    hm_path <- "Data/H_pathway_2026.1.Hs.csv"
    c2_tbl <- if (file.exists(c2_path)) as.data.table(fread(c2_path)) else NULL
    hm_tbl <- if (file.exists(hm_path)) as.data.table(fread(hm_path)) else NULL
    tbl <- rbindlist(list(c2_tbl, hm_tbl), fill = TRUE)
    if (is.null(tbl) || nrow(tbl) == 0) return(NULL)
    # If gene_symbol column missing or has NAs, map from entrez_gene via gene_info.Rdata
    if ("entrez_gene" %in% names(tbl) && (!"gene_symbol" %in% names(tbl) || any(is.na(tbl$gene_symbol)))) {
      gi_path <- "Data/gene_info.Rdata"
      if (file.exists(gi_path)) {
        gi_env <- new.env(); load(gi_path, envir = gi_env)
        gi <- as.data.table(gi_env$ginfo1)[!is.na(Symbol) & !is.na(Entrez)]
        gi[, entrez_gene := as.character(Entrez)]
        tbl[, entrez_gene := as.character(entrez_gene)]
        if (!"gene_symbol" %in% names(tbl)) tbl[, gene_symbol := NA_character_]
        gi_map <- gi[, .(entrez_gene, .symbol = Symbol)]
        tbl <- merge(tbl, gi_map, by = "entrez_gene", all.x = TRUE)
        tbl[is.na(gene_symbol), gene_symbol := .symbol]
        tbl[, .symbol := NULL]
      }
    }
    tbl <- tbl[!is.na(gene_symbol) & nzchar(gene_symbol)]
    heatmap_pathway_gene_table(tbl)
    tbl
  }
  
  # Reactive values
  user_gene_list <- reactiveVal(NULL)
  gene_validation_results <- reactiveVal(NULL)
  
  # Reset validation + remove covered datasets when selection changes
  observeEvent(input$deg_dataset, {
    gene_validation_results(NULL)
    
    sel <- input$deg_dataset
    if (is.null(sel)) return()
    
    data <- filtered_data()
    deg_avail <- deg_datasets()
    if (is.null(data) || nrow(data) == 0 || length(deg_avail) == 0) return()
    
    available_studies <- intersect(names(deg_avail), data$MA_ID)
    mapping <- list(All = available_studies)
    for (model in unique(data[["Disease/treatment"]])) {
      model_studies <- intersect(data$MA_ID[data[["Disease/treatment"]] == model], available_studies)
      if (length(model_studies) > 0) mapping[[paste0(model, "_all")]] <- model_studies
    }
    
    group_keys <- intersect(sel, names(mapping))
    individual <- setdiff(sel, names(mapping))
    clean_sel <- sel
    
    if ("All" %in% group_keys) {
      clean_sel <- "All"
    } else if (length(group_keys) > 0 && length(individual) > 0) {
      covered <- unique(unlist(mapping[group_keys]))
      clean_sel <- c(group_keys, setdiff(individual, covered))
    }
    
    if (!identical(sort(clean_sel), sort(sel))) {
      updateSelectInput(session, "deg_dataset", selected = clean_sel)
    }
    # Update celltype choices based on selected datasets
    resolved <- unique(unlist(mapping[intersect(clean_sel, names(mapping))]))
    resolved <- unique(c(resolved, intersect(clean_sel, available_studies)))
    all_ct <- character(0)
    for (sid in resolved) {
      if (sid %in% names(deg_avail) && "celltype" %in% colnames(deg_avail[[sid]])) {
        all_ct <- c(all_ct, unique(deg_avail[[sid]]$celltype))
      }
    }
    all_ct <- sort(unique(all_ct[!is.na(all_ct) & all_ct != ""]))
    if (identical(input$data_type, "snRNA-seq")) all_ct <- setdiff(all_ct, "Bulk")
    default_selected <- if (identical(input$data_type, "Bulk")) "Bulk" else "All"
    updateSelectInput(session, "celltype", choices = c("All", all_ct), selected = default_selected)
  }, ignoreInit = TRUE)
  deg_datasets <- reactiveVal(list())
  processed_deg_data <- reactiveVal(NULL)
  
  # Validate |log2FC| threshold in real-time
  observeEvent(input$logfc, {
    if (!is.null(input$logfc) && input$logfc <= 0) {
      updateNumericInput(session, "logfc", value = 0.5)
      showNotification("\u26a0\ufe0f |Log2FC| threshold must be > 0. Reset to 0.5.", type = "warning")
    }
  })
  
  observeEvent(input$logfc_scale, {
    if (!is.null(input$logfc_scale) && input$logfc_scale <= 0) {
      updateNumericInput(session, "logfc_scale", value = 0.5)
      showNotification("\u26a0\ufe0f |Log2FC| Scale must be > 0. Reset to 0.5.", type = "warning")
    }
  })
  
  # Load data summary
  sample_info_data <- reactive({
    sdata <- read_excel("Data/Metatable.xlsx")
    sdata <- sdata[sdata$Use == 1, c(1:8, which(colnames(sdata) %in% c("Mouse Strain", "Intervention Duration")))]
    as.data.table(sdata)
  })
  
  # Filter data by type
  filtered_data <- reactive({
    data <- sample_info_data()
    if (input$data_type == "All") return(data)
    data[data[["Data type"]] == input$data_type, ]
  })
  
  # Create sunburst chart function
  create_sunburst_chart <- function(data, data_type_filter, title) {
    filtered_data <- data[data[["Data type"]] == data_type_filter, ]
    
    if (nrow(filtered_data) == 0) {
      return(plot_ly() %>%
               add_annotations(text = paste("No", data_type_filter, "data<br>available"),
                               x = 0.5, y = 0.5, showarrow = FALSE,
                               font = list(size = 16, color = "gray")))
    }
    
    tissue_col <- if ("Tissue/cell" %in% colnames(filtered_data)) "Tissue/cell" else "Disease/treatment"
    model_col <- "Disease/treatment"
    
    data_agg <- filtered_data %>%
      group_by(!!sym(model_col), !!sym(tissue_col)) %>%
      summarise(n = n(), .groups = "drop") %>%
      as.data.frame()
    
    df <- bind_rows(
      data_agg %>%
        summarise(labels = "MATAmouse", n = sum(n), parents = "", ids = "MATAmouse"),
      data_agg %>%
        group_by(labels = !!sym(model_col)) %>%
        summarise(n = sum(n), parents = "MATAmouse", .groups = "drop") %>%
        mutate(ids = paste("MATAmouse", labels, sep = " - ")),
      data_agg %>%
        rename(parents = !!sym(model_col), labels = !!sym(tissue_col)) %>%
        mutate(
          parents = paste("MATAmouse", parents, sep = " - "),
          ids = paste(parents, labels, sep = " - ")
        )
    )
    
    # my_colors <- c(
    #   "Gastrocnemius" = "#F0E68C", "Quadriceps" = "#20B2AA",
    #   "Tibialis anterior" = "#FFA500", "Soleus" = "#98FB98",
    #   "Diaphragm" = "#87CEEB", "Hindlimb" = "#FFB6C1",
    #   "Skeletal muscle" = "#FFA07A", "C2C12" = "#FFB347",
    #   "Extensor digitorum longus" = "#DDA0DD",
    #   "Aging" = "#FF6B6B", "Cachexia" = "#4ECDC4",
    #   "Denervation" = "#45B7D1", "Dexamethasone" = "#96CEB4",
    #   "MATAmouse" = "#E8E8E8"
    # )
    
    my_colors <- c(
      "Gastrocnemius"              = "#F0E68C",
      "Gastrocnemius and plantaris" = "#B8860B",
      "Quadriceps"                 = "#20B2AA",
      "Tibialis anterior"          = "#FFA500",
      "Soleus"                     = "#98FB98",
      "Diaphragm"                  = "#87CEEB",
      "Hindlimb"                   = "#FFB6C1",
      "Hindlimb"                   = "#FF69B4",
      "Hindlimb stem cell"         = "#DB7093",
      "Skeletal muscle"            = "#FFA07A",
      "C2C12"                      = "#FFB347",
      "Extensor digitorum longus"  = "#DDA0DD",
      "Aging"                      = "#D62728",
      "Cachexia"                   = "#2CA02C",
      "Denervation"                = "#1F77B4",
      "Dexamethasone"              = "#FF9896",
      "Disuse"                     = "#E377C2",
      "Cardiotoxin"                = "#9467BD"
    )
    
    
    df$color <- unname(my_colors[as.character(df$labels)])
    df$color[is.na(df$color)] <- "#CCCCCC"
    
    # Calculate percentages
    df$percentage <- 0
    for (i in 1:nrow(df)) {
      if (df$parents[i] == "") {
        df$percentage[i] <- 100
      } else {
        parent_total <- df$n[df$ids == df$parents[i]]
        if (length(parent_total) > 0) {
          df$percentage[i] <- round((df$n[i] / parent_total) * 100, 1)
        }
      }
    }
    
    plot_ly(
      data = df,
      ids = ~ids,
      labels = ~labels,
      parents = ~parents,
      values = ~n,
      type = "sunburst",
      marker = list(colors = ~color),
      branchvalues = "total",
      textinfo = "label",
      textfont = list(
        family = unified_font$family,
        color = ifelse(df$labels %in% c("Aging", "Cachexia", "Denervation", "Dexamethasone", "Disuse", "Cardiotoxin"), "white", "black")
      ),
      hovertemplate = paste(
        '<b>%{label}</b>',
        '<br>in %{parent}: %{percentParent:.1%}',
        '<br>Count: %{value}',
        '<extra></extra>'
      )
    ) %>%
      layout(
        font = unified_font,
        title = "",
        margin = list(l = 50, r = 50, t = 50, b = 50)
      ) %>%
      config(displayModeBar = FALSE)
  }
  
  # Bulk RNA-seq sunburst chart
  output$bulk_sunburst <- renderPlotly({
    data <- sample_info_data()
    create_sunburst_chart(data, "Bulk", "Bulk RNA-seq Distribution")
  })
  
  # Single nucleus RNA-seq sunburst chart
  output$scrna_sunburst <- renderPlotly({
    data <- sample_info_data()
    create_sunburst_chart(data, "snRNA-seq", "Single nucleus RNA-seq Distribution")
  })
  
  # Data summary table
  output$data_summary_table <- renderDT({
    data <- copy(sample_info_data())
    setnames(data, c("Disease/treatment", "Data type"), c("Model", "Bulk/snRNA-seq"), skip_absent = TRUE)
    desired_cols <- c("Model", "MA_ID", "GSE/SRA ID", "Tissue/cell", "Sex", "Mouse Strain", "Intervention Duration", "Control description", "Model description", "Bulk/snRNA-seq")
    available_cols <- intersect(desired_cols, colnames(data))
    remaining_cols <- setdiff(colnames(data), c(available_cols, "Data type", "Stage"))
    data <- data[, c(available_cols, remaining_cols), with = FALSE]
    datatable(data, options = list(pageLength = 15, scrollX = TRUE, order = list(list(0, 'asc'))),
              rownames = FALSE, class = 'cell-border stripe hover', filter = "top")
  })
  
  # Load DEG datasets
  observe({
    data <- filtered_data()
    
    if (is.null(data) || !is.data.frame(data) || nrow(data) == 0) {
      deg_datasets(list())
      updateSelectInput(session, "deg_dataset", choices = character(0))
      updateSelectInput(session, "celltype", choices = "All")
      return()
    }
    
    deg_list <- list()
    
    # Build data type lookup
    dt_lookup <- setNames(data[["Data type"]], data$MA_ID)
    
    for (study_id in data$MA_ID) {
      deg_data <- tryCatch({
        is_bulk <- identical(dt_lookup[[study_id]], "Bulk")
        
        if (is_bulk) {
          # Load from pre-computed RData (same as Bulk app)
          deg_res <- deg.full.df[deg.full.df$MA_ID == study_id, ]
          if (nrow(deg_res) == 0) { NULL } else {
            deg_res <- as.data.table(deg_res)
            deg_res <- merge(deg_res, ginfo2, by = "Ensembl", all.x = FALSE)
            deg_res <- deg_res[!is.na(Symbol)]
            # Standardize to Integrative column names
            setnames(deg_res, c("log2FoldChange", "padj"), c("logFC", "adj_pvalue"), skip_absent = TRUE)
            if (!"celltype" %in% colnames(deg_res)) deg_res[, celltype := "Bulk"]
            if (!"pvalue" %in% colnames(deg_res)) deg_res[, pvalue := NA_real_]
            deg_res <- deg_res[, c("Symbol", "logFC", "pvalue", "adj_pvalue", "celltype"), with = FALSE]
            deg_res[!is.na(Symbol) & !is.na(logFC) & Symbol != ""]
          }
        } else {
          # Load from CSV (snRNA-seq)
          file_path <- paste0("Data/GSE_DEG_DATA/", study_id, ".csv")
          if (!file.exists(file_path)) { NULL } else {
            deg_data <- as.data.frame(fread(file_path))
            col_map <- c("log2FoldChange" = "logFC", "padj" = "adj_pvalue")
            for (old in names(col_map)) {
              if (old %in% colnames(deg_data) && !col_map[old] %in% colnames(deg_data))
                colnames(deg_data)[colnames(deg_data) == old] <- col_map[old]
            }
            req_cols <- c("Symbol", "logFC", "pvalue", "adj_pvalue", "celltype")
            missing_cols <- setdiff(req_cols, colnames(deg_data))
            if (length(missing_cols) > 0) { NULL } else {
              deg_data <- deg_data[, req_cols]
              deg_data$Symbol <- as.character(deg_data$Symbol)
              deg_data$logFC <- as.numeric(deg_data$logFC)
              deg_data$pvalue <- as.numeric(deg_data$pvalue)
              deg_data$adj_pvalue <- as.numeric(deg_data$adj_pvalue)
              deg_data$celltype <- as.character(deg_data$celltype)
              deg_data <- deg_data[!is.na(deg_data$Symbol) & !is.na(deg_data$logFC) & deg_data$Symbol != "", ]
              if (nrow(deg_data) == 0) NULL else deg_data
            }
          }
        }
      }, error = function(e) {
        warning(paste("Error loading", study_id, ":", e$message))
        NULL
      })
      
      if (!is.null(deg_data) && nrow(deg_data) > 0) {
        deg_list[[study_id]] <- deg_data
      }
    }
    
    deg_datasets(deg_list)
    
    # Update dataset choices
    if (length(deg_list) > 0) {
      choices <- c('All', paste0(unique(data[["Disease/treatment"]]), '_all'), names(deg_list))
      updateSelectInput(session, "deg_dataset", choices = choices,
                        selected = "Denervation_all")
    } else {
      updateSelectInput(session, "deg_dataset", choices = character(0))
    }
    
    # Update celltype choices
    all_celltypes <- character(0)
    for (dataset in deg_list) {
      if (is.data.frame(dataset) && "celltype" %in% colnames(dataset)) {
        all_celltypes <- c(all_celltypes, unique(dataset$celltype))
      }
    }
    celltype_choices <- c("All", sort(unique(all_celltypes[!is.na(all_celltypes) & all_celltypes != ""])))
    
    if (identical(input$data_type, "snRNA-seq")) {
      celltype_choices <- setdiff(celltype_choices, "Bulk")
    }
    
    if (identical(input$data_type, "Bulk")) {
      celltype_choices <- setdiff(celltype_choices, "All")
    }
    
    default_selected <- if (identical(input$data_type, "Bulk")) "Bulk" else "All"
    updateSelectInput(session, "celltype", choices = celltype_choices, selected = default_selected)
  })
  
  # Gene validation
  observeEvent(input$validate_genes_btn, {
    genes <- character(0)
    
    tryCatch({
      if (input$gene_input_method == "manual") {
        req(nzchar(input$manual_genes) || TRUE)
        gene_text <- trimws(input$manual_genes)
        if (gene_text == "") {
          updateTextAreaInput(session, "manual_genes", value = "Actb, Gapdh, Myh1")
          gene_text <- "Actb, Gapdh, Myh1"
        }
        
        if (grepl(",", gene_text)) {
          genes <- unlist(strsplit(gene_text, ","))
        } else if (grepl(";", gene_text)) {
          genes <- unlist(strsplit(gene_text, ";"))
        } else if (grepl("\n", gene_text)) {
          genes <- unlist(strsplit(gene_text, "\n"))
        } else if (grepl("\\s", gene_text)) {
          genes <- unlist(strsplit(gene_text, "\\s+"))
        } else {
          genes <- gene_text
        }
        
        genes <- trimws(genes)
        genes <- genes[genes != "" & !is.na(genes)]
        genes <- unique(genes)
        
      } else if (input$gene_input_method == "upload") {
        req(input$gene_file)
        
        if (!file.exists(input$gene_file$datapath)) {
          showNotification("File not found")
          return()
        }
        
        genes <- tryCatch({
          file_content <- readLines(input$gene_file$datapath, warn = FALSE)
          
          all_genes <- character(0)
          for (line in file_content) {
            line <- trimws(line)
            if (line == "" || is.na(line)) next
            
            if (grepl(",", line)) {
              line_genes <- unlist(strsplit(line, ","))
            } else if (grepl(";", line)) {
              line_genes <- unlist(strsplit(line, ";"))
            } else if (grepl("\\t", line)) {
              line_genes <- unlist(strsplit(line, "\\t"))
            } else if (grepl("\\s", line)) {
              line_genes <- unlist(strsplit(line, "\\s+"))
            } else {
              line_genes <- line
            }
            
            line_genes <- trimws(line_genes)
            line_genes <- line_genes[line_genes != "" & !is.na(line_genes)]
            all_genes <- c(all_genes, line_genes)
          }
          
          unique(all_genes)
        }, error = function(e) {
          showNotification(paste("Error reading file:", e$message))
          return(character(0))
        })
      }
      
      if (length(genes) == 0) {
        showNotification("No valid genes found")
        return()
      }
      
      # Check if DEG datasets are loaded — filter to selected datasets only
      all_deg_data <- deg_datasets()
      if (length(all_deg_data) == 0) {
        showNotification("No DEG datasets loaded. Please select a dataset first.")
        return()
      }
      
      # Filter to selected datasets (same logic as heatmap generation)
      data <- filtered_data()
      if (!is.null(data) && is.data.frame(data) && nrow(data) > 0) {
        sample.label <- list(All = data$MA_ID)
        for (model in unique(data[["Disease/treatment"]])) {
          model_studies <- data$MA_ID[data[["Disease/treatment"]] == model]
          if (length(model_studies) > 0) sample.label[[paste0(model, "_all")]] <- model_studies
        }
        for (study_id in data$MA_ID) sample.label[[study_id]] <- study_id
        selected_samples <- unique(unlist(sample.label[input$deg_dataset]))
        deg_data <- all_deg_data[intersect(names(all_deg_data), selected_samples)]
      } else {
        deg_data <- all_deg_data
      }
      if (length(deg_data) == 0) {
        showNotification("No DEG data for selected datasets.")
        return()
      }
      
      # Get all available genes
      all_genes <- tryCatch({
        gene_lists <- lapply(deg_data, function(x) {
          if (is.data.frame(x) && "Symbol" %in% colnames(x)) {
            return(x$Symbol[!is.na(x$Symbol)])
          } else {
            return(character(0))
          }
        })
        unique(unlist(gene_lists))
      }, error = function(e) {
        showNotification("Error processing gene data")
        return(character(0))
      })
      
      # Check for exact matches first
      found_genes <- genes[genes %in% all_genes]
      missing_genes <- genes[!genes %in% all_genes]
      
      # Try case-insensitive matching for missing genes
      if (length(missing_genes) > 0) {
        for (missing_gene in missing_genes) {
          case_matches <- all_genes[toupper(all_genes) == toupper(missing_gene)]
          if (length(case_matches) > 0) {
            found_genes <- c(found_genes, case_matches[1])
            missing_genes <- missing_genes[missing_genes != missing_gene]
          }
        }
      }
      
      user_gene_list(found_genes)
      
      gene_validation_results(list(
        total = length(genes),
        found = length(found_genes),
        missing = length(missing_genes),
        missing_genes = missing_genes
      ))
      
      # Show results
      if (length(missing_genes) == 0) {
        showNotification(paste("\u2713 All", length(found_genes), "genes found!"))
      } else if (length(found_genes) > 0) {
        showNotification(paste("Found:", length(found_genes), "| Missing:", length(missing_genes)))
      } else {
        showNotification("No genes found! Check gene symbols and dataset selection.")
      }
      
    }, error = function(e) {
      showNotification(paste("Validation error:", e$message))
    })
  })
  
  # Gene validation display
  output$gene_validation_info <- renderUI({
    results <- gene_validation_results()
    if (is.null(results)) return(NULL)
    
    div(style = "background-color: #f5f5f5; padding: 8px; border-radius: 3px; margin: 5px 0; font-size: 11px;",
        p(paste("Found:", results$found, "/", results$total), style = "margin: 0;"),
        if (results$missing > 0) p(paste("Missing:", paste(head(results$missing_genes, 3), collapse = ", "),
                                         if (results$missing > 3) "..." else ""), style = "color: orange; margin: 0;")
    )
  })
  
  # Update pathway selectizeInput
  observe({
    pathway_info <- load_heatmap_pathway_gene_table()
    if (is.null(pathway_info)) return()
    pathway_col <- intersect(c("gs_name", "pathway", "pathway_name", "term", "name"), names(pathway_info))[1]
    if (is.na(pathway_col)) return()
    pathway_list <- sort(unique(as.character(pathway_info[[pathway_col]])))
    pathway_list <- pathway_list[!is.na(pathway_list) & nzchar(pathway_list)]
    if (length(pathway_list) == 0) return()
    formatted_names <- format_pathway_name(pathway_list)
    ord <- order(formatted_names)
    pathway_list <- pathway_list[ord]
    names(pathway_list) <- formatted_names[ord]
    updateSelectizeInput(session, "heatmap_pathways", choices = pathway_list, server = TRUE)
  })
  
  # Generate heatmap
  observeEvent(input$generate_heatmap_btn, {
    req(input$deg_dataset)
    
    # Validate |log2FC| threshold > 0
    if (!is.null(input$logfc) && input$logfc <= 0) {
      updateNumericInput(session, "logfc", value = 0.5)
      showNotification("\u26a0\ufe0f |Log2FC| threshold must be > 0. Reset to 0.5.", type = "warning")
      return()
    }
    shinyjs::show("heatmap_progress")
    updateActionButton(session, "generate_heatmap_btn", label = "Generating...", icon = icon("spinner", class = "fa-spin"))
    processed_deg_data(NULL)
    on.exit({
      shinyjs::hide("heatmap_progress")
      updateActionButton(session, "generate_heatmap_btn", label = "Generate Heatmap", icon = icon("chart-column"))
    })
    
    data <- filtered_data()
    
    if (is.null(data) || !is.data.frame(data) || nrow(data) == 0) {
      showNotification("No valid dataset selected")
      return()
    }
    
    # Create sample labels
    sample.label <- list(All = data$MA_ID)
    for (model in unique(data[["Disease/treatment"]])) {
      model_studies <- data$MA_ID[data[["Disease/treatment"]] == model]
      if (length(model_studies) > 0) {
        sample.label[[paste0(model, "_all")]] <- model_studies
      }
    }
    for (study_id in data$MA_ID) {
      sample.label[[study_id]] <- study_id
    }
    
    # Get selected samples
    selected_samples <- unique(unlist(sample.label[input$deg_dataset]))
    if (length(selected_samples) == 0) {
      showNotification("No samples selected")
      return()
    }
    
    # Get DEG data
    deg_data_available <- deg_datasets()
    if (length(deg_data_available) == 0) {
      showNotification("No DEG datasets loaded")
      return()
    }
    
    deg_data_list <- deg_data_available[selected_samples]
    deg_data_list <- deg_data_list[!sapply(deg_data_list, is.null)]
    
    if (length(deg_data_list) == 0) {
      showNotification("No valid DEG data found for selected samples")
      return()
    }
    
    # Standardize column structure before rbind
    standardized_list <- list()
    required_cols <- c("Symbol", "logFC", "pvalue", "adj_pvalue", "celltype")
    
    for (i in names(deg_data_list)) {
      data_subset <- deg_data_list[[i]]
      
      if (!is.data.frame(data_subset) || nrow(data_subset) == 0) {
        warning(paste("Skipping invalid dataset:", i))
        next
      }
      
      for (col in required_cols) {
        if (!col %in% colnames(data_subset)) {
          if (col == "celltype") {
            data_subset[[col]] <- "Unknown"
          } else {
            data_subset[[col]] <- NA
          }
        }
      }
      
      tryCatch({
        data_subset$Symbol <- as.character(data_subset$Symbol)
        data_subset$logFC <- as.numeric(data_subset$logFC)
        data_subset$pvalue <- as.numeric(data_subset$pvalue)
        data_subset$adj_pvalue <- as.numeric(data_subset$adj_pvalue)
        data_subset$celltype <- as.character(data_subset$celltype)
        
        data_subset <- data_subset[!is.na(data_subset$Symbol) &
                                     !is.na(data_subset$logFC) &
                                     data_subset$Symbol != "", ]
        
        if (nrow(data_subset) > 0) {
          data_subset <- as.data.frame(data_subset)[, required_cols, drop = FALSE]
          data_subset$sample <- i
          standardized_list[[i]] <- data_subset
        }
      }, error = function(e) {
        warning(paste("Error processing dataset", i, ":", e$message))
      })
    }
    
    if (length(standardized_list) == 0) {
      showNotification("No valid data after processing")
      return()
    }
    
    # Combine data
    tryCatch({
      deg_data <- do.call(rbind, standardized_list)
    }, error = function(e) {
      showNotification(paste("Error combining datasets:", e$message))
      return()
    })
    
    if (is.null(deg_data) || nrow(deg_data) == 0) {
      showNotification("No DEG data available after processing")
      return()
    }
    
    # Create comparison column
    deg_data$comparison <- paste0(deg_data$celltype, "_", deg_data$sample)
    
    # Filter by cell type
    if (!("All" %in% input$celltype)) {
      deg_data <- deg_data[deg_data$celltype %in% input$celltype, ]
      if (nrow(deg_data) == 0) {
        showNotification(paste("No data found for cell type:", input$celltype))
        return()
      }
    }
    
    # Filter by significance
    deg_data_filtered <- deg_data[!is.na(deg_data$adj_pvalue) &
                                    !is.na(deg_data$logFC) &
                                    deg_data$adj_pvalue <= input$pval_threshold &
                                    abs(deg_data$logFC) >= input$logfc, ]
    
    if (nrow(deg_data_filtered) == 0) {
      showNotification("No genes meet the significance thresholds")
      return()
    }
    
    # Select genes
    if (input$gene_input_method == "auto") {
      # method3 - frequency-based consensus: genes significant across most comparisons
      mms <- dcast(as.data.table(deg_data_filtered), Symbol ~ comparison,
                   value.var = "logFC", fun.aggregate = mean)
      mms.val <- apply(mms[, -1], 1, function(xx) sum(!is.na(xx)))
      mms.absfc <- apply(abs(mms[, -1]), 1, mean, na.rm = TRUE)
      ord <- order(mms.val, mms.absfc, decreasing = TRUE)
      top_genesv <- mms[ord, 1][[1]][1:min(input$top_genes, nrow(mms))]
      top_genes_data <- deg_data[deg_data$Symbol %in% top_genesv, ]
      all_genes <- unique(top_genesv)
    } else if (input$gene_input_method == "pathway") {
      selected_pathways <- input$heatmap_pathways
      if (is.null(selected_pathways) || length(selected_pathways) == 0) {
        showNotification("Please select at least one gene set", type = "warning"); return()
      }
      pathway_info <- load_heatmap_pathway_gene_table()
      if (is.null(pathway_info)) {
        showNotification("Gene set table not found", type = "error"); return()
      }
      pathway_col <- intersect(c("gs_name", "pathway", "pathway_name", "term", "name"), names(pathway_info))[1]
      symbol_col <- intersect(c("gene_symbol", "symbol", "gene_name", "human_gene_symbol"), names(pathway_info))[1]
      if (is.na(pathway_col) || is.na(symbol_col)) {
        showNotification("Gene set table format not recognized", type = "error"); return()
      }
      pathway_dt <- pathway_info[as.character(get(pathway_col)) %in% selected_pathways]
      pathway_symbols <- unique(as.character(pathway_dt[[symbol_col]]))
      pathway_symbols <- pathway_symbols[!is.na(pathway_symbols) & nzchar(pathway_symbols)]
      all_deg_symbols <- unique(deg_data$Symbol[!is.na(deg_data$Symbol)])
      matched <- all_deg_symbols[toupper(all_deg_symbols) %in% toupper(pathway_symbols)]
      if (length(matched) == 0) {
        showNotification("No genes from the selected gene set(s) matched the DEG datasets", type = "warning"); return()
      }
      # Apply Top N filter (frequency-based consensus)
      max_genes <- input$pathway_top_genes
      pw_pval <- input$pathway_pval_threshold
      pw_logfc <- input$pathway_logfc
      # Filter matched genes by significance thresholds
      pw_deg <- deg_data[deg_data$Symbol %in% matched &
                           !is.na(deg_data$adj_pvalue) & !is.na(deg_data$logFC) &
                           deg_data$adj_pvalue <= pw_pval & abs(deg_data$logFC) >= pw_logfc, ]
      if (nrow(pw_deg) == 0) {
        showNotification("No gene set genes meet the significance thresholds", type = "warning"); return()
      }
      pw_matched <- unique(pw_deg$Symbol)
      # Rank by frequency × |logFC| and take top N
      if (!is.null(max_genes) && length(pw_matched) > max_genes) {
        mms_pw <- dcast(as.data.table(pw_deg), Symbol ~ comparison,
                        value.var = "logFC", fun.aggregate = mean)
        mms_freq <- apply(mms_pw[, -1], 1, function(xx) sum(!is.na(xx)))
        mms_absfc <- apply(abs(mms_pw[, -1]), 1, mean, na.rm = TRUE)
        ord_pw <- order(mms_freq, mms_absfc, decreasing = TRUE)
        pw_matched <- mms_pw[ord_pw, 1][[1]][1:min(max_genes, nrow(mms_pw))]
      }
      top_genes_data <- deg_data[deg_data$Symbol %in% pw_matched, ]
      all_genes <- unique(pw_matched)
      showNotification(paste("Loaded", length(all_genes), "gene(s) from", length(selected_pathways), "pathway(s)."), type = "message", duration = 4)
    } else {
      specified_genes <- user_gene_list()
      if (is.null(specified_genes) || length(specified_genes) == 0) {
        showNotification("Please validate your gene list first")
        return()
      }
      deg_data_filtered <- deg_data_filtered[deg_data_filtered$Symbol %in% specified_genes, ]
      top_genes_data <- deg_data_filtered
      all_genes <- specified_genes
    }
    
    if (length(all_genes) == 0) {
      showNotification("No genes selected for heatmap")
      return()
    }
    
    # Create matrices
    comparisons <- unique(deg_data$comparison)
    if (length(comparisons) == 0) {
      showNotification("No comparisons available")
      return()
    }
    
    # Size check before generating matrix
    n_cells <- length(all_genes) * length(comparisons)
    if (n_cells > 2000) {
      showNotification("❌ Heatmap too large (>2,000 cells). Please reduce genes or filter datasets.", type = "error")
      return()
    }
    heatmap_matrix <- matrix(NA, nrow = length(all_genes), ncol = length(comparisons))
    rownames(heatmap_matrix) <- all_genes
    colnames(heatmap_matrix) <- comparisons
    
    stars_matrix <- matrix("", nrow = length(all_genes), ncol = length(comparisons))
    rownames(stars_matrix) <- all_genes
    colnames(stars_matrix) <- comparisons
    
    # Fill matrices
    for (gene in all_genes) {
      for (comp in comparisons) {
        gene_data <- deg_data[deg_data$Symbol == gene & deg_data$comparison == comp, ]
        if (nrow(gene_data) > 0) {
          heatmap_matrix[gene, comp] <- gene_data$logFC[1]
          if (!is.na(gene_data$adj_pvalue[1]) && gene_data$adj_pvalue[1] <= 0.05) {
            stars_matrix[gene, comp] <- "*"
          }
        }
      }
    }
    
    processed_deg_data(list(heatmap_matrix = heatmap_matrix, stars_matrix = stars_matrix, deg_data = top_genes_data, full_deg_data = deg_data))
    showNotification("Heatmap generated successfully!")
  })
  
  # Dynamic heatmap sizing
  output$deg_heatmap_interactive_ui <- renderUI({
    req(processed_deg_data())
    data_processed <- processed_deg_data()
    mat <- data_processed$heatmap_matrix
    n_genes <- nrow(mat)
    n_datasets <- ncol(mat)
    hide_gene_labels <- isTRUE(input$hide_gene_names) && n_genes > 20
    cell_size <- if (n_genes >= 10 && n_genes <= 20) 45 else 30
    margin_y <- 200
    hv <- max(700, if (n_genes < 5) 700 else n_genes * cell_size + margin_y)
    wv <- max(700, if (n_datasets < 5) 700 else n_datasets * 30 + margin_y)
    if (hide_gene_labels) hv <- 1000
    plotlyOutput("deg_heatmap_interactive", height = paste0(hv, "px"), width = paste0(max(wv, 1000), "px"))
  })
  
  # Render interactive heatmap
  output$deg_heatmap_interactive <- renderPlotly({
    req(processed_deg_data())
    
    set.seed(42)
    tryCatch({
      data_processed <- processed_deg_data()
      # First transpose: genes=cols, datasets=rows
      heatmap_matrix <- t(data_processed$heatmap_matrix)
      stars_matrix <- t(data_processed$stars_matrix)
      
      # Preserve raw values before clipping
      heatmap_matrix_raw <- heatmap_matrix
      
      if (nrow(heatmap_matrix) < 2 || ncol(heatmap_matrix) < 2) {
        msg <- paste0("Only ", nrow(heatmap_matrix), " gene(s) × ", ncol(heatmap_matrix), " dataset(s) available. Need at least 2×2 for heatmap.")
        showNotification(msg, type = "warning", duration = 8)
        return(NULL)
      }
      
      # Determine clustering
      cluster_rows_enabled <- input$row_cluster_dist != "None"
      cluster_cols_enabled <- input$col_cluster_dist != "None"
      
      if (cluster_rows_enabled || cluster_cols_enabled) {
        row_var <- apply(heatmap_matrix, 1, var, na.rm = TRUE)
        col_var <- apply(heatmap_matrix, 2, var, na.rm = TRUE)
        
        valid_rows <- which(!is.na(row_var) & row_var > 1e-10)
        valid_cols <- which(!is.na(col_var) & col_var > 1e-10)
        
        if (cluster_rows_enabled && length(valid_rows) < 2) {
          cluster_rows_enabled <- FALSE
          showNotification("Insufficient variation across datasets for clustering. Displaying without dataset clustering.", type = "warning")
        }
        if (cluster_cols_enabled && length(valid_cols) < 2) {
          cluster_cols_enabled <- FALSE
          showNotification("Insufficient variation across genes for clustering. Displaying without gene clustering.", type = "warning")
        }
      }
      
      # Apply LogFC scale (clip)
      logfc_min <- -abs(input$logfc_scale)
      logfc_max <- abs(input$logfc_scale)
      heatmap_matrix[heatmap_matrix < logfc_min] <- logfc_min
      heatmap_matrix[heatmap_matrix > logfc_max] <- logfc_max
      # If all values identical after clipping, add tiny perturbation for colorscale
      if (diff(range(heatmap_matrix, na.rm = TRUE)) < 1e-10) {
        heatmap_matrix[1, 1] <- heatmap_matrix[1, 1] - 1e-6
      }
      
      # DOUBLE TRANSPOSE: genes become rows, datasets become columns
      heatmap_matrix <- t(heatmap_matrix)
      stars_matrix <- t(stars_matrix)
      heatmap_matrix_raw <- t(heatmap_matrix_raw)
      # Sort genes alphabetically
      gene_order <- order(rownames(heatmap_matrix))
      heatmap_matrix <- heatmap_matrix[gene_order, , drop = FALSE]
      stars_matrix <- stars_matrix[gene_order, , drop = FALSE]
      heatmap_matrix_raw <- heatmap_matrix_raw[gene_order, , drop = FALSE]
      # Replace NA with 0 for clustering/display; hover uses heatmap_matrix_raw (keeps NA)
      heatmap_matrix[is.na(heatmap_matrix)] <- 0
      
      # Create custom hover text (after double transpose: gene=rownames, comparison=colnames)
      # Build column annotation (Model + CellType) from deg_data
      comp_names <- colnames(heatmap_matrix)
      sinfo <- sample_info_data()
      model_map <- setNames(sinfo[["Disease/treatment"]], sinfo$MA_ID)
      comp_info <- unique(data_processed$full_deg_data[, c("celltype", "sample", "comparison")])
      comp_ct <- setNames(comp_info$celltype, comp_info$comparison)
      comp_sa <- setNames(comp_info$sample, comp_info$comparison)
      col_ann <- data.frame(
        Model = as.factor(sapply(comp_names, function(cn) {
          s <- comp_sa[cn]; if (!is.na(s) && s %in% names(model_map)) model_map[s] else "Unknown"
        })),
        CellType = as.factor(sapply(comp_names, function(cn) {
          ct <- comp_ct[cn]; if (!is.na(ct) && ct != "") ct else "Bulk"
        })),
        row.names = comp_names
      )
      # Add DataType (Bulk / snRNA-seq) annotation
      datatype_map <- setNames(sinfo[["Data type"]], sinfo$MA_ID)
      col_ann$DataType <- as.factor(sapply(comp_names, function(cn) {
        s <- comp_sa[cn]; if (!is.na(s) && s %in% names(datatype_map)) datatype_map[s] else "Unknown"
      }))
      # Sort columns by CellType (ABC order), then by Model
      col_order <- order(as.character(col_ann$CellType), as.character(col_ann$Model))
      heatmap_matrix <- heatmap_matrix[, col_order, drop = FALSE]
      stars_matrix <- stars_matrix[, col_order, drop = FALSE]
      heatmap_matrix_raw <- heatmap_matrix_raw[, col_order, drop = FALSE]
      comp_names <- colnames(heatmap_matrix)
      col_ann <- col_ann[col_order, , drop = FALSE]
      
      model_palette <- c("Aging" = "#D62728", "Cachexia" = "#2CA02C", "Denervation" = "#1F77B4",
                         "Dexamethasone" = "#FF9896", "Disuse" = "#E377C2", "Cardiotoxin" = "#9467BD")
      ct_levels <- levels(col_ann$CellType)
      ct_palette <- setNames(
        c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00","#A65628","#F781BF",
          "#999999","#66C2A5","#FC8D62","#8DA0CB","#E78AC3","#A6D854","#FFD92F","#E5C494","#B3B3B3")[seq_along(ct_levels)],
        ct_levels)
      # Ensure "Bulk" has a distinct color matching dt_palette
      if ("Bulk" %in% ct_levels) ct_palette["Bulk"] <- "#FF8C00"
      dt_palette <- c("Bulk" = "#FF8C00", "snRNA-seq" = "#20B2AA", "Unknown" = "#CCCCCC")
      if (input$side_color_type == "Cell Type") {
        col_side_df <- data.frame(`Cell Type` = col_ann$CellType, `Data Type` = col_ann$DataType, row.names = comp_names, check.names = FALSE)
        side_palette <- c(ct_palette, dt_palette)
        legend_levels <- ct_levels
        legend_palette <- ct_palette
        legend_title <- "Cell Type"
      } else {
        col_side_df <- data.frame(Model = col_ann$Model, `Data Type` = col_ann$DataType, row.names = comp_names, check.names = FALSE)
        side_palette <- c(model_palette, dt_palette)
        legend_levels <- levels(col_ann$Model)
        legend_palette <- model_palette
        legend_title <- "Model"
      }
      
      custom_text <- matrix("", nrow = nrow(heatmap_matrix), ncol = ncol(heatmap_matrix))
      for (i in 1:nrow(heatmap_matrix)) {
        for (j in 1:ncol(heatmap_matrix)) {
          gene <- rownames(heatmap_matrix)[i]
          comparison <- colnames(heatmap_matrix)[j]
          logfc <- heatmap_matrix_raw[i, j]
          star <- if (stars_matrix[i, j] == "*") " *" else ""
          logfc_str <- if (is.na(logfc)) "NA" else paste0(sprintf("%.2f", logfc), star)
          custom_text[i, j] <- paste0("Gene: ", gene, "<br>", "Dataset: ", comparison, "<br>", "Data Type: ", col_ann[comparison, "DataType"], "<br>", "Model: ", col_ann[comparison, "Model"], "<br>", "Cell Type: ", col_ann[comparison, "CellType"], "<br>", "Log2FC: ", logfc_str)
        }
      }
      
      # Text matrix for significance stars (cellnote)
      text_matrix <- stars_matrix
      
      # Auto-hide gene names (genes are rows after double transpose)
      n_genes <- nrow(heatmap_matrix)
      hide_gene_labels <- input$hide_gene_names && n_genes > 20
      
      # Prepare dendrograms for correlation-based clustering
      row_dend <- NULL
      col_dend <- NULL
      
      if (input$row_cluster_dist %in% c("Spearman", "Pearson") && cluster_rows_enabled) {
        tryCatch({
          cor_mat <- cor(t(heatmap_matrix), method = tolower(input$row_cluster_dist), use = "complete.obs")
          cor_mat[is.na(cor_mat) | is.infinite(cor_mat)] <- 0
          dist_mat <- as.dist(1 - cor_mat)
          row_dend <- as.dendrogram(hclust(dist_mat, method = "complete"))
        }, error = function(e) {
          row_dend <<- NULL
        })
      }
      
      if (input$col_cluster_dist %in% c("Spearman", "Pearson") && cluster_cols_enabled) {
        tryCatch({
          cor_mat <- cor(heatmap_matrix, method = tolower(input$col_cluster_dist), use = "complete.obs")
          cor_mat[is.na(cor_mat) | is.infinite(cor_mat)] <- 0
          dist_mat <- as.dist(1 - cor_mat)
          col_dend <- as.dendrogram(hclust(dist_mat, method = "complete"))
        }, error = function(e) {
          col_dend <<- NULL
        })
      }
      
      dist_method_rows <- if (cluster_rows_enabled && is.null(row_dend)) tolower(input$row_cluster_dist) else NULL
      dist_method_cols <- if (cluster_cols_enabled && is.null(col_dend)) tolower(input$col_cluster_dist) else NULL
      
      # Color palette
      color_palette <- switch(input$heatmaply_colors,
                              "RdBu" = c("blue", "white", "red"),
                              "RdPu" = c("#645A9F", "white", "#EA4C3B"),
                              "viridis" = viridis::viridis(100),
                              "plasma" = viridis::plasma(100),
                              "Blues" = c("white", "lightblue", "darkblue"))
      
      font.size <- 13
      
      # Pre-calculate height/width for dynamic subplot ratios
      cell_size_pre <- 30
      strip_px_int <- 40  # 2 rows: DataType + Model/CellType
      dend_px_int <- 40
      heatmap_body_px_int <- max(nrow(heatmap_matrix) * cell_size_pre, 120)
      plot_domain_h_int <- dend_px_int + strip_px_int + heatmap_body_px_int
      margin_y_pre <- 100
      hv_pre <- if(nrow(heatmap_matrix) < 5) 700 else max(700, plot_domain_h_int + margin_y_pre)
      actual_h <- if(hide_gene_labels) 1000 else hv_pre
      actual_w <- max(if(ncol(heatmap_matrix) < 5) 700 else ncol(heatmap_matrix) * 30 + margin_y_pre, 1000)
      # Subplot ratios based on actual rendered plot domain
      rendered_domain_int <- actual_h - 180 - 80
      colorbar_ratio <- strip_px_int / max(rendered_domain_int, 200)
      dend_ratio <- dend_px_int / max(rendered_domain_int, 200)
      dend_width_ratio <- min(40 / actual_w, 0.10)
      heatmap_ratio <- 1 - dend_ratio - colorbar_ratio
      # Determine if top (column) dendrogram will be shown
      show_col_dend <- cluster_cols_enabled && input$show_sample_clustering
      show_row_dend <- cluster_rows_enabled && input$show_gene_clustering
      dynamic_subplot_heights <- if(show_col_dend) {
        c(dend_ratio, colorbar_ratio, heatmap_ratio)
      } else {
        c(colorbar_ratio, 1 - colorbar_ratio)
      }
      dynamic_subplot_widths <- c(1 - dend_width_ratio, dend_width_ratio)
      
      # Create heatmaply plot
      tryCatch({
        if (!is.null(row_dend) || !is.null(col_dend)) {
          # Use pre-computed dendrograms
          p <- heatmaply(
            plot_method = "plotly",
            heatmap_matrix,
            col_side_colors = col_side_df,
            col_side_palette = side_palette,
            custom_hovertext = custom_text,
            colors = color_palette,
            limits = c(logfc_min, logfc_max),
            branches_lwd = 0.01,
            key.title = 'log2FC',
            cellnote = NULL,
            Rowv = if (!is.null(row_dend) && cluster_rows_enabled) row_dend else cluster_rows_enabled,
            Colv = if (!is.null(col_dend) && cluster_cols_enabled) col_dend else cluster_cols_enabled,
            cluster_rows = cluster_rows_enabled,
            cluster_cols = cluster_cols_enabled,
            show_dendrogram = c(cluster_rows_enabled && input$show_gene_clustering,
                                cluster_cols_enabled && input$show_sample_clustering),
            dendrogram_line_width = 0.5,
            subplot_widths = if (cluster_rows_enabled && input$show_gene_clustering) dynamic_subplot_widths else NULL,
            subplot_heights = dynamic_subplot_heights,
            main = "Interactive Integrated DEG Heatmap",
            xlab = "",
            ylab = "",
            fontsize_row = font.size,
            fontsize_col = font.size,
            margins = c(60, NA, NA, NA),
            showticklabels = c(TRUE, !hide_gene_labels),
            row_text_angle = 0,
            column_text_angle = 45,
            na_color = if (cluster_rows_enabled || cluster_cols_enabled) "#CCCCCC" else "rgba(0,0,0,0)"
          )
        } else {
          # Standard euclidean clustering
          p <- heatmaply(
            plot_method = "plotly",
            heatmap_matrix,
            col_side_colors = col_side_df,
            col_side_palette = side_palette,
            custom_hovertext = custom_text,
            colors = color_palette,
            limits = c(logfc_min, logfc_max),
            branches_lwd = 0.01,
            key.title = 'log2FC',
            cellnote = NULL,
            Rowv = if (cluster_rows_enabled) TRUE else FALSE,
            Colv = if (cluster_cols_enabled) TRUE else FALSE,
            cluster_rows = cluster_rows_enabled,
            cluster_cols = cluster_cols_enabled,
            dist_method = list(rows = dist_method_rows, cols = dist_method_cols),
            hclust_method = "complete",
            show_dendrogram = c(cluster_rows_enabled && input$show_gene_clustering,
                                cluster_cols_enabled && input$show_sample_clustering),
            dendrogram_line_width = 0.5,
            subplot_widths = if (cluster_rows_enabled && input$show_gene_clustering) dynamic_subplot_widths else NULL,
            subplot_heights = dynamic_subplot_heights,
            main = "Interactive Integrated DEG Heatmap",
            xlab = "",
            ylab = "",
            fontsize_row = font.size,
            fontsize_col = font.size,
            margins = c(60, NA, NA, NA),
            showticklabels = c(TRUE, !hide_gene_labels),
            row_text_angle = 0,
            column_text_angle = 45,
            na_color = if (cluster_rows_enabled || cluster_cols_enabled) "#CCCCCC" else "rgba(0,0,0,0)"
          )
        }
      }, error = function(e) {
        # Fallback: simple euclidean clustering
        p <<- heatmaply(
          plot_method = "plotly",
          heatmap_matrix,
          col_side_colors = col_side_df,
          col_side_palette = side_palette,
          custom_hovertext = custom_text,
          colors = color_palette,
          limits = c(logfc_min, logfc_max),
          branches_lwd = 0.01,
          key.title = 'log2FC',
          cellnote = NULL,
          Rowv = if (cluster_rows_enabled) TRUE else FALSE,
          Colv = if (cluster_cols_enabled) TRUE else FALSE,
          cluster_rows = cluster_rows_enabled,
          cluster_cols = cluster_cols_enabled,
          dist_method = list(
            rows = if (cluster_rows_enabled) "euclidean" else NULL,
            cols = if (cluster_cols_enabled) "euclidean" else NULL
          ),
          hclust_method = "complete",
          show_dendrogram = c(cluster_rows_enabled && input$show_gene_clustering,
                              cluster_cols_enabled && input$show_sample_clustering),
          dendrogram_line_width = 0.5,
          subplot_widths = if (cluster_rows_enabled && input$show_gene_clustering) dynamic_subplot_widths else NULL,
          subplot_heights = dynamic_subplot_heights,
          main = "Interactive Integrated DEG Heatmap - Euclidean fallback",
          xlab = "",
          ylab = "",
          fontsize_row = font.size,
          fontsize_col = font.size,
          margins = c(60, NA, NA, NA),
          showticklabels = c(TRUE, !hide_gene_labels),
          row_text_angle = 0,
          column_text_angle = 45,
          na_color = if (cluster_rows_enabled || cluster_cols_enabled) "#CCCCCC" else "rgba(0,0,0,0)"
        )
        showNotification("Correlation clustering failed. Using Euclidean distance.", type = "warning", duration = 5)
      })
      
      # Hide dendrogram subplot axes artifacts (numbers/grid) when dendrograms are hidden
      if (!show_row_dend || !show_col_dend) {
        hide_ax <- list(showticklabels = FALSE, showgrid = FALSE, zeroline = FALSE, showline = FALSE)
        for (nm in grep("^[xy]axis", names(p$x$layout), value = TRUE)) {
          ax <- p$x$layout[[nm]]
          # Keep axes that have explicit ticktext (main heatmap / side color axes)
          if (!is.null(ax$ticktext)) next
          p$x$layout[[nm]] <- modifyList(ax, hide_ax)
        }
      }
      
      # Build status messages
      clustering_status <- c(
        paste("Sample clustering:", if (cluster_rows_enabled) input$row_cluster_dist else "None"),
        paste("Gene clustering:", if (cluster_cols_enabled) input$col_cluster_dist else "None")
      )
      
      dendrogram_status <- character(0)
      if (input$show_gene_clustering && cluster_rows_enabled) {
        dendrogram_status <- c(dendrogram_status, "Gene dendrograms shown")
      }
      if (input$show_sample_clustering && cluster_cols_enabled) {
        dendrogram_status <- c(dendrogram_status, "Dataset dendrograms shown")
      }
      if (length(dendrogram_status) == 0) {
        dendrogram_status <- "Dendrograms hidden"
      }
      
      # Dynamic height/width calculation
      cell_size <- if (nrow(heatmap_matrix) >= 10 && nrow(heatmap_matrix) <= 20) 45 else 30
      margin_y <- 100
      hv <- max(700, if (nrow(heatmap_matrix) < 5) 700 else nrow(heatmap_matrix) * cell_size + margin_y)
      n_datasets_int <- ncol(heatmap_matrix)
      deg_col_cell_px_int <- 20
      deg_right_margin_int <- 250
      deg_left_margin_int <- min(250, max(80, ceiling(7 * max(nchar(rownames(heatmap_matrix)), na.rm = TRUE))))
      wv <- max(n_datasets_int * deg_col_cell_px_int, 200) + deg_right_margin_int + deg_left_margin_int
      
      p <- p %>%
        layout(
          font = unified_font,
          height = ifelse(!hide_gene_labels, hv, 1000),
          width = wv,
          margin = list(t = 180, l = deg_left_margin_int, r = deg_right_margin_int),
          title = list(
            text = paste("Interactive Integrated DEG Heatmap",
                         paste0("(Log2FC Scale: ", logfc_min, " to ", logfc_max, ")"),
                         "<br><sub>",
                         "<br>Show null values as white when clustering is enabled. | * Adj.P-value < 0.05",
                         if (hide_gene_labels) " | Gene names hidden (>20 genes)" else "",
                         "<br>", paste(clustering_status, collapse = " | "),
                         " | ", paste(dendrogram_status, collapse = " | "),
                         "</sub>"),
            font = list(size = 16, family = unified_font$family)
          )
        ) %>%
        config(displayModeBar = TRUE,
               modeBarButtonsToRemove = c("pan2d", "select2d", "lasso2d", "autoScale2d"))
      
      # Colorbar thickness fix - title removed (will use annotation)
      scalebar_y <- 1.0
      scalebar_len <- 100
      p <- p %>% plotly::layout(
        coloraxis = list(
          colorbar = list(thicknessmode = "pixels", thickness = 20, lenmode = "pixels", len = scalebar_len, title = list(text = ""), y = scalebar_y, yanchor = "top")
        )
      )
      # Fix traces: main heatmap keeps colorbar, side color hides colorbar
      # heatmaply places side color bar traces before the main heatmap trace
      hm_indices <- which(vapply(p$x$data, function(tr) isTRUE(tr$type == "heatmap"), logical(1)))
      main_hm_idx <- tail(hm_indices, 1)
      for (idx in seq_along(p$x$data)) {
        tr <- p$x$data[[idx]]
        if (isTRUE(tr$type == "heatmap")) {
          if (idx == main_hm_idx) {
            p$x$data[[idx]]$showscale <- TRUE
            p$x$data[[idx]]$colorbar <- list(thicknessmode = "pixels", thickness = 20, lenmode = "pixels", len = scalebar_len, title = list(text = ""), y = scalebar_y, yanchor = "top")
          } else {
            p$x$data[[idx]]$showscale <- FALSE
          }
        }
      }
      # Legend annotations - yanchor=top, aligned with scalebar
      total_h <- ifelse(!hide_gene_labels, hv, 1000)
      plot_w_px_int <- max(n_datasets_int * deg_col_cell_px_int, 200)
      legend_step_y <- 25 / total_h
      legend_top_y <- scalebar_y + 35 / total_h
      x_square <- 1.012 + 80 / max(plot_w_px_int, 100)
      x_text <- 1.012 + 100 / max(plot_w_px_int, 100)
      
      # Scale bar title + DataType legend + Model/CellType legend
      all_ann <- list(
        list(x = 1.012, y = legend_top_y,
             text = "<b>Log2FC</b>", showarrow = FALSE, xref = "paper", yref = "paper",
             xanchor = "left", yanchor = "top", font = list(size = 12)))
      
      # DataType legend (Bulk / snRNA-seq)
      dt_levels <- intersect(c("Bulk", "snRNA-seq"), levels(col_ann$DataType))
      dt_start_y <- legend_top_y
      all_ann[[length(all_ann) + 1]] <- list(x = x_square, y = dt_start_y,
                                             text = "<b>Bulk/snRNA-seq</b>", showarrow = FALSE, xref = "paper", yref = "paper",
                                             xanchor = "left", yanchor = "top", font = list(size = 12))
      for (i in seq_along(dt_levels)) {
        y_pos <- dt_start_y - i * legend_step_y
        all_ann[[length(all_ann) + 1]] <- list(x = x_square, y = y_pos,
                                               text = paste0("<span style='color:", dt_palette[dt_levels[i]], ";font-size:16px'>\u25A0</span>"),
                                               showarrow = FALSE, xref = "paper", yref = "paper",
                                               xanchor = "left", yanchor = "top", font = list(size = 12))
        all_ann[[length(all_ann) + 1]] <- list(x = x_text, y = y_pos,
                                               text = dt_levels[i],
                                               showarrow = FALSE, xref = "paper", yref = "paper",
                                               xanchor = "left", yanchor = "top", font = list(size = 12))
      }
      
      # Model/CellType legend below DataType (extra gap)
      model_start_y <- dt_start_y - (length(dt_levels) + 2) * legend_step_y
      all_ann[[length(all_ann) + 1]] <- list(x = x_square, y = model_start_y,
                                             text = paste0("<b>", legend_title, "</b>"), showarrow = FALSE, xref = "paper", yref = "paper",
                                             xanchor = "left", yanchor = "top", font = list(size = 12))
      for (i in seq_along(legend_levels)) {
        y_pos <- model_start_y - i * legend_step_y
        all_ann[[length(all_ann) + 1]] <- list(x = x_square, y = y_pos,
                                               text = paste0("<span style='color:", legend_palette[legend_levels[i]], ";font-size:16px'>\u25A0</span>"),
                                               showarrow = FALSE, xref = "paper", yref = "paper",
                                               xanchor = "left", yanchor = "top", font = list(size = 12))
        all_ann[[length(all_ann) + 1]] <- list(x = x_text, y = y_pos,
                                               text = legend_levels[i],
                                               showarrow = FALSE, xref = "paper", yref = "paper",
                                               xanchor = "left", yanchor = "top", font = list(size = 12))
      }
      p <- p %>% layout(annotations = all_ann)
      
      # Disable hover on dendrogram/colorbar traces
      for (i in seq_along(p$x$data)) {
        if (p$x$data[[i]]$type != "heatmap") p$x$data[[i]]$hoverinfo <- "none"
      }
      
      # Make gene row labels clickable → NCBI Gene page (Entrez ID only)
      deg_gene_labels <- rownames(heatmap_matrix)
      gi_path <- "Data/gene_info.Rdata"
      deg_gene_urls <- list()
      if (file.exists(gi_path)) {
        gi_env <- new.env(); load(gi_path, envir = gi_env)
        gi <- as.data.table(gi_env$ginfo1)[!is.na(Symbol) & !is.na(Entrez) & nzchar(as.character(Entrez))]
        gi <- gi[!duplicated(Symbol)]
        entrez_map <- setNames(as.character(gi$Entrez), gi$Symbol)
        for (g in deg_gene_labels) {
          if (g %in% names(entrez_map)) {
            deg_gene_urls[[g]] <- paste0("https://www.ncbi.nlm.nih.gov/gene/", entrez_map[g])
          }
        }
      }
      p <- htmlwidgets::onRender(p,
                                 "function(el, x, data) {
          function attachNcbiGeneLinks() {
            var gd = document.getElementById(el.id);
            if (!gd || !data || !data.geneUrls) return;
            var axisTexts = gd.querySelectorAll('.yaxislayer-above text, .yaxislayer-below text, .ytick text');
            axisTexts.forEach(function(txt) {
              var gene = (txt.textContent || '').trim();
              var url = data.geneUrls[gene];
              txt.style.cursor = 'pointer';
              txt.style.pointerEvents = 'all';
              if (txt.parentNode && txt.parentNode.style) txt.parentNode.style.pointerEvents = 'all';
              if (url) {
                txt.style.textDecoration = 'underline';
                txt.setAttribute('data-ncbi-url', url);
                txt.setAttribute('title', 'Open NCBI Gene page for ' + gene);
              } else {
                txt.setAttribute('data-ncbi-url', '');
                txt.setAttribute('data-gene-name', gene);
                txt.setAttribute('title', 'No Entrez ID available for ' + gene);
              }
            });
            if (!gd.__ncbiGeneDelegatedClick) {
              gd.__ncbiGeneDelegatedClick = true;
              gd.addEventListener('click', function(evt) {
                var node = evt.target;
                while (node && node !== gd) {
                  if (node.getAttribute && node.hasAttribute('data-ncbi-url')) {
                    var url = node.getAttribute('data-ncbi-url');
                    if (url) {
                      window.open(url, '_blank');
                    } else {
                      var gene = node.getAttribute('data-gene-name') || 'this gene';
                      if (window.Shiny) Shiny.notifications.show({html: 'No Entrez ID available for ' + gene, type: 'warning', duration: 4000});
                    }
                    evt.stopPropagation(); return;
                  }
                  node = node.parentNode;
                }
              }, true);
            }
          }
          setTimeout(attachNcbiGeneLinks, 300);
          if (el.on) el.on('plotly_afterplot', function() { setTimeout(attachNcbiGeneLinks, 100); });
        }",
                                 data = list(geneUrls = deg_gene_urls))
      
      return(p)
      
    }, error = function(e) {
      showNotification(paste("Error generating interactive heatmap:", e$message), type = "error")
      return(NULL)
    })
  })
  
  # Dataset selection info
  output$dataset_selection_info <- renderUI({
    req(input$deg_dataset)
    
    data <- sample_info_data()
    if (nrow(data) == 0) return(div("No datasets available"))
    
    # Resolve selected datasets (handle "All" and "Model_all")
    deg_data_available <- deg_datasets()
    sample.label <- list(All = data$MA_ID)
    for (model in unique(data[["Disease/treatment"]])) {
      model_studies <- data$MA_ID[data[["Disease/treatment"]] == model]
      if (length(model_studies) > 0) sample.label[[paste0(model, "_all")]] <- model_studies
    }
    for (study_id in data$MA_ID) sample.label[[study_id]] <- study_id
    selected_ids <- unique(unlist(sample.label[input$deg_dataset]))
    
    selected_data <- data[data$MA_ID %in% selected_ids, ]
    if (nrow(selected_data) == 0) return(div("No datasets available"))
    
    n_samples <- nrow(selected_data)
    models <- unique(selected_data[["Disease/treatment"]])
    tissues <- unique(selected_data[["Tissue/cell"]])
    
    div(style = "background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); color: white; padding: 15px; border-radius: 8px;",
        h5(paste("\U0001f4ca", n_samples, "Dataset(s) -", paste(add_abbr(models, model_abbr), collapse = " + ")),
           style = "margin: 0 0 10px 0;"),
        div(style = "display: flex; gap: 15px; flex-wrap: wrap;",
            div(style = "background: rgba(255,255,255,0.2); padding: 8px 12px; border-radius: 5px;",
                strong(length(tissues)), " Tissue(s)"),
            div(style = "background: rgba(255,255,255,0.2); padding: 8px 12px; border-radius: 5px;",
                paste(add_abbr(tissues, tissue_abbr), collapse = ", "))
        )
    )
  })
  
  # Selected datasets table
  observeEvent(input$show_dataset_info_btn, { shinyjs::toggle("dataset_info_panel") })
  
  output$selected_datasets_table <- renderDT({
    req(filtered_data())
    data <- copy(filtered_data())
    setnames(data, c("Disease/treatment", "Data type"), c("Model", "Bulk/snRNA-seq"), skip_absent = TRUE)
    cols <- intersect(c("Model", "MA_ID", "GSE/SRA ID", "Tissue/cell", "Sex", "Mouse Strain", "Intervention Duration", "Control description", "Model description", "Bulk/snRNA-seq"), colnames(data))
    data <- data[, ..cols]
    datatable(data, options = list(pageLength = 10, scrollX = TRUE, order = list(list(0, 'asc'))),
              rownames = FALSE, class = 'cell-border stripe hover', selection = 'none')
  })
}

# Run the application
shinyApp(ui = ui, server = server)
