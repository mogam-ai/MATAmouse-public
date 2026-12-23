# Ensure working directory has Data/ folder (support running from snRNA/ subfolder)
if (!dir.exists("Data") && dir.exists("../Data")) setwd("..")

library(shiny)
library(shinyjs)
library(DT)
library(shinydashboard)
library(tidyverse)
library(Seurat)
library(plotly)
library(heatmaply)
library(data.table)
library(readxl)
library(ragg)
options(shiny.useragg = TRUE)

# Fixed cell type color palette (consistent across all datasets)
# Grouped by biology: Myonuclei=red/warm, Stem/Junction=green, Vascular=blue, Stromal=orange/brown, Immune=purple
celltype_palette <- c(
  "Type I"       = "#CB181D",
  "Type IIA"     = "#EF3B2C",
  "Type IIX"     = "#FB6A4A",
  "Type IIB"     = "#FC9272",
  "MuSC"         = "#238B45",
  "MTJ"          = "#74C476",
  "NMJ"          = "#BAE4B3",
  "EC"           = "#2171B5",
  "LymphEC"      = "#6BAED6",
  "SMC"          = "#BDD7E7",
  "FB"           = "#FF7F00",
  "Tenocyte"     = "#FDAE6B",
  "Adipocyte"    = "#FDD0A2",
  "Pericyte"     = "#8C6D31",
  "Schwann"      = "#CEDB9C",
  "MAC"          = "#6A3D9A",
  "Catabolic"    = "#E7298A",
  "Denervated"   = "#636363",
  "Unclassified" = "#999999"
)

ui <- dashboardPage(
  title = "MATAmouse - Single Nucleus RNA-seq",
  skin = "blue",
  dashboardHeader(title = span(img(src = "assets/logo.png", height = "40px", style = "margin-right: 8px; vertical-align: middle;"), "MATAmouse"), titleWidth = 260),
  dashboardSidebar(
    width = 260,
    sidebarMenu(
      menuItem("Data Summary", tabName = "data_summary", icon = icon("table-list")),
      menuItem("Cellular Exploration", tabName = "gene_query", icon = icon("dna")),
      menuItem("Over-Representation Analysis", tabName = "ora_heatmap", icon = icon("project-diagram")),
      menuItem("Heatmap for DEGs", tabName = "deg_heatmap", icon = icon("table-cells")),
      menuItem("Signature Score Analysis", tabName = "module_score", icon = icon("chart-area"))
    )
  ),
  dashboardBody(
    useShinyjs(),
    tags$head(
      tags$style(HTML("
#ms_violin_plot .modebar { left: 0 !important; right: auto !important; }
#ora_scale { text-align: center !important; }
[for='ora_scale'] { text-align: center !important; width: 100%; }
:root{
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
.page{ max-width: 1200px; margin: 0 auto; }
.hero{ padding: 26px 20px 32px 0px; }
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
.box.box-primary > .box-header .box-title{ color: #ffffff !important; }
.box-body{ padding: 14px 16px; }
.row-eq-height{ display: flex; flex-wrap: wrap; }
.row-eq-height > [class*='col-']{ display: flex; }
.row-eq-height > [class*='col-'] > .box{ flex: 1; width: 100%; }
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
.box.no-header { border-top: 4px solid var(--primary) !important; }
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
            div(class = "hero-title", "Single Nucleus RNA-seq Data"),
            div(class = "hero-subtitle", "Single-nucleus transcriptome profiling")
        )
    ),
    tabItems(
      # Page 1: Data Summary
      tabItem(tabName = "data_summary",
              fluidRow(
                box(title = "Single Nucleus RNA-seq Data Distribution", status = "primary",
                    solidHeader = TRUE, width = 12,
                    plotlyOutput("scrna_sunburst", height = "600px"))
              ),
              fluidRow(
                box(title = "Available Data in MATAmouse snRNA-seq", status = "primary",
                    solidHeader = TRUE, width = 12,
                    DT::dataTableOutput("data_summary_table"),
                    tags$p(style = "margin-top: 10px; font-size: 11px; color: #666; padding-top: 8px;",
                           "GA: Gastrocnemius | TA: Tibialis anterior | SOL: Soleus | DP: Diaphragm | EDL: Extensor digitorum longus"))
              )
      ),
      # Page 2: Gene Expression
      tabItem(tabName = "gene_query",
              # Dataset Info 버튼 + 테이블 (토글)
              fluidRow(
                column(12,
                       actionButton("show_dataset_info_btn_gene", "Dataset Info", 
                                    icon = icon("info-circle"),
                                    class = "btn-primary", style = "margin-bottom: 10px;"),
                       span("Click to view/hide dataset information", style = "margin-left: 10px; color: #888; font-size: 13px;"),
                       div(id = "dataset_info_panel_gene", style = "display: none;",
                           box(title = NULL, width = 12,
                               DTOutput("selected_datasets_table_gene")))
                )
              ),
              fluidRow(
                box(title = "Dataset Selection", status = "primary", solidHeader = TRUE, width = 12,
                    fluidRow(
                      column(width = 4,
                             selectInput("dataset", "Dataset:", choices = NULL)),
                      column(width = 4,
                             actionButton("load_dataset_btn", "Explore Data", icon = icon("download"),
                                          class = "btn-primary", style = "margin-top: 25px;"),
                             div(id = "load_progress", class = "progress-container", style = "display: none;",
                                 "Loading dataset and generating UMAP, this may take a moment..."))
                    )
                )
              ),
              # 초록색 legend (별도 row)
              fluidRow(
                box(width = 12, solidHeader = FALSE,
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
                                             tags$li(HTML("<strong>EC:</strong> Endothelial cell"))))),
                          column(6,
                                 div(style = "background: rgba(255,255,255,0.15); padding: 10px; border-radius: 5px;",
                                     tags$ul(style = "margin: 0; padding-left: 20px; font-size: 13px; line-height: 1.6;",
                                             tags$li(HTML("<strong>FB:</strong> Fibroblast")),
                                             tags$li(HTML("<strong>SMC:</strong> Smooth muscle cell")),
                                             tags$li(HTML("<strong>MAC:</strong> Macrophage")),
                                             tags$li(HTML("<strong>LymphEC:</strong> Lymphatic endothelial cell")),
                                             tags$li(HTML("<strong>Adipocyte:</strong> Adipocyte")),
                                             tags$li(HTML("<strong>Catabolic:</strong> Catabolic myonuclei")),
                                             tags$li(HTML("<strong>Denervated:</strong> Denervated myonuclei")))))
                        )
                    )
                )
              ),
              div(class = "row row-eq-height",
                  box(title = "Cellular Landscape", status = "primary", solidHeader = TRUE, width = 6,
                      div(id = "umap_hint", class = "progress-container",
                          style = "display: none; text-align: center; padding: 20px; font-size: 14px;",
                          icon("info-circle"), " Loading UMAP, this may take a moment..."),
                      tabsetPanel(id = "umap_tabs",
                                  tabPanel("Cell Types", br(),
                                           plotlyOutput("umap_celltypes_plot", height = "400px"),
                                           tags$p("Cell Type Composition", style = "font-size: 15px; font-weight: 600; color: #555; margin: 20px 0 0 10px;"),
                                           plotlyOutput("umap_celltype_bar", height = "300px")),
                                  tabPanel("Conditions", br(),
                                           plotlyOutput("umap_conditions_plot", height = "400px"),
                                           tags$p("Cell Type Composition", style = "font-size: 15px; font-weight: 600; color: #555; margin: 20px 0 0 10px;"),
                                           plotlyOutput("umap_condition_bar", height = "300px"))
                      )
                  ),
                  box(title = "Gene Expression", status = "primary", solidHeader = TRUE, width = 6,
                      div(id = "gene_hint", class = "progress-container",
                          style = "display: none; text-align: center; padding: 20px; font-size: 14px;",
                          icon("info-circle"), " Loading gene expression data..."),
                      fluidRow(
                        column(width = 8,
                               textInput("gene_input", "Gene Symbol:", value = "", placeholder = "Examples: Actb")),
                        column(width = 4,
                               actionButton("query_btn", "Analyze Gene", icon = icon("search"),
                                            class = "btn-primary", style = "margin-top: 25px;"),
                               div(id = "gene_progress", class = "progress-container", style = "display: none;",
                                   "Analyzing gene expression, please wait..."))
                      ),
                      div(style = "margin-top: 15px;",
                          plotlyOutput("umap_gene_plot", height = "350px")),
                      div(style = "margin-top: 15px;",
                          checkboxInput("vln_split_condition", "Split by Condition", value = FALSE),
                          conditionalPanel("!input.vln_split_condition",
                                           plotlyOutput("violin_plot", height = "350px")),
                          conditionalPanel("input.vln_split_condition",
                                           plotlyOutput("violin_plot_split", height = "350px")))
                  )
              )
      ),
      # Page 3: Heatmap for DEGs
      tabItem(tabName = "deg_heatmap",
              fluidRow(
                column(12,
                       actionButton("show_dataset_info_btn", "Dataset Info", 
                                    icon = icon("info-circle"),
                                    class = "btn-primary", style = "margin-bottom: 10px;"),
                       span("Click to view/hide dataset information", style = "margin-left: 10px; color: #888; font-size: 13px;"),
                       div(id = "dataset_info_panel", style = "display: none;",
                           box(title = NULL, width = 12,
                               DTOutput("selected_datasets_table"))))
              ),
              fluidRow(
                box(title = "DEG Heatmap Options", status = "primary", solidHeader = TRUE, width = 12,
                    fluidRow(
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
                      column(6,
                             conditionalPanel(condition = "input.gene_input_method == 'auto'",
                                              fluidRow(
                                                column(4, numericInput("top_genes", "Number of Top DEGs:", value = 20, min = 5, max = 100, step = 5)),
                                                column(4, numericInput("pval_threshold", "Adj.P-value Threshold:", value = 0.05, min = 0.001, max = 0.1, step = 0.001)),
                                                column(4, numericInput("logfc", "|Log2FC| Threshold:", value = 0.25, min = 0, max = 5, step = 0.1))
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
                                                column(4, numericInput("pathway_logfc", "|Log2FC| Threshold:", value = 0.25, min = 0, max = 5, step = 0.1))
                                              ))),
                      column(3, conditionalPanel(condition = "input.gene_input_method == 'manual' || input.gene_input_method == 'upload'",
                                                 actionButton("validate_genes_btn", "Validate Genes", icon = icon("check"),
                                                              class = "btn-primary", style = "margin-top: 25px;")))
                    ),
                    conditionalPanel(condition = "input.gene_input_method == 'manual' || input.gene_input_method == 'upload'",
                                     fluidRow(column(12, uiOutput("gene_validation_info")))),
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
                                                 tags$li(HTML("<strong>EC:</strong> Endothelial cell"))))),
                              column(6,
                                     div(style = "background: rgba(255,255,255,0.15); padding: 10px; border-radius: 5px;",
                                         tags$ul(style = "margin: 0; padding-left: 20px; font-size: 13px; line-height: 1.6;",
                                                 tags$li(HTML("<strong>FB:</strong> Fibroblast")),
                                                 tags$li(HTML("<strong>SMC:</strong> Smooth muscle cell")),
                                                 tags$li(HTML("<strong>MAC:</strong> Macrophage")),
                                                 tags$li(HTML("<strong>LymphEC:</strong> Lymphatic endothelial cell")),
                                                 tags$li(HTML("<strong>Adipocyte:</strong> Adipocyte")),
                                                 tags$li(HTML("<strong>Catabolic:</strong> Catabolic myonuclei")),
                                                 tags$li(HTML("<strong>Denervated:</strong> Denervated myonuclei")))))
                            )
                        )
                    )
                )
              ),
              fluidRow(
                box(title = "Interactive Differential Expression Heatmap", status = "primary", align = "center",
                    solidHeader = TRUE, width = 12,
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
                    div(style = "overflow-x: auto; overflow-y: auto; max-height: 800px; width: 100%;",
                        uiOutput("deg_heatmap_interactive_ui"))
                )
              )
      ),
      # Page 4: ORA Pathway Heatmap
      tabItem(tabName = "ora_heatmap",
              # Dataset Info Box
              fluidRow(
                column(12,
                       actionButton("show_dataset_info_btn_ora", "Dataset Info",
                                    icon = icon("info-circle"),
                                    class = "btn-primary", style = "margin-bottom: 10px;"),
                       span("Click to view/hide dataset information",
                            style = "margin-left: 10px; color: #888; font-size: 13px;"),
                       div(id = "dataset_info_panel_ora", style = "display: none;",
                           box(title = NULL, width = 12,
                               DTOutput("selected_datasets_table_ora")))
                )
              ),
              
              fluidRow(
                box(width = 12, title = "Over-Representation Analysis Heatmap Options", status = "primary", solidHeader = TRUE,
                    
                    fluidRow(
                      column(width = 3, selectInput("ora_dataset", "Dataset:", choices = NULL, multiple = TRUE)),
                      column(width = 2, selectInput("ora_celltype", "Cell Type:", choices = c("All"), selected = "All", multiple = TRUE)),
                      column(width = 3, radioButtons("ora_database", "Gene Set Database (MSigDB):",
                                                     choices = c("C2 (KEGG, Reactome, WikiPathways)" = "C2", "Hallmark"),
                                                     selected = "C2", inline = FALSE)),
                      column(width = 2, selectInput("ora_direction", "DEG Direction:",
                                                    choices = c("All", "Up-regulated" = "Up", "Down-regulated" = "Down"),
                                                    selected = "All")),
                      column(width = 2,
                             div(style = "margin-top: 25px;",
                                 actionButton("generate_ora_btn", "Generate Heatmap", icon = icon("chart-column"),
                                              class = "btn-primary")))
                    ),
                    
                    # Pathway Input Section
                    div(style = "border-top: 2px solid #ddd; margin: 15px 0;"),
                    h5("Gene Set Filtering Options", style = "color: #1F6FEB; margin: 10px 0;"),
                    fluidRow(
                      column(3, radioButtons("ora_input_method", "Gene Set Input:",
                                             choices = list("Top Enriched Gene Sets" = "auto", "Manual Gene Set List" = "manual"),
                                             selected = "auto")),
                      column(9,
                             conditionalPanel(condition = "input.ora_input_method == 'auto'",
                                              conditionalPanel(
                                                condition = "input.ora_database == 'C2'",
                                                fluidRow(
                                                  column(4, selectInput("ora_c2_sub", "Database Source:",
                                                                        choices = c("All" = "All", "KEGG" = "KEGG", "REACTOME" = "REACTOME", "WikiPathways (WP)" = "WP"),
                                                                        selected = "All")),
                                                  column(4, numericInput("ora_top_pathways", "Top N Gene Sets:", value = 20, min = 5, max = 50, step = 5)),
                                                  column(4, numericInput("ora_pval_threshold", "Adj.P-value Threshold:", value = 0.05, min = 0.001, max = 0.1, step = 0.001))
                                                )
                                              ),
                                              conditionalPanel(
                                                condition = "input.ora_database != 'C2'",
                                                fluidRow(
                                                  column(6, numericInput("ora_top_pathways", "Top N Gene Sets:", value = 20, min = 5, max = 50, step = 5)),
                                                  column(6, numericInput("ora_pval_threshold", "Adj.P-value Threshold:", value = 0.05, min = 0.001, max = 0.1, step = 0.001))
                                                )
                                              )
                             ),
                             conditionalPanel(condition = "input.ora_input_method == 'manual'",
                                              selectizeInput("ora_manual_pathways", "Gene Sets:",
                                                             choices = NULL, multiple = TRUE,
                                                             options = list(maxOptions = 20000,
                                                                            plugins = list("remove_button"),
                                                                            closeAfterSelect = FALSE,
                                                                            placeholder = "Gene sets can be filtered after clicking Generate Heatmap.")))
                      )
                    ),
                    
                    # Progress indicator
                    div(id = "ora_heatmap_progress", class = "progress-container", style = "display: none;",
                        "Generating heatmap, this may take a few moments...")
                )
              ),
              
              # Summary box
              fluidRow(
                box(width = 12, solidHeader = FALSE,
                    uiOutput("dataset_selection_info_ora"),
                    div(style = "margin-top: 15px;",
                        div(style = "background: linear-gradient(135deg, #28a745 0%, #20c997 100%); color: white; padding: 15px; border-radius: 8px; margin-bottom: 15px;",
                            h5("\U0001f52c Cell Type Legend", style = "margin: 0 0 15px 0; font-size: 16px;"),
                            p("Reference for cell type abbreviations used in heatmap column names:",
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
                                                 tags$li(HTML("<strong>EC:</strong> Endothelial cell"))))),
                              column(6,
                                     div(style = "background: rgba(255,255,255,0.15); padding: 10px; border-radius: 5px;",
                                         tags$ul(style = "margin: 0; padding-left: 20px; font-size: 13px; line-height: 1.6;",
                                                 tags$li(HTML("<strong>FB:</strong> Fibroblast")),
                                                 tags$li(HTML("<strong>SMC:</strong> Smooth muscle cell")),
                                                 tags$li(HTML("<strong>MAC:</strong> Macrophage")),
                                                 tags$li(HTML("<strong>LymphEC:</strong> Lymphatic endothelial cell")),
                                                 tags$li(HTML("<strong>Adipocyte:</strong> Adipocyte")),
                                                 tags$li(HTML("<strong>Catabolic:</strong> Catabolic myonuclei")),
                                                 tags$li(HTML("<strong>Denervated:</strong> Denervated myonuclei")))))
                            )
                        )
                    )
                )
              ),
              
              # Heatmap Box
              fluidRow(
                box(title = "Interactive Over-Representation Analysis Heatmap", status = "primary", align = "center",
                    solidHeader = TRUE, width = 12,
                    
                    # Clustering and Visualization Options
                    fluidRow(
                      column(12,
                             div(style = "background-color: #f8f9fa; padding: 15px; border-radius: 5px; margin-bottom: 15px; border-left: 4px solid #17a2b8;",
                                 h5("Heatmap Settings", style = "color: #1F6FEB; margin: 0 0 15px 0;"),
                                 
                                 fluidRow(
                                   column(3, selectInput("ora_row_cluster", "Distance Method (Gene Set):", selected = "Spearman",
                                                         choices = c("None", "Spearman", "Pearson", "Euclidean"))),
                                   column(3, selectInput("ora_col_cluster", "Distance Method (Dataset):", selected = "Spearman",
                                                         choices = c("None", "Spearman", "Pearson", "Euclidean"))),
                                   column(3, selectInput("ora_heatmaply_colors", "Color Palette:",
                                                         choices = c("Red" = "Reds", "Blue" = "Blues",
                                                                     "viridis" = "viridis", "plasma" = "plasma"),
                                                         selected = "Reds")),
                                   column(3, numericInput("ora_scale", "-log10(Adj.P) Scale:", value = 5, min = 1, max = 20, step = 1))
                                 ),
                                 
                                 div(style = "border-top: 1px solid #dee2e6; margin: 15px 0 10px 0; padding-top: 15px;"),
                                 h5("Clustering Display", style = "color: #1F6FEB; margin: 0 0 10px 0;"),
                                 fluidRow(
                                   column(3, checkboxInput("ora_show_row_dend", "Gene Set Dendrogram", value = TRUE)),
                                   column(3, checkboxInput("ora_show_col_dend", "Dataset Dendrogram", value = TRUE)),
                                   column(3, checkboxInput("ora_hide_pathway_names", "Auto-hide Gene Set Names (>20)", value = TRUE)),
                                   column(3, radioButtons("ora_side_color", "Color Bar:", choices = c("Model", "Cell Type"), selected = "Model", inline = TRUE))
                                 )
                             )
                      )
                    ),
                    div(style = "overflow-x: auto; overflow-y: auto; max-height: 1180px; width: 100%; padding-bottom: 8px;",
                        uiOutput("ora_heatmap_interactive_ui"))
                )
              )
      ),
      
      # Page 5: Signature Score
      tabItem(tabName = "module_score",
              fluidRow(
                column(12,
                       actionButton("show_dataset_info_btn_ms", "Dataset Info",
                                    icon = icon("info-circle"),
                                    class = "btn-primary", style = "margin-bottom: 10px;"),
                       span("Click to view/hide dataset information",
                            style = "margin-left: 10px; color: #888; font-size: 13px;"),
                       div(id = "dataset_info_panel_ms", style = "display: none;",
                           box(title = NULL, width = 12,
                               DTOutput("selected_datasets_table_ms")))
                )
              ),
              fluidRow(
                box(width = 12, title = "Signature Score Options", status = "primary", solidHeader = TRUE,
                    fluidRow(
                      column(width = 4, selectizeInput("ms_dataset", "Dataset:", choices = NULL, multiple = TRUE)),
                      column(width = 4, selectInput("ms_celltype", "Cell Type:", choices = c("All"), selected = "All", multiple = TRUE))
                    ),
                    fluidRow(
                      column(3, radioButtons("ms_input_method", "Gene Set Input:",
                                             choices = list("Genes in Selected Gene Set" = "pathway", "Manual Gene List" = "manual", "Upload Gene File" = "upload"),
                                             selected = "pathway")),
                      column(6,
                             conditionalPanel(condition = "input.ms_input_method == 'pathway'",
                                              selectizeInput("ms_pathways", "Gene Sets (max. 6):",
                                                             choices = NULL, multiple = TRUE,
                                                             options = list(maxOptions = 20000,
                                                                            maxItems = 6,
                                                                            plugins = list("remove_button"),
                                                                            closeAfterSelect = FALSE,
                                                                            placeholder = "Select C2 or Hallmark gene sets"))),
                             conditionalPanel(condition = "input.ms_input_method == 'manual'",
                                              textAreaInput("ms_manual_genes", "Gene Symbols (comma or newline separated):",
                                                            placeholder = "Examples: Actb, Gapdh, Myh1", height = "80px")),
                             conditionalPanel(condition = "input.ms_input_method == 'upload'",
                                              fileInput("ms_gene_file", "Gene List File (.txt, one gene per line):", accept = c(".txt")))),
                      column(3,
                             conditionalPanel(condition = "input.ms_input_method == 'manual' || input.ms_input_method == 'upload'",
                                              div(style = "margin-top: 25px;",
                                                  actionButton("ms_validate_genes_btn", "Validate Genes", icon = icon("check"),
                                                               class = "btn-primary"))),
                             conditionalPanel(condition = "input.ms_input_method == 'pathway'",
                                              div(style = "margin-top: 25px;",
                                                  actionButton("calculate_ms_btn", "Generate Plot", icon = icon("chart-column"),
                                                               class = "btn-primary"))))
                    ),
                    conditionalPanel(condition = "input.ms_input_method == 'manual' || input.ms_input_method == 'upload'",
                                     fluidRow(column(12, uiOutput("ms_gene_validation_info"))),
                                     fluidRow(column(6, actionButton("calculate_ms_btn2", "Generate Plot", icon = icon("chart-column"),
                                                                     class = "btn-primary", style = "margin: 10px 0;")))
                    ),
                    
                    div(id = "ms_progress", class = "progress-container", style = "display: none;",
                        "Calculating signature scores...")
                )
              ),
              
              fluidRow(
                box(width = 12, solidHeader = FALSE,
                    uiOutput("ms_summary_info"),
                    div(style = "margin-top: 15px;",
                        div(style = "background: linear-gradient(135deg, #28a745 0%, #20c997 100%); color: white; padding: 15px; border-radius: 8px; margin-bottom: 15px;",
                            h5("\U0001f52c Cell Type Legend", style = "margin: 0 0 15px 0; font-size: 16px;"),
                            p("Reference for cell type abbreviations used in plot:",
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
                                                 tags$li(HTML("<strong>EC:</strong> Endothelial cell"))))),
                              column(6,
                                     div(style = "background: rgba(255,255,255,0.15); padding: 10px; border-radius: 5px;",
                                         tags$ul(style = "margin: 0; padding-left: 20px; font-size: 13px; line-height: 1.6;",
                                                 tags$li(HTML("<strong>FB:</strong> Fibroblast")),
                                                 tags$li(HTML("<strong>SMC:</strong> Smooth muscle cell")),
                                                 tags$li(HTML("<strong>MAC:</strong> Macrophage")),
                                                 tags$li(HTML("<strong>LymphEC:</strong> Lymphatic endothelial cell")),
                                                 tags$li(HTML("<strong>Adipocyte:</strong> Adipocyte")),
                                                 tags$li(HTML("<strong>Catabolic:</strong> Catabolic myonuclei")),
                                                 tags$li(HTML("<strong>Denervated:</strong> Denervated myonuclei")))))
                            )
                        )
                    )
                )
              ),
              
              fluidRow(
                box(title = "Signature Score", status = "primary", solidHeader = TRUE, width = 12,
                    tags$p(HTML("<em>* p < 0.05 (Wilcoxon rank-sum test)</em>"),
                           style = "color: #6B7280; font-size: 12px; margin-bottom: 10px;"),
                    radioButtons("ms_view_mode", NULL,
                                 choices = c("Compare Conditions" = "split",
                                             "Compare Cell Types per Condition" = "merge_per_cond"),
                                 selected = "split", inline = TRUE),
                    conditionalPanel(condition = "input.ms_view_mode == 'merge_per_cond'",
                                     selectInput("ms_select_condition", "Condition:",
                                                 choices = c("All"), selected = "All")),
                    div(style = "overflow-x: auto; overflow-y: auto; width: 100%;",
                        uiOutput("ms_violin_plot_ui")))
              )
      )
    )
  )
)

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
  unified_font_family <- "-apple-system, BlinkMacSystemFont, Segoe UI, Roboto, Apple SD Gothic Neo, Noto Sans KR, sans-serif"
  
  # Pathway name formatting (convert UPPER_CASE to readable names)
  term_exchange_df <- tryCatch(read.csv("Data/term_exchange.csv"), error = function(e) data.frame(orig = character(0), to = character(0)))
  pathway_bio_term_case <- setNames(term_exchange_df[,2], term_exchange_df[,1])
  
  title_case_word <- function(x) {
    x_lower <- tolower(x)
    paste0(toupper(substr(x_lower, 1, 1)), substr(x_lower, 2, nchar(x_lower)))
  }
  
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
    pieces <- vapply(pieces, function(piece) {
      if (grepl("^[A-Za-z0-9]+$", piece)) format_bio_pathway_word(piece) else piece
    }, character(1))
    paste0(pieces, collapse = "")
  }
  
  # Pathway ID mapping (gs_name → new.id)
  pathway_id_mapping <- tryCatch({
    m <- read.csv("Data/C2_HM_ID_mapping.csv", stringsAsFactors = FALSE)
    setNames(m$new.id, m$gs_name)
  }, error = function(e) character(0))
  
  format_pathway_name <- function(pathway_names) {
    vapply(pathway_names, function(name) {
      name <- as.character(name)
      # Use mapping if available
      if (name %in% names(pathway_id_mapping)) return(pathway_id_mapping[[name]])
      # Fallback: rule-based formatting
      if (grepl("^KEGG_", name)) { db <- "[KEGG]"; rest <- sub("^KEGG_", "", name) }
      else if (grepl("^WIKIPATHWAYS_|^WP_", name)) { db <- "[WP]"; rest <- sub("^WIKIPATHWAYS_|^WP_", "", name) }
      else if (grepl("^REACTOME_", name)) { db <- "[REACTOME]"; rest <- sub("^REACTOME_", "", name) }
      else if (grepl("^HALLMARK_", name)) { db <- "[HALLMARK]"; rest <- sub("^HALLMARK_", "", name) }
      else { db <- ""; rest <- name }
      rest <- gsub("_", " ", rest)
      rest <- gsub("\\s+", " ", trimws(rest))
      if (!nzchar(rest)) return(db)
      words <- strsplit(rest, "\\s+")[[1]]
      formatted <- paste(vapply(words, format_bio_pathway_token, character(1)), collapse = " ")
      if (nzchar(db)) paste(db, formatted) else formatted
    }, character(1), USE.NAMES = FALSE)
  }
  
  safe_execute <- function(expr, error_message = "An error occurred") {
    tryCatch(expr, error = function(e) {
      showNotification(paste(error_message, ":", e$message), duration = 10)
      return(NULL)
    })
  }
  
  user_gene_list <- reactiveVal(NULL)
  gene_validation_results <- reactiveVal(NULL)
  deg_datasets <- reactiveVal(list())
  processed_deg_data <- reactiveVal(NULL)
  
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
  
  observeEvent(input$ora_scale, {
    if (is.null(input$ora_scale) || is.na(input$ora_scale) || input$ora_scale <= 0) {
      updateNumericInput(session, "ora_scale", value = 1)
      showNotification("\u26a0\ufe0f -log10(Adj.P) Scale must be > 0. Reset to 1.", type = "warning")
    }
  })
  
  observeEvent(input$ora_top_pathways, {
    if (!is.null(input$ora_top_pathways) && input$ora_top_pathways > 50) {
      updateNumericInput(session, "ora_top_pathways", value = 50)
      showNotification("\u26a0\ufe0f Top N Gene Sets cannot exceed 50. Reset to 50.", type = "warning")
    }
  })
  
  sample_info_data <- reactive({
    sdata <- read_excel("Data/Metatable.xlsx")
    sdata <- sdata[sdata[["Data type"]] == "snRNA-seq", ]
    as.data.table(sdata)
  })
  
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
    
    data_agg <- as.data.frame(filtered_data) %>%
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
  
  output$scrna_sunburst <- renderPlotly({
    data <- sample_info_data()
    create_sunburst_chart(data, "snRNA-seq", "Single Nucleus RNA-seq Distribution")
  })
  
  seurat_objects <- reactiveVal(list())
  
  available_datasets <- reactive({
    safe_execute({
      rds_path <- "Data/seurat_objects/"
      if (!dir.exists(rds_path)) {
        showNotification("Seurat objects directory not found. Please check Data/seurat_objects/")
        return(character(0))
      }
      rds_files <- list.files(path = rds_path, pattern = "\\.rds$", full.names = FALSE)
      if (length(rds_files) == 0) {
        showNotification("No RDS files found in Data/seurat_objects/")
      }
      dataset_names <- tools::file_path_sans_ext(rds_files)
      data_in_table <- sample_info_data()
      dataset_names <- intersect(dataset_names, data_in_table$MA_ID)
      return(dataset_names)
    }, "Failed to discover available datasets")
  })
  
  observe({
    dataset_names <- available_datasets()
    if (length(dataset_names) > 0) {
      updateSelectInput(session, "dataset",
                        choices = dataset_names, selected = dataset_names[1])
    } else {
      updateSelectInput(session, "dataset", choices = character(0))
    }
  })
  
  load_seurat_object <- function(dataset_name) {
    if (is.null(dataset_name) || dataset_name == "" || is.na(dataset_name)) {
      showNotification("Invalid dataset name")
      return(NULL)
    }
    current_objects <- seurat_objects()
    if (dataset_name %in% names(current_objects)) {
      showNotification(paste("Dataset", dataset_name, "already loaded!"))
      return(current_objects[[dataset_name]])
    }
    rds_path <- "Data/seurat_objects/"
    file_path <- file.path(rds_path, paste0(dataset_name, ".rds"))
    if (!file.exists(file_path)) {
      showNotification(paste("File not found:", dataset_name))
      return(NULL)
    }
    showNotification(paste("Loading dataset:", dataset_name, "..."),
                     duration = NULL, id = "loading_notification")
    seurat_obj <- safe_execute({
      obj <- readRDS(file_path)
      if (!inherits(obj, "Seurat")) stop("Loaded object is not a valid Seurat object")
      if (!"umap" %in% names(obj@reductions)) {
        showNotification(paste("Warning: UMAP reduction not found in", dataset_name))
      }
      current_objects[[dataset_name]] <- obj
      seurat_objects(current_objects)
      removeNotification("loading_notification")
      showNotification(paste("Dataset", dataset_name, "loaded successfully!"), duration = 3)
      return(obj)
    }, paste("Failed to load dataset:", dataset_name))
    removeNotification("loading_notification")
    return(seurat_obj)
  }
  
  output$data_summary_table <- renderDT({
    data <- copy(sample_info_data())
    setnames(data, "Disease/treatment", "Model", skip_absent = TRUE)
    desired_cols <- c("Model", "MA_ID", "GSE/SRA ID", "Tissue/cell", "Sex", "Mouse Strain", "Intervention Duration", "Control description", "Model description")
    available_cols <- intersect(desired_cols, colnames(data))
    remaining_cols <- setdiff(colnames(data), c(available_cols, "Data type", "Stage", "Use"))
    data <- data[, c(available_cols, remaining_cols), with = FALSE]
    # Remove rows where all display columns are NA
    all_na_rows <- apply(data, 1, function(row) all(is.na(row) | row == ""))
    data <- data[!all_na_rows, ]
    # Replace NA with empty string
    for (col in names(data)) data[is.na(get(col)) | get(col) == "", (col) := ""]
    datatable(data, options = list(pageLength = 15, scrollX = TRUE, order = list(list(0, "asc"))),
              rownames = FALSE, class = "cell-border stripe hover", filter = "top", selection = "none")
  })
  
  observe({
    data <- sample_info_data()
    if (is.null(data) || !is.data.frame(data) || nrow(data) == 0) {
      deg_datasets(list())
      updateSelectInput(session, "deg_dataset", choices = character(0))
      updateSelectInput(session, "celltype", choices = "All")
      return()
    }
    deg_list <- list()
    for (study_id in data$MA_ID) {
      file_path <- paste0("Data/GSE_DEG_DATA/", study_id, ".csv")
      if (file.exists(file_path)) {
        deg_data <- tryCatch({
          deg_data <- as.data.frame(fread(file_path))
          col_map <- c("log2FoldChange" = "logFC", "padj" = "adj_pvalue")
          for (old in names(col_map)) {
            if (old %in% colnames(deg_data) && !col_map[old] %in% colnames(deg_data)) {
              colnames(deg_data)[colnames(deg_data) == old] <- col_map[old]
            }
          }
          if (!is.data.frame(deg_data) || nrow(deg_data) == 0) {
            warning(paste("Empty or invalid data frame for:", study_id))
            NULL
          } else {
            required_cols <- c("Symbol", "logFC", "pvalue", "adj_pvalue", "celltype")
            missing_cols <- setdiff(required_cols, colnames(deg_data))
            if (length(missing_cols) > 0) {
              warning(paste("Missing columns in", study_id, ":", paste(missing_cols, collapse = ", ")))
              NULL
            } else {
              deg_data$Symbol <- as.character(deg_data$Symbol)
              deg_data$logFC <- as.numeric(deg_data$logFC)
              deg_data$pvalue <- as.numeric(deg_data$pvalue)
              deg_data$adj_pvalue <- as.numeric(deg_data$adj_pvalue)
              deg_data$celltype <- as.character(deg_data$celltype)
              valid_rows <- !is.na(deg_data$Symbol) &
                !is.na(deg_data$logFC) &
                deg_data$Symbol != ""
              deg_data_clean <- deg_data[valid_rows, ]
              if (nrow(deg_data_clean) == 0) {
                warning(paste("No valid rows after cleaning for:", study_id))
                NULL
              } else {
                deg_data_clean
              }
            }
          }
        }, error = function(e) {
          warning(paste("Error loading", study_id, ":", e$message))
          NULL
        })
        if (!is.null(deg_data)) {
          deg_list[[study_id]] <- deg_data
        }
      }
    }
    deg_datasets(deg_list)
    isolate({
      if (length(deg_list) > 0) {
        available_studies <- names(deg_list)
        data_in_table <- sample_info_data()
        available_studies <- intersect(available_studies, data_in_table$MA_ID)
        model_choices <- character(0)
        if (nrow(data) > 0) {
          for (model in unique(data[["Disease/treatment"]])) {
            model_studies <- data$MA_ID[data[["Disease/treatment"]] == model]
            available_model_studies <- intersect(model_studies, available_studies)
            if (length(available_model_studies) > 0) {
              model_choices <- c(model_choices, paste0(model, "_all"))
            }
          }
        }
        all_choices <- c("All", model_choices, available_studies)
        updateSelectInput(session, "deg_dataset",
                          choices = all_choices,
                          selected = if (length(available_studies) > 0) "Denervation_all" else NULL)
        showNotification(paste("Loaded", length(deg_list), "DEG datasets successfully"), duration = 3)
      } else {
        updateSelectInput(session, "deg_dataset", choices = character(0))
        showNotification("No DEG datasets could be loaded. Please check the Data/GSE_DEG_DATA/ directory.",
                         type = "error", duration = 5)
      }
    })
    isolate({
      all_celltypes <- character(0)
      for (dataset in deg_list) {
        if (is.data.frame(dataset) && "celltype" %in% colnames(dataset)) {
          all_celltypes <- c(all_celltypes, unique(dataset$celltype))
        }
      }
      celltype_choices <- c("All", sort(unique(all_celltypes[!is.na(all_celltypes) & all_celltypes != ""])))
      updateSelectInput(session, "celltype", choices = celltype_choices, selected = "All")
    })
  })
  
  # Handle celltype "All" toggle: if "All" is selected, ignore other selections
  celltype_prev <- reactiveVal("All")
  observeEvent(input$celltype, {
    sel <- input$celltype
    if (is.null(sel) || length(sel) <= 1) { celltype_prev(sel); return() }
    prev <- celltype_prev()
    if ("All" %in% sel && !("All" %in% prev)) {
      updateSelectInput(session, "celltype", selected = "All")
      celltype_prev("All")
    } else if ("All" %in% sel) {
      updateSelectInput(session, "celltype", selected = setdiff(sel, "All"))
      celltype_prev(setdiff(sel, "All"))
    } else { celltype_prev(sel) }
  }, ignoreInit = TRUE)
  
  # Same for ORA celltype
  ora_celltype_prev <- reactiveVal("All")
  observeEvent(input$ora_celltype, {
    sel <- input$ora_celltype
    if (is.null(sel) || length(sel) <= 1) { ora_celltype_prev(sel); return() }
    prev <- ora_celltype_prev()
    if ("All" %in% sel && !("All" %in% prev)) {
      updateSelectInput(session, "ora_celltype", selected = "All")
      ora_celltype_prev("All")
    } else if ("All" %in% sel) {
      updateSelectInput(session, "ora_celltype", selected = setdiff(sel, "All"))
      ora_celltype_prev(setdiff(sel, "All"))
    } else { ora_celltype_prev(sel) }
  }, ignoreInit = TRUE)
  
  ora_dataset_prev <- reactiveVal("All")
  observeEvent(input$ora_dataset, {
    sel <- input$ora_dataset
    if (is.null(sel)) return()
    prev <- ora_dataset_prev()
    # Bidirectional All handling
    if (length(sel) > 1 && "All" %in% sel) {
      if (!("All" %in% prev)) {
        updateSelectInput(session, "ora_dataset", selected = "All")
        ora_dataset_prev("All")
      } else {
        updateSelectInput(session, "ora_dataset", selected = setdiff(sel, "All"))
        ora_dataset_prev(setdiff(sel, "All"))
      }
      return()
    }
    ora_dataset_prev(sel)
    # Update celltype choices
    ora_list <- ora_datasets()
    data <- sample_info_data()
    if (!is.null(ora_list) && !is.null(data)) {
      available_studies <- intersect(names(ora_list), data$MA_ID)
      resolved_ids <- character(0)
      for (s in sel) {
        if (s == "All") { resolved_ids <- available_studies; break }
        else if (grepl("_all$", s)) {
          model <- sub("_all$", "", s)
          resolved_ids <- c(resolved_ids, intersect(data$MA_ID[data[["Disease/treatment"]] == model], available_studies))
        } else { resolved_ids <- c(resolved_ids, s) }
      }
      resolved_ids <- unique(resolved_ids)
      all_ct <- unique(unlist(lapply(ora_list[intersect(resolved_ids, names(ora_list))], function(d) unique(d$celltype))))
      updateSelectInput(session, "ora_celltype", choices = c("All", sort(all_ct)), selected = "All")
    }
  }, ignoreInit = TRUE)
  
  deg_dataset_prev <- reactiveVal(NULL)
  # Remove individual datasets already covered by All / Model_all
  observeEvent(input$deg_dataset, {
    sel <- input$deg_dataset
    if (is.null(sel)) return()
    
    prev <- deg_dataset_prev()
    # If All was previously selected and now there are more items, remove All
    if (!is.null(prev) && "All" %in% prev && length(sel) > 1 && "All" %in% sel) {
      sel <- setdiff(sel, "All")
      updateSelectInput(session, "deg_dataset", selected = sel)
      deg_dataset_prev(sel)
      return()
    }
    # Same for model_all: if model_all was in prev and individual from same model added
    
    data <- sample_info_data()
    deg_avail <- deg_datasets()
    if (is.null(data) || length(deg_avail) == 0) { deg_dataset_prev(sel); return() }
    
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
      deg_dataset_prev(clean_sel)
    } else {
      deg_dataset_prev(sel)
    }
    # Update celltype choices based on selected datasets
    deg_avail_data <- deg_datasets()
    resolved <- unique(unlist(mapping[intersect(clean_sel, names(mapping))]))
    resolved <- unique(c(resolved, intersect(clean_sel, available_studies)))
    all_ct <- character(0)
    for (sid in resolved) {
      if (sid %in% names(deg_avail_data) && "celltype" %in% colnames(deg_avail_data[[sid]])) {
        all_ct <- c(all_ct, unique(deg_avail_data[[sid]]$celltype))
      }
    }
    all_ct <- sort(unique(all_ct[!is.na(all_ct) & all_ct != ""]))
    updateSelectInput(session, "celltype", choices = c("All", all_ct), selected = "All")
  }, ignoreInit = TRUE)
  
  observeEvent(input$validate_genes_btn, {
    genes <- character(0)
    safe_execute({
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
        genes <- unique(all_genes)
      }
      if (length(genes) == 0) {
        showNotification("No valid genes found")
        return()
      }
      deg_data <- deg_datasets()
      if (length(deg_data) == 0) {
        showNotification("No DEG datasets loaded. Please select a dataset first.")
        return()
      }
      # Only validate against selected datasets
      data <- sample_info_data()
      sample.label <- list()
      sample.label[["All"]] <- names(deg_data)
      for (model in unique(data[["Disease/treatment"]])) {
        model_studies <- data$MA_ID[data[["Disease/treatment"]] == model]
        available_model_studies <- intersect(model_studies, names(deg_data))
        if (length(available_model_studies) > 0) sample.label[[paste0(model, "_all")]] <- available_model_studies
      }
      for (study_id in names(deg_data)) sample.label[[study_id]] <- study_id
      selected_samples <- unique(unlist(sample.label[input$deg_dataset]))
      if (length(selected_samples) > 0) deg_data <- deg_data[intersect(names(deg_data), selected_samples)]
      gene_lists <- lapply(deg_data, function(x) {
        if (is.data.frame(x) && "Symbol" %in% colnames(x)) {
          return(x$Symbol[!is.na(x$Symbol)])
        } else {
          return(character(0))
        }
      })
      all_genes <- unique(unlist(gene_lists))
      if (length(all_genes) == 0) {
        showNotification("No genes found in DEG datasets")
        return()
      }
      found_genes <- genes[genes %in% all_genes]
      missing_genes <- genes[!genes %in% all_genes]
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
        total = length(genes), found = length(found_genes),
        missing = length(missing_genes), missing_genes = missing_genes))
      if (length(missing_genes) == 0) {
        showNotification(paste("\u2713 All", length(found_genes), "genes found!"))
      } else if (length(found_genes) > 0) {
        showNotification(paste("Found:", length(found_genes), "| Missing:", length(missing_genes)))
      } else {
        showNotification("No genes found! Check gene symbols and dataset selection.")
      }
    }, "Gene validation failed")
  })
  
  output$gene_validation_info <- renderUI({
    results <- gene_validation_results()
    if (is.null(results)) return(NULL)
    div(style = "background-color: #f5f5f5; padding: 8px; border-radius: 3px; margin: 5px 0; font-size: 11px;",
        p(paste("Found:", results$found, "/", results$total), style = "margin: 0;"),
        if (results$missing > 0) p(paste("Missing:", paste(head(results$missing_genes, 3), collapse = ", "),
                                         if (results$missing > 3) "..." else ""), style = "color: orange; margin: 0;"))
  })
  
  observeEvent(input$generate_heatmap_btn, {
    req(input$deg_dataset)
    if (!is.null(input$logfc) && input$logfc <= 0) {
      updateNumericInput(session, "logfc", value = 0.5)
      showNotification("\u26a0\ufe0f |Log2FC| threshold must be > 0. Reset to 0.5.", type = "warning")
      return()
    }
    shinyjs::show("heatmap_progress")
    updateActionButton(session, "generate_heatmap_btn", label = "Generating...", icon = icon("spinner", class = "fa-spin"))
    on.exit({
      shinyjs::hide("heatmap_progress")
      updateActionButton(session, "generate_heatmap_btn", label = "Generate Heatmap", icon = icon("chart-column"))
    })
    safe_execute({
      processed_deg_data(NULL)
      data <- sample_info_data()
      if (is.null(data) || !is.data.frame(data) || nrow(data) == 0) {
        showNotification("No valid dataset selected")
        return()
      }
      sample.label <- list()
      deg_data_available <- deg_datasets()
      sample.label[["All"]] <- names(deg_data_available)
      for (model in unique(data[["Disease/treatment"]])) {
        model_studies <- data$MA_ID[data[["Disease/treatment"]] == model]
        available_model_studies <- intersect(model_studies, names(deg_data_available))
        if (length(available_model_studies) > 0) {
          sample.label[[paste0(model, "_all")]] <- available_model_studies
        }
      }
      for (study_id in names(deg_data_available)) {
        sample.label[[study_id]] <- study_id
      }
      selected_samples <- unique(unlist(sample.label[input$deg_dataset]))
      if (length(selected_samples) == 0) {
        showNotification("No samples selected")
        return()
      }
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
        data_subset$Symbol <- as.character(data_subset$Symbol)
        data_subset$logFC <- as.numeric(data_subset$logFC)
        data_subset$pvalue <- as.numeric(data_subset$pvalue)
        data_subset$adj_pvalue <- as.numeric(data_subset$adj_pvalue)
        data_subset$celltype <- as.character(data_subset$celltype)
        data_subset <- data_subset[!is.na(data_subset$Symbol) &
                                     !is.na(data_subset$logFC) &
                                     data_subset$Symbol != "", ]
        if (nrow(data_subset) > 0) {
          data_subset <- data_subset[, required_cols, drop = FALSE]
          data_subset$sample <- i
          standardized_list[[i]] <- data_subset
        }
      }
      if (length(standardized_list) == 0) {
        showNotification("No valid data after processing")
        return()
      }
      deg_data <- do.call(rbind, standardized_list)
      if (is.null(deg_data) || nrow(deg_data) == 0) {
        showNotification("No DEG data available after processing")
        return()
      }
      deg_data$comparison <- paste0(deg_data$celltype, "_", deg_data$sample)
      if (!("All" %in% input$celltype)) {
        deg_data <- deg_data[deg_data$celltype %in% input$celltype, ]
        if (nrow(deg_data) == 0) {
          showNotification(paste("No data found for cell type:", input$celltype))
          return()
        }
      }
      deg_data_filtered <- deg_data[!is.na(deg_data$adj_pvalue) &
                                      !is.na(deg_data$logFC) &
                                      deg_data$adj_pvalue <= input$pval_threshold &
                                      abs(deg_data$logFC) >= input$logfc, ]
      if (nrow(deg_data_filtered) == 0) {
        showNotification("No genes meet the significance thresholds")
        return()
      }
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
          showNotification("Please select at least one gene set", type = "warning")
          return()
        }
        pathway_info <- load_heatmap_pathway_gene_table()
        if (is.null(pathway_info)) {
          showNotification("Gene set list file could not be loaded", type = "error")
          return()
        }
        pathway_col <- intersect(c("gs_name", "pathway", "pathway_name", "term", "name"), names(pathway_info))[1]
        symbol_col <- intersect(c("gene_symbol", "symbol", "gene_name", "human_gene_symbol"), names(pathway_info))[1]
        if (is.na(pathway_col) || is.na(symbol_col)) {
          showNotification("Gene set table format not recognized", type = "error")
          return()
        }
        pathway_dt <- pathway_info[as.character(get(pathway_col)) %in% selected_pathways]
        pathway_symbols <- unique(as.character(pathway_dt[[symbol_col]]))
        pathway_symbols <- pathway_symbols[!is.na(pathway_symbols) & nzchar(pathway_symbols)]
        # Match to DEG data (case-insensitive)
        all_deg_symbols <- unique(deg_data$Symbol[!is.na(deg_data$Symbol)])
        matched <- all_deg_symbols[toupper(all_deg_symbols) %in% toupper(pathway_symbols)]
        if (length(matched) == 0) {
          showNotification("No genes from the selected gene set(s) matched the DEG datasets", type = "warning")
          return()
        }
        # Apply Top N filter (frequency-based consensus, same as Top DEGs)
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
        showNotification(paste("Loaded", length(all_genes), "gene(s) from", length(selected_pathways), "gene set(s)."), type = "message", duration = 4)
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
      comparisons <- unique(deg_data$comparison)
      if (length(comparisons) == 0) {
        showNotification("No comparisons available")
        return()
      }
      # Size check before generating matrix
      n_cells <- length(all_genes) * length(comparisons)
      if (n_cells > 2000) {
        showNotification("❌ Heatmap too large (>2,000 cells). Please reduce genes or filter datasets.", type = "error")
        shinyjs::hide("heatmap_progress")
        updateActionButton(session, "generate_heatmap_btn", label = "Generate Heatmap", icon = icon("chart-column"))
        return()
      }
      heatmap_matrix <- matrix(NA, nrow = length(all_genes), ncol = length(comparisons))
      rownames(heatmap_matrix) <- all_genes
      colnames(heatmap_matrix) <- comparisons
      stars_matrix <- matrix("", nrow = length(all_genes), ncol = length(comparisons))
      rownames(stars_matrix) <- all_genes
      colnames(stars_matrix) <- comparisons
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
    }, "Failed to generate heatmap")
  })
  
  output$deg_heatmap_interactive <- renderPlotly({
    req(processed_deg_data())
    set.seed(42)
    safe_execute({
      data_processed <- processed_deg_data()
      if (is.null(data_processed) || is.null(data_processed$heatmap_matrix)) {
        return(plotly_empty() %>% layout(title = "No data available for heatmap"))
      }
      # First transpose: genes=cols, datasets=rows
      heatmap_matrix <- t(data_processed$heatmap_matrix)
      stars_matrix <- t(data_processed$stars_matrix)
      if (ncol(heatmap_matrix) < 2 || nrow(heatmap_matrix) < 2) {
        showNotification(paste0("Only ", ncol(heatmap_matrix), " gene(s) × ", nrow(heatmap_matrix), " dataset(s). Need at least 2×2 for heatmap."), type = "warning", duration = 8)
        return(NULL)
      }
      cluster_rows_enabled <- input$row_cluster_dist != "None"
      cluster_cols_enabled <- input$col_cluster_dist != "None"
      if (cluster_rows_enabled || cluster_cols_enabled) {
        row_var <- apply(heatmap_matrix, 1, var, na.rm = TRUE)
        col_var <- apply(heatmap_matrix, 2, var, na.rm = TRUE)
        valid_rows <- which(!is.na(row_var) & row_var > 1e-10)
        valid_cols <- which(!is.na(col_var) & col_var > 1e-10)
        # Only disable clustering if insufficient variation; never remove genes/datasets from display
        if (cluster_rows_enabled && length(valid_rows) < 2) {
          showNotification("Insufficient variation across datasets for clustering. Displaying without dataset clustering.", type = "warning")
          cluster_rows_enabled <- FALSE
        }
        if (cluster_cols_enabled && length(valid_cols) < 2) {
          showNotification("Insufficient variation across genes for clustering. Displaying without gene clustering.", type = "warning")
          cluster_cols_enabled <- FALSE
        }
      }
      if (nrow(heatmap_matrix) < 1 || ncol(heatmap_matrix) < 1) {
        return(plotly_empty() %>% layout(title = "No valid data remaining after filtering"))
      }
      # Apply user-defined scale (clip)
      logfc_min <- -abs(input$logfc_scale)
      logfc_max <- abs(input$logfc_scale)
      heatmap_matrix_raw <- heatmap_matrix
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
      # Gene count check (genes are now rows)
      if (nrow(heatmap_matrix) > 100) {
        showNotification("Too many genes. Please reduce gene count.", type = "warning")
        return(NULL)
      }
      # Build column annotation (Model + CellType) from deg_data
      comp_names <- colnames(heatmap_matrix)
      sinfo <- sample_info_data()
      model_map <- setNames(sinfo[["Disease/treatment"]], sinfo$MA_ID)
      # Get unique celltype/sample per comparison from deg_data
      comp_info <- unique(data_processed$full_deg_data[, c("celltype", "sample", "comparison")])
      comp_ct <- setNames(comp_info$celltype, comp_info$comparison)
      comp_sa <- setNames(comp_info$sample, comp_info$comparison)
      col_ann <- data.frame(
        Model = as.factor(sapply(comp_names, function(cn) {
          s <- comp_sa[cn]; if (!is.na(s) && s %in% names(model_map)) model_map[s] else "Unknown"
        })),
        CellType = factor(sapply(comp_names, function(cn) {
          ct <- comp_ct[cn]; if (!is.na(ct)) ct else "Unknown"
        }), levels = sort(unique(sapply(comp_names, function(cn) {
          ct <- comp_ct[cn]; if (!is.na(ct)) ct else "Unknown"
        })))),
        row.names = comp_names
      )
      # Define fixed Model colors
      model_palette <- c("Aging" = "#D62728", "Cachexia" = "#2CA02C", "Denervation" = "#1F77B4",
                         "Dexamethasone" = "#FF9896", "Disuse" = "#E377C2", "Cardiotoxin" = "#9467BD")
      ct_levels <- sort(levels(col_ann$CellType))
      ct_palette <- setNames(
        c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00","#A65628","#F781BF",
          "#999999","#66C2A5","#FC8D62","#8DA0CB","#E78AC3","#A6D854","#FFD92F","#E5C494","#B3B3B3")[seq_along(ct_levels)],
        ct_levels)
      if (input$side_color_type == "Cell Type") {
        col_side_df <- data.frame(`Cell Type` = col_ann$CellType, row.names = comp_names, check.names = FALSE)
        side_palette <- ct_palette
        legend_levels <- ct_levels
        legend_palette <- ct_palette
        legend_title <- "Cell Type"
      } else {
        col_side_df <- data.frame(Model = col_ann$Model, row.names = comp_names)
        side_palette <- model_palette
        legend_levels <- levels(col_ann$Model)
        legend_palette <- model_palette
        legend_title <- "Model"
      }
      
      # Custom hover text (genes=rows, datasets=cols)
      custom_text <- matrix("", nrow = nrow(heatmap_matrix), ncol = ncol(heatmap_matrix))
      for (i in 1:nrow(heatmap_matrix)) {
        for (j in 1:ncol(heatmap_matrix)) {
          gene <- rownames(heatmap_matrix)[i]
          comparison <- colnames(heatmap_matrix)[j]
          logfc <- heatmap_matrix_raw[i, j]
          star <- if (stars_matrix[i, j] == "*") " *" else ""
          logfc_str <- if (is.na(logfc)) "NA" else paste0(sprintf("%.2f", logfc), star)
          custom_text[i, j] <- paste0(
            "Gene: ", gene, "<br>",
            "Dataset: ", comparison, "<br>",
            "Model: ", col_ann[comparison, "Model"], "<br>",
            "Cell Type: ", col_ann[comparison, "CellType"], "<br>",
            "Log2FC: ", logfc_str)
        }
      }
      # Cellnote text matrix for significance stars
      text_matrix <- stars_matrix
      # Hide gene labels (genes are rows after double transpose)
      n_genes <- nrow(heatmap_matrix)
      hide_gene_labels <- input$hide_gene_names && n_genes > 20
      color_palette <- switch(input$heatmaply_colors,
                              "RdBu" = c("blue", "white", "red"),
                              "RdPu" = c("#645A9F", "white", "#EA4C3B"),
                              "viridis" = viridis::viridis(100),
                              "plasma" = viridis::plasma(100),
                              "Blues" = c("white", "lightblue", "darkblue"))
      # Prepare dendrograms
      row_dend <- NULL
      col_dend <- NULL
      dist_method_rows <- NULL
      dist_method_cols <- NULL
      if (cluster_rows_enabled && nrow(heatmap_matrix) >= 2) {
        if (input$row_cluster_dist %in% c("Spearman", "Pearson")) {
          tryCatch({
            cor_mat <- cor(t(heatmap_matrix),
                           method = tolower(input$row_cluster_dist), use = "complete.obs")
            if (any(is.na(cor_mat)) || any(is.infinite(cor_mat))) {
              cor_mat[is.na(cor_mat) | is.infinite(cor_mat)] <- 0
            }
            if (all(cor_mat == 0) || all(diag(cor_mat) != 1)) stop("Invalid correlation matrix")
            dist_mat <- as.dist(1 - cor_mat)
            row_dend <- as.dendrogram(hclust(dist_mat, method = "complete"))
          }, error = function(e) {
            showNotification(paste("Row correlation clustering failed, using Euclidean:", e$message))
            dist_method_rows <<- "euclidean"
            row_dend <<- NULL
          })
        } else {
          dist_method_rows <- tolower(input$row_cluster_dist)
        }
      }
      if (cluster_cols_enabled && ncol(heatmap_matrix) >= 2) {
        if (input$col_cluster_dist %in% c("Spearman", "Pearson")) {
          tryCatch({
            cor_mat <- cor(heatmap_matrix,
                           method = tolower(input$col_cluster_dist), use = "complete.obs")
            if (any(is.na(cor_mat)) || any(is.infinite(cor_mat))) {
              cor_mat[is.na(cor_mat) | is.infinite(cor_mat)] <- 0
            }
            if (all(cor_mat == 0) || all(diag(cor_mat) != 1)) stop("Invalid correlation matrix")
            dist_mat <- as.dist(1 - cor_mat)
            col_dend <- as.dendrogram(hclust(dist_mat, method = "complete"))
          }, error = function(e) {
            showNotification(paste("Column correlation clustering failed, using Euclidean:", e$message))
            dist_method_cols <<- "euclidean"
            col_dend <<- NULL
          })
        } else {
          dist_method_cols <- tolower(input$col_cluster_dist)
        }
      }
      font.size <- 13
      
      # Pre-calculate subplot ratios
      strip_px <- 20   # col_side_colors (Model bar) fixed height
      dend_px <- 40    # column dendrogram fixed height
      # Determine if top (column) dendrogram will be shown
      show_col_dend <- cluster_cols_enabled && input$show_sample_clustering
      show_row_dend <- cluster_rows_enabled && input$show_gene_clustering
      # Calculate layout height and subplot ratios before heatmaply call
      cell_size <- if (nrow(heatmap_matrix) >= 10 && nrow(heatmap_matrix) <= 20) 45 else 30
      margin_y <- 100
      hv <- max(600, nrow(heatmap_matrix) * cell_size + margin_y)
      layout_h <- ifelse(!hide_gene_labels, hv, 1000)
      plot_domain_px <- layout_h - 180 - 80  # t=180, b≈80
      colorbar_ratio <- strip_px / max(plot_domain_px, 200)
      dend_ratio <- dend_px / max(plot_domain_px, 200)
      dend_width_ratio <- min(40 / max(560, ncol(heatmap_matrix) * 30 + 350), 0.10)
      heatmap_ratio <- 1 - dend_ratio - colorbar_ratio
      dynamic_subplot_heights <- if(show_col_dend) {
        c(dend_ratio, colorbar_ratio, heatmap_ratio)
      } else {
        c(colorbar_ratio, 1 - colorbar_ratio)
      }
      dynamic_subplot_widths <- if (show_row_dend) c(1 - dend_width_ratio, dend_width_ratio) else NULL
      
      p <- tryCatch({
        if (!is.null(row_dend) || !is.null(col_dend)) {
          heatmaply(
            plot_method = "plotly",
            heatmap_matrix,
            col_side_colors = col_side_df,
            col_side_palette = side_palette,
            key.title = 'log2FC',
            custom_hovertext = custom_text,
            colors = color_palette,
            limits = c(logfc_min, logfc_max),
            branches_lwd = 0.01,
            cellnote = NULL,
            Rowv = if (!is.null(row_dend) && cluster_rows_enabled) row_dend else cluster_rows_enabled,
            Colv = if (!is.null(col_dend) && cluster_cols_enabled) col_dend else cluster_cols_enabled,
            cluster_rows = cluster_rows_enabled,
            cluster_cols = cluster_cols_enabled,
            show_dendrogram = c(
              cluster_rows_enabled && input$show_gene_clustering,
              cluster_cols_enabled && input$show_sample_clustering),
            dendrogram_line_width = 0.5,
            subplot_widths = if (cluster_rows_enabled && input$show_gene_clustering) dynamic_subplot_widths else NULL,
            subplot_heights = dynamic_subplot_heights,
            main = "Interactive snRNA-seq DEG Heatmap",
            xlab = "",
            ylab = "",
            fontsize_row = font.size,
            fontsize_col = font.size,
            margins = c(60, NA, NA, NA),
            showticklabels = c(TRUE, !hide_gene_labels),
            row_text_angle = 0,
            column_text_angle = 45,
            na_color = if (cluster_rows_enabled || cluster_cols_enabled) "#CCCCCC" else "rgba(0,0,0,0)")
        } else {
          heatmaply(
            plot_method = "plotly",
            heatmap_matrix,
            col_side_colors = col_side_df,
            col_side_palette = side_palette,
            key.title = 'log2FC',
            custom_hovertext = custom_text,
            colors = color_palette,
            limits = c(logfc_min, logfc_max),
            branches_lwd = 0.01,
            cellnote = NULL,
            Rowv = if (cluster_rows_enabled) TRUE else FALSE,
            Colv = if (cluster_cols_enabled) TRUE else FALSE,
            cluster_rows = cluster_rows_enabled,
            cluster_cols = cluster_cols_enabled,
            dist_method = list(rows = dist_method_rows, cols = dist_method_cols),
            hclust_method = "complete",
            show_dendrogram = c(
              cluster_rows_enabled && input$show_gene_clustering,
              cluster_cols_enabled && input$show_sample_clustering),
            dendrogram_line_width = 0.5,
            subplot_widths = if (cluster_rows_enabled && input$show_gene_clustering) dynamic_subplot_widths else NULL,
            subplot_heights = dynamic_subplot_heights,
            main = "Interactive snRNA-seq DEG Heatmap",
            xlab = "",
            ylab = "",
            fontsize_row = font.size,
            fontsize_col = font.size,
            margins = c(60, NA, NA, NA),
            showticklabels = c(TRUE, !hide_gene_labels),
            row_text_angle = 0,
            column_text_angle = 45,
            na_color = if (cluster_rows_enabled || cluster_cols_enabled) "#CCCCCC" else "rgba(0,0,0,0)")
        }
      }, error = function(e) {
        showNotification("All clustering methods failed. Creating simple heatmap without clustering.")
        tryCatch({
          heatmaply(
            plot_method = "plotly",
            heatmap_matrix,
            col_side_colors = col_side_df,
            col_side_palette = side_palette,
            key.title = 'log2FC',
            custom_hovertext = custom_text,
            colors = color_palette,
            limits = c(logfc_min, logfc_max),
            branches_lwd = 0.01,
            cellnote = NULL,
            Rowv = FALSE,
            Colv = FALSE,
            cluster_rows = FALSE,
            cluster_cols = FALSE,
            show_dendrogram = c(FALSE, FALSE),
            subplot_widths = NULL,
            subplot_heights = c(colorbar_ratio, 1 - colorbar_ratio),
            main = "Interactive snRNA-seq DEG Heatmap - No Clustering",
            xlab = "",
            ylab = "",
            fontsize_row = font.size,
            fontsize_col = font.size,
            margins = c(60, NA, NA, NA),
            showticklabels = c(TRUE, !hide_gene_labels),
            row_text_angle = 0,
            column_text_angle = 45,
            na_color = if (cluster_rows_enabled || cluster_cols_enabled) "#CCCCCC" else "rgba(0,0,0,0)")
        }, error = function(e2) {
          plotly_empty() %>% layout(title = paste("Failed to create heatmap:", e2$message))
        })
      })
      if (is.null(p)) {
        return(plotly_empty() %>% layout(title = "Heatmap generation failed - NULL result"))
      }
      # Hide dendrogram subplot axes artifacts (numbers/grid) when dendrograms are hidden
      if (!show_row_dend || !show_col_dend) {
        hide_ax <- list(showticklabels = FALSE, showgrid = FALSE, zeroline = FALSE, showline = FALSE)
        for (nm in grep("^[xy]axis", names(p$x$layout), value = TRUE)) {
          ax <- p$x$layout[[nm]]
          if (!is.null(ax$ticktext)) next
          p$x$layout[[nm]] <- modifyList(ax, hide_ax)
        }
      }
      
      clustering_status <- c(
        paste("Sample clustering:", if (cluster_rows_enabled) input$row_cluster_dist else "None"),
        paste("Gene clustering:", if (cluster_cols_enabled) input$col_cluster_dist else "None"))
      dendrogram_status <- character(0)
      if (input$show_gene_clustering && cluster_rows_enabled) {
        dendrogram_status <- c(dendrogram_status, "Gene dendrograms shown")
      }
      if (input$show_sample_clustering && cluster_cols_enabled) {
        dendrogram_status <- c(dendrogram_status, "Dataset dendrograms shown")
      }
      if (length(dendrogram_status) == 0) dendrogram_status <- "Dendrograms hidden"
      n_datasets <- ncol(heatmap_matrix)  # cols = datasets after double transpose
      deg_col_cell_px <- 30
      deg_right_margin <- 300
      deg_left_margin <- min(200, max(50, ceiling(7 * max(nchar(rownames(heatmap_matrix)), na.rm = TRUE))))
      wv <- max(n_datasets * deg_col_cell_px + deg_right_margin + deg_left_margin, 700)
      
      p <- p %>%
        layout(
          font = unified_font,
          height = layout_h,
          width = wv,
          margin = list(t = 180, l = deg_left_margin, r = deg_right_margin),
          title = list(
            text = paste("Interactive snRNA-seq DEG Heatmap",
                         paste0("(Log2FC Scale: ", logfc_min, " to ", logfc_max, ")"),
                         "<br><sub>",
                         "<br>Show null values as white when clustering is enabled. | * Adj.P-value  < 0.05",
                         if (hide_gene_labels) " | Gene names hidden (>20 genes)" else "",
                         "<br>", paste(clustering_status, collapse = " | "),
                         " | ", paste(dendrogram_status, collapse = " | "),
                         "</sub>"),
            font = list(size = 16, family = unified_font$family)
          )
        ) %>%
        config(displayModeBar = TRUE,
               modeBarButtonsToRemove = c("pan2d", "select2d", "lasso2d", "autoScale2d"))
      
      scalebar_len <- 100
      scalebar_top_px <- 120
      scalebar_y <- 1 - scalebar_top_px / layout_h
      p <- p %>% plotly::layout(
        coloraxis = list(colorbar = list(
          title = list(text = ""),
          thicknessmode = "pixels", thickness = 20,
          lenmode = "pixels", len = scalebar_len,
          y = scalebar_y, yanchor = "top"))
      )
      
      # Fix traces: main heatmap keeps colorbar, side color hides colorbar
      # Use dimension matching (like Bulk) to identify main heatmap trace
      expected_dim <- dim(heatmap_matrix)
      main_hm_idx <- which(vapply(p$x$data, function(tr) {
        if (!isTRUE(tr$type == "heatmap") || is.null(tr$z)) return(FALSE)
        identical(dim(as.matrix(tr$z)), expected_dim)
      }, logical(1)))
      if (length(main_hm_idx) == 0) {
        hm_sizes <- vapply(p$x$data, function(tr) {
          if (!isTRUE(tr$type == "heatmap") || is.null(tr$z)) return(0)
          prod(dim(as.matrix(tr$z)))
        }, numeric(1))
        main_hm_idx <- which.max(hm_sizes)
      }
      main_hm_idx <- main_hm_idx[1]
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
      # Legend annotations - fixed pixel spacing (same as Bulk)
      # Colorbar at x=1.012, legend to the right of colorbar
      legend_step_y <- 35 / layout_h
      plot_w_px <- max(n_datasets * deg_col_cell_px, 200)
      x_square <- 1.012 + 80 / max(plot_w_px, 100)
      x_text <- 1.012 + 100 / max(plot_w_px, 100)
      
      # Color square and text as separate annotations for clean alignment
      legend_top_y <- scalebar_y + 35 / layout_h
      model_ann <- list(
        list(x = 1.012, y = legend_top_y,
             text = "<b>Log2FC</b>", showarrow = FALSE, xref = "paper", yref = "paper",
             xanchor = "left", yanchor = "top", font = list(size = 12)),
        list(x = x_square, y = legend_top_y,
             text = paste0("<b>", legend_title, "</b>"), showarrow = FALSE, xref = "paper", yref = "paper",
             xanchor = "left", yanchor = "top", font = list(size = 12)))
      for (i in seq_along(legend_levels)) {
        y_pos <- legend_top_y - i * legend_step_y
        model_ann[[length(model_ann) + 1]] <- list(x = x_square, y = y_pos,
                                                   text = paste0("<span style='color:", legend_palette[legend_levels[i]], ";font-size:16px'>\u25A0</span>"),
                                                   showarrow = FALSE, xref = "paper", yref = "paper",
                                                   xanchor = "left", yanchor = "top", font = list(size = 12))
        model_ann[[length(model_ann) + 1]] <- list(x = x_text, y = y_pos,
                                                   text = legend_levels[i],
                                                   showarrow = FALSE, xref = "paper", yref = "paper",
                                                   xanchor = "left", yanchor = "top", font = list(size = 12))
      }
      p <- p %>% layout(annotations = model_ann)
      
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
                                 data = list(geneUrls = as.list(deg_gene_urls)))
      
      p
    }, "Error generating interactive heatmap")
  })
  
  output$deg_heatmap_interactive_ui <- renderUI({
    data_processed <- processed_deg_data()
    if (is.null(data_processed) || is.null(data_processed$heatmap_matrix)) {
      return(plotlyOutput("deg_heatmap_interactive", height = "auto", width = "1200px"))
    }
    n_cols <- ncol(data_processed$heatmap_matrix)  # datasets
    max_gene_len <- max(nchar(rownames(data_processed$heatmap_matrix)), na.rm = TRUE)
    left_m <- min(200, max(50, ceiling(7 * max_gene_len)))
    w <- max(n_cols * 30 + 300 + left_m, 700)
    plotlyOutput("deg_heatmap_interactive", height = "auto", width = paste0(w, "px"))
  })
  
  output$dataset_selection_info <- renderUI({
    req(input$deg_dataset)
    data <- sample_info_data()
    if (is.null(data) || nrow(data) == 0) return(div("No datasets available"))
    
    # Resolve selected datasets (handle "All" and "Model_all")
    deg_data_available <- deg_datasets()
    sample.label <- list()
    sample.label[["All"]] <- names(deg_data_available)
    for (model in unique(data[["Disease/treatment"]])) {
      model_studies <- data$MA_ID[data[["Disease/treatment"]] == model]
      available_model_studies <- intersect(model_studies, names(deg_data_available))
      if (length(available_model_studies) > 0) sample.label[[paste0(model, "_all")]] <- available_model_studies
    }
    for (study_id in names(deg_data_available)) sample.label[[study_id]] <- study_id
    selected_ids <- unique(unlist(sample.label[input$deg_dataset]))
    
    selected_data <- data[data$MA_ID %in% selected_ids, ]
    if (nrow(selected_data) == 0) return(div("No datasets available"))
    
    n_samples <- nrow(selected_data)
    models <- unique(selected_data[["Disease/treatment"]])
    tissues <- unique(selected_data[["Tissue/cell"]])
    div(style = "background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); color: white; padding: 15px; border-radius: 8px;",
        h5(paste("\U0001f4ca", n_samples, "Dataset(s) -", paste(add_abbr(models, model_abbr), collapse = " + ")), style = "margin: 0 0 10px 0;"),
        div(style = "display: flex; gap: 15px; flex-wrap: wrap;",
            div(style = "background: rgba(255,255,255,0.2); padding: 8px 12px; border-radius: 5px;",
                strong(length(tissues)), " Tissue(s)"),
            div(style = "background: rgba(255,255,255,0.2); padding: 8px 12px; border-radius: 5px;",
                paste(tissues, collapse = ", "))))
  })
  
  output$selected_datasets_table <- renderDT({
    req(sample_info_data())
    data <- copy(sample_info_data())
    if (is.null(data) || nrow(data) == 0) {
      return(datatable(data.frame(Message = "No data available"), options = list(pageLength = 10, scrollX = TRUE)))
    }
    setnames(data, "Disease/treatment", "Model", skip_absent = TRUE)
    cols <- intersect(c("Model", "MA_ID", "GSE/SRA ID", "Tissue/cell", "Sex", "Mouse Strain", "Intervention Duration", "Control description", "Model description"), colnames(data))
    data <- data[, ..cols]
    datatable(data, options = list(pageLength = 10, scrollX = TRUE, order = list(list(0, "asc"))),
              rownames = FALSE, class = "cell-border stripe hover", selection = "none",
              caption = htmltools::tags$caption(style = "caption-side: bottom; font-size: 11px; color: #666; padding-top: 8px;",
                                                "GA: Gastrocnemius | TA: Tibialis anterior | SOL: Soleus | DP: Diaphragm | EDL: Extensor digitorum longus"))
  })
  
  output$dataset_selection_info_gene <- renderUI({
    req(input$dataset)
    data <- sample_info_data()
    if (is.null(data) || nrow(data) == 0) return(div("No datasets available"))
    selected_data <- data[data$MA_ID == input$dataset, ]
    if (nrow(selected_data) == 0) selected_data <- data
    n_samples <- nrow(selected_data)
    models <- unique(selected_data[["Disease/treatment"]])
    tissues <- unique(selected_data[["Tissue/cell"]])
    div(style = "background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); color: white; padding: 15px; border-radius: 8px;",
        h5(paste("\U0001f4ca", n_samples, "Dataset(s) -", paste(add_abbr(models, model_abbr), collapse = " + ")), style = "margin: 0 0 10px 0;"),
        div(style = "display: flex; gap: 15px; flex-wrap: wrap;",
            div(style = "background: rgba(255,255,255,0.2); padding: 8px 12px; border-radius: 5px;",
                strong(length(tissues)), " Tissue(s)"),
            div(style = "background: rgba(255,255,255,0.2); padding: 8px 12px; border-radius: 5px;",
                paste(tissues, collapse = ", "))))
  })
  
  output$selected_datasets_table_gene <- renderDT({
    req(sample_info_data())
    data <- copy(sample_info_data())
    if (is.null(data) || nrow(data) == 0) {
      return(datatable(data.frame(Message = "No data available"), options = list(pageLength = 10, scrollX = TRUE)))
    }
    setnames(data, "Disease/treatment", "Model", skip_absent = TRUE)
    cols <- intersect(c("Model", "MA_ID", "GSE/SRA ID", "Tissue/cell", "Sex", "Mouse Strain", "Intervention Duration", "Control description", "Model description"), colnames(data))
    data <- data[, ..cols]
    datatable(data, options = list(pageLength = 10, scrollX = TRUE, order = list(list(0, "asc"))),
              rownames = FALSE, class = "cell-border stripe hover", selection = "none",
              caption = htmltools::tags$caption(style = "caption-side: bottom; font-size: 11px; color: #666; padding-top: 8px;",
                                                "GA: Gastrocnemius | TA: Tibialis anterior | SOL: Soleus | DP: Diaphragm | EDL: Extensor digitorum longus"))
  })
  
  current_seurat <- reactiveVal(NULL)
  current_gene <- reactiveVal("")
  
  observeEvent(input$show_dataset_info_btn, { shinyjs::toggle("dataset_info_panel") })
  observeEvent(input$show_dataset_info_btn_gene, { shinyjs::toggle("dataset_info_panel_gene") })
  
  observeEvent(input$load_dataset_btn, {
    req(input$dataset)
    shinyjs::show("load_progress")
    shinyjs::show("umap_hint")
    shinyjs::show("gene_hint")
    updateActionButton(session, "load_dataset_btn", label = "Loading...", icon = icon("spinner", class = "fa-spin"))
    on.exit({
      shinyjs::hide("load_progress")
      updateActionButton(session, "load_dataset_btn", label = "Explore Data", icon = icon("download"))
    })
    dataset <- input$dataset
    seurat_obj <- load_seurat_object(dataset)
    current_seurat(seurat_obj)
    shinyjs::hide("umap_hint")
    shinyjs::hide("gene_hint")
    if (is.null(input$gene_input) || trimws(input$gene_input) == "") {
      current_gene("Actb")
      updateTextInput(session, "gene_input", value = "Actb")
    }
  })
  
  observeEvent(input$query_btn, {
    gene <- trimws(ifelse(is.null(input$gene_input) || trimws(input$gene_input) == "", "Actb", input$gene_input))
    # Detect multiple genes
    if (grepl("[,;\\s]+", gene)) {
      parts <- unlist(strsplit(gene, "[,;\\s]+"))
      parts <- parts[parts != ""]
      if (length(parts) > 1) {
        gene <- parts[1]
        showNotification(paste0("Please enter a single gene. Using the first gene: ", gene), type = "warning")
      }
    }
    if (is.null(current_seurat())) {
      showNotification("Please load a dataset first by clicking 'Explore Data'")
      return(NULL)
    }
    shinyjs::show("gene_progress")
    updateActionButton(session, "query_btn", label = "Analyzing...", icon = icon("spinner", class = "fa-spin"))
    # Case-insensitive gene matching
    all_genes <- rownames(current_seurat())
    match_idx <- which(toupper(all_genes) == toupper(gene))
    if (length(match_idx) > 0) gene <- all_genes[match_idx[1]]
    current_gene(gene)
    safe_execute({
      if (!gene %in% rownames(current_seurat())) {
        showNotification(paste("Gene", gene, "not found in the selected dataset"))
      } else {
        showNotification(paste("Gene", gene, "found! Generating visualizations..."))
      }
    }, "Failed to execute Gene Expression")
    shinyjs::hide("gene_progress")
    updateActionButton(session, "query_btn", label = "Analyze Gene", icon = icon("search"))
  })
  
  output$umap_conditions_plot <- renderPlotly({
    req(current_seurat())
    safe_execute({
      condition_col <- NULL
      metadata_cols <- colnames(current_seurat()@meta.data)
      for (col in c("condition", "treatment", "stim", "state", "group")) {
        if (col %in% metadata_cols) { condition_col <- col; break }
      }
      if (is.null(condition_col)) {
        return(plotly_empty(type = "scatter", mode = "markers") %>%
                 layout(title = "No condition information available in this dataset"))
      }
      umap_df <- as.data.frame(Embeddings(current_seurat(), "umap"))
      umap_df$group <- current_seurat()@meta.data[[condition_col]]
      # Add celltype to hover if available
      ct_col <- NULL
      for (col in c("cell_type", "celltype", "cell.type", "predicted_celltype", "classified_as")) {
        if (col %in% metadata_cols) { ct_col <- col; break }
      }
      umap_df$hover <- if (!is.null(ct_col)) {
        paste0(tools::toTitleCase(condition_col), ": ", umap_df$group,
               "<br>Cell Type: ", current_seurat()@meta.data[[ct_col]])
      } else {
        paste0(tools::toTitleCase(condition_col), ": ", umap_df$group)
      }
      # Shuffle rows to prevent one condition from always being on top
      umap_df$group <- as.character(umap_df$group)
      groups <- sort(unique(umap_df$group))
      # Detect control group for legend ordering (control first)
      ctrl_idx <- grep("control|ctrl|innervated|young|5 month", groups, ignore.case = TRUE)
      ctrl_groups <- groups[ctrl_idx]
      treat_groups <- groups[!seq_along(groups) %in% ctrl_idx]
      # Legend order: control first, then treatment
      groups <- c(ctrl_groups, treat_groups)
      # Color: assign hue_pal in treatment-first order, then map back
      all_cols <- scales::hue_pal()(length(groups))
      colors <- setNames(rev(all_cols), groups)
      umap_df <- umap_df[sample(nrow(umap_df)), ]
      colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
      # Use factor-based color in a single trace so that the shuffled row
      # order determines the actual rendering order (no trace stacking).
      # Interleave traces: split each condition into chunks and add them
      # alternately so neither condition systematically dominates on top.
      # Legend toggle still works (legendgroup links chunks of same condition).
      n_chunks <- 10  # more chunks = better mixing
      fig <- plot_ly()
      # Prepare chunked data per group
      chunk_list <- list()
      for (g in groups) {
        sub <- umap_df[umap_df$group == g, ]
        sub <- sub[sample(nrow(sub)), ]  # shuffle within group
        chunk_indices <- cut(seq_len(nrow(sub)), breaks = n_chunks, labels = FALSE)
        for (k in seq_len(n_chunks)) {
          chunk_list[[length(chunk_list) + 1]] <- list(data = sub[chunk_indices == k, ], group = g)
        }
      }
      # Interleave: take chunk 1 of each group, then chunk 2 of each group, etc.
      interleaved <- list()
      for (k in seq_len(n_chunks)) {
        for (gi in seq_along(groups)) {
          idx <- (gi - 1) * n_chunks + k
          if (idx <= length(chunk_list)) interleaved[[length(interleaved) + 1]] <- chunk_list[[idx]]
        }
      }
      # Add traces
      first_seen <- setNames(rep(TRUE, length(groups)), groups)
      for (item in interleaved) {
        g <- item$group
        sub <- item$data
        if (nrow(sub) == 0) next
        fig <- fig %>% add_trace(data = sub, x = ~UMAP_1, y = ~UMAP_2,
                                 type = "scattergl", mode = "markers",
                                 marker = list(size = 3, color = colors[g]),
                                 text = ~hover, hoverinfo = "text",
                                 name = g, legendgroup = g, showlegend = first_seen[g])
        first_seen[g] <- FALSE
      }
      fig %>%
        layout(font = unified_font,
               title = list(text = ""),
               margin = list(r = 150),
               xaxis = list(title = "UMAP_1", zeroline = FALSE, scaleanchor = "y", scaleratio = 1, constrain = "domain", tickfont = list(size = 13, color = "black"), titlefont = list(size = 14, color = "black")),
               yaxis = list(title = "UMAP_2", zeroline = FALSE, constrain = "domain", tickfont = list(size = 13, color = "black"), titlefont = list(size = 14, color = "black")),
               legend = list(tracegroupgap = 0, itemsizing = "constant",
                             itemwidth = 30, font = list(size = 14, family = unified_font$family, color = "black"))) %>%
        config(displayModeBar = TRUE,
               modeBarButtonsToRemove = c("pan2d", "select2d", "lasso2d", "autoScale2d"))
    }, "Error generating UMAP conditions plot")
  })
  
  output$umap_celltypes_plot <- renderPlotly({
    req(current_seurat())
    safe_execute({
      celltype_col <- NULL
      metadata_cols <- colnames(current_seurat()@meta.data)
      for (col in c("cell_type", "celltype", "cell.type", "predicted_celltype", "classified_as")) {
        if (col %in% metadata_cols) { celltype_col <- col; break }
      }
      if (is.null(celltype_col)) {
        return(plotly_empty(type = "scatter", mode = "markers") %>%
                 layout(title = "No cell type information available in this dataset"))
      }
      umap_df <- as.data.frame(Embeddings(current_seurat(), "umap"))
      umap_df$group <- current_seurat()@meta.data[[celltype_col]]
      # Add condition to hover if available
      cond_col <- NULL
      for (col in c("condition", "treatment", "stim", "state", "group")) {
        if (col %in% metadata_cols) { cond_col <- col; break }
      }
      umap_df$hover <- if (!is.null(cond_col)) {
        paste0(tools::toTitleCase(cond_col), ": ", current_seurat()@meta.data[[cond_col]],
               "<br>Cell Type: ", umap_df$group)
      } else {
        paste0("Cell Type: ", umap_df$group)
      }
      # Add cell count per celltype×condition (+ per sample if replicates exist)
      md <- current_seurat()@meta.data
      sample_col <- if ("sample" %in% metadata_cols) "sample" else NULL
      ct_vec <- as.character(md[[celltype_col]])
      cond_vec <- if (!is.null(cond_col)) as.character(md[[cond_col]]) else rep("All", nrow(md))
      count_tbl <- as.data.frame(table(ct_vec, cond_vec), stringsAsFactors = FALSE)
      colnames(count_tbl) <- c("ct", "cond", "n")
      # Per-sample counts
      sample_count_tbl <- NULL
      if (!is.null(sample_col)) {
        samp_vec <- as.character(md[[sample_col]])
        n_per_cond <- tapply(samp_vec, cond_vec, function(x) length(unique(x)))
        if (any(n_per_cond > 1)) {
          sample_count_tbl <- as.data.frame(table(ct_vec, cond_vec, samp_vec), stringsAsFactors = FALSE)
          colnames(sample_count_tbl) <- c("ct", "cond", "sample", "n")
        }
      }
      # Build count hover string per cell (pre-compute per ct×cond combo)
      cell_ct <- as.character(umap_df$group)
      cell_cond <- if (!is.null(cond_col)) as.character(md[[cond_col]]) else rep("All", nrow(md))
      combo_keys <- paste0(count_tbl$ct, "|||", count_tbl$cond)
      combo_hover <- vapply(seq_len(nrow(count_tbl)), function(i) {
        txt <- paste0("<br>n = ", format(count_tbl$n[i], big.mark = ","))
        if (!is.null(sample_count_tbl)) {
          sp <- sample_count_tbl[sample_count_tbl$ct == count_tbl$ct[i] & sample_count_tbl$cond == count_tbl$cond[i] & sample_count_tbl$n > 0, ]
          if (nrow(sp) > 1) {
            txt <- paste0(txt, "<br>", paste0("  Replicate ", seq_len(nrow(sp)), ": ", format(sp$n, big.mark = ","), collapse = "<br>"))
          }
        }
        txt
      }, character(1))
      names(combo_hover) <- combo_keys
      count_hover <- combo_hover[paste0(cell_ct, "|||", cell_cond)]
      umap_df$hover <- paste0(umap_df$hover, count_hover)
      # Shuffle rows to prevent overlap bias
      umap_df <- umap_df[sample(nrow(umap_df)), ]
      umap_df$group <- as.character(umap_df$group)
      colnames(umap_df)[1:2] <- c("UMAP_1", "UMAP_2")
      groups <- sort(unique(umap_df$group))
      colors <- celltype_palette[groups]
      # Fallback for any unexpected cell types
      missing <- is.na(colors)
      if (any(missing)) colors[missing] <- scales::hue_pal()(sum(missing))
      fig <- plot_ly()
      # Interleave traces: split each celltype into chunks and add alternately
      n_chunks <- 10
      chunk_list <- list()
      for (g in groups) {
        sub <- umap_df[umap_df$group == g, ]
        sub <- sub[sample(nrow(sub)), ]
        chunk_indices <- cut(seq_len(nrow(sub)), breaks = n_chunks, labels = FALSE)
        for (k in seq_len(n_chunks)) {
          chunk_list[[length(chunk_list) + 1]] <- list(data = sub[chunk_indices == k, ], group = g)
        }
      }
      interleaved <- list()
      for (k in seq_len(n_chunks)) {
        for (gi in seq_along(groups)) {
          idx <- (gi - 1) * n_chunks + k
          if (idx <= length(chunk_list)) interleaved[[length(interleaved) + 1]] <- chunk_list[[idx]]
        }
      }
      first_seen <- setNames(rep(TRUE, length(groups)), groups)
      for (item in interleaved) {
        g <- item$group
        sub <- item$data
        if (nrow(sub) == 0) next
        fig <- fig %>% add_trace(data = sub, x = ~UMAP_1, y = ~UMAP_2,
                                 type = "scattergl", mode = "markers",
                                 marker = list(size = 3, color = colors[g]),
                                 text = ~hover, hoverinfo = "text",
                                 name = g, legendgroup = g, showlegend = first_seen[g])
        first_seen[g] <- FALSE
      }
      fig %>%
        layout(font = unified_font,
               title = list(text = ""),
               xaxis = list(title = "UMAP_1", zeroline = FALSE, scaleanchor = "y", scaleratio = 1, constrain = "domain", tickfont = list(size = 13, color = "black"), titlefont = list(size = 14, color = "black")),
               yaxis = list(title = "UMAP_2", zeroline = FALSE, constrain = "domain", tickfont = list(size = 13, color = "black"), titlefont = list(size = 14, color = "black")),
               legend = list(tracegroupgap = 0, itemsizing = "constant",
                             itemwidth = 30, font = list(size = 14, family = unified_font$family, color = "black"))) %>%
        config(displayModeBar = TRUE,
               modeBarButtonsToRemove = c("pan2d", "select2d", "lasso2d", "autoScale2d"))
    }, "Error generating UMAP cell types plot")
  })
  
  # Cell Type proportion by condition (shared between both tabs)
  umap_bar_data <- reactive({
    req(current_seurat())
    celltype_col <- NULL
    for (col in c("cell_type", "celltype", "cell.type", "predicted_celltype", "classified_as")) {
      if (col %in% colnames(current_seurat()@meta.data)) { celltype_col <- col; break }
    }
    condition_col <- NULL
    for (col in c("condition", "treatment", "stim", "state", "group")) {
      if (col %in% colnames(current_seurat()@meta.data)) { condition_col <- col; break }
    }
    if (is.null(celltype_col) || is.null(condition_col)) return(NULL)
    md <- current_seurat()@meta.data[, c(celltype_col, condition_col), drop = FALSE]
    colnames(md) <- c("celltype", "condition")
    # Check for sample column with multiple replicates per condition
    sample_col <- if ("sample" %in% colnames(current_seurat()@meta.data)) "sample" else NULL
    has_replicates <- FALSE
    sample_pct <- NULL
    if (!is.null(sample_col)) {
      md$sample <- current_seurat()@meta.data[[sample_col]]
      n_samples_per_cond <- tapply(md$sample, md$condition, function(x) length(unique(x)))
      has_replicates <- any(n_samples_per_cond > 1)
      if (has_replicates) {
        sample_tbl <- as.data.frame(table(md$condition, md$celltype, md$sample))
        colnames(sample_tbl) <- c("condition", "celltype", "sample", "count")
        sample_totals <- tapply(sample_tbl$count, sample_tbl$sample, sum)
        sample_tbl$pct <- 100 * sample_tbl$count / sample_totals[as.character(sample_tbl$sample)]
        sample_pct <- sample_tbl
      }
    }
    # Calculate % per condition
    ct_cond <- as.data.frame(table(md$condition, md$celltype))
    colnames(ct_cond) <- c("condition", "celltype", "count")
    totals <- tapply(ct_cond$count, ct_cond$condition, sum)
    ct_cond$pct <- 100 * ct_cond$count / totals[as.character(ct_cond$condition)]
    list(ct_cond = ct_cond, sample_pct = sample_pct)
  })
  
  render_umap_bar <- function() {
    renderPlotly({
      bar_data <- umap_bar_data()
      if (is.null(bar_data)) return(plotly_empty())
      ct_cond <- bar_data$ct_cond
      sample_pct <- bar_data$sample_pct
      conditions <- unique(ct_cond$condition)
      celltypes <- sort(unique(as.character(ct_cond$celltype)))
      ct_colors <- celltype_palette[celltypes]
      missing_ct <- is.na(ct_colors)
      if (any(missing_ct)) ct_colors[missing_ct] <- scales::hue_pal()(sum(missing_ct))
      fig <- plot_ly()
      for (ct in celltypes) {
        sub <- ct_cond[ct_cond$celltype == ct, ]
        txt_inside <- ifelse(sub$pct >= 10, paste0(round(sub$pct, 0), "%"), "")
        # Build hover text with per-sample breakdown if available
        hover_texts <- sapply(seq_len(nrow(sub)), function(i) {
          base <- paste0(ct, ": ", round(sub$pct[i], 1), "%")
          if (!is.null(sample_pct)) {
            sp <- sample_pct[sample_pct$celltype == ct & sample_pct$condition == sub$condition[i] & sample_pct$count > 0, ]
            if (nrow(sp) > 1) {
              per_sample <- paste0("  Replicate ", seq_len(nrow(sp)), ": ", round(sp$pct, 1), "%", collapse = "<br>")
              base <- paste0(base, "<br>", per_sample)
            }
          }
          base
        })
        fig <- fig %>% add_trace(
          y = sub$condition, x = sub$pct,
          type = "bar", orientation = "h",
          name = ct, marker = list(color = ct_colors[ct]),
          text = txt_inside, textposition = "inside",
          insidetextanchor = "middle",
          textfont = list(size = 15, family = unified_font$family),
          hovertext = hover_texts,
          hoverinfo = "text", showlegend = FALSE)
      }
      fig %>% layout(font = list(family = unified_font$family, size = 15), barmode = "stack",
                     bargap = 0.3,
                     margin = list(t = 20, b = 20, l = 80, r = 10),
                     xaxis = list(title = "% cells", tickfont = list(family = unified_font$family, size = 15, color = "black"), titlefont = list(family = unified_font$family, size = 15, color = "black"), range = c(-3, 105)),
                     yaxis = list(title = "", tickfont = list(family = unified_font$family, size = 15, color = "black")),
                     showlegend = FALSE) %>%
        config(displayModeBar = FALSE)
    })
  }
  
  output$umap_celltype_bar <- render_umap_bar()
  output$umap_condition_bar <- render_umap_bar()
  
  output$umap_gene_plot <- renderPlotly({
    req(current_seurat(), current_gene())
    safe_execute({
      gene <- current_gene()
      if (!gene %in% rownames(current_seurat())) {
        return(plotly_empty(type = "scatter", mode = "markers") %>%
                 layout(title = paste("Gene", gene, "not found in this dataset")))
      }
      umap_df <- as.data.frame(Embeddings(current_seurat(), "umap"))
      umap_df$expr <- FetchData(current_seurat(), vars = gene)[[1]]
      # Build hover with condition + celltype + expression
      metadata_cols <- colnames(current_seurat()@meta.data)
      hover_parts <- c()
      for (col in c("condition", "treatment", "stim", "state", "group")) {
        if (col %in% metadata_cols) {
          hover_parts <- paste0(tools::toTitleCase(col), ": ", current_seurat()@meta.data[[col]])
          break
        }
      }
      for (col in c("cell_type", "celltype", "cell.type", "predicted_celltype", "classified_as")) {
        if (col %in% metadata_cols) {
          ct_text <- paste0("Cell Type: ", current_seurat()@meta.data[[col]])
          hover_parts <- if (length(hover_parts) > 0) paste0(hover_parts, "<br>", ct_text) else ct_text
          break
        }
      }
      umap_df$hover <- paste0(hover_parts, "<br>Expression: ", round(umap_df$expr, 2))
      umap_df <- umap_df[order(umap_df$expr), ]
      p <- ggplot(umap_df, aes(x = umap_df[,1], y = umap_df[,2], color = expr, text = hover)) +
        geom_point(size = 0.5) +
        scale_color_gradientn(colors = c("lightgrey", "red", "darkred")) +
        labs(title = "",
             x = "UMAP_1", y = "UMAP_2", color = "Expression") +
        theme_minimal(base_family = unified_font_family)
      ggplotly(p, tooltip = "text") %>% layout(font = unified_font,
                                               xaxis = list(scaleanchor = "y", scaleratio = 1, constrain = "domain"),
                                               yaxis = list(constrain = "domain"))
    }, "Error generating UMAP gene expression plot")
  })
  
  output$violin_plot <- renderPlotly({
    req(current_seurat(), current_gene())
    safe_execute({
      gene <- current_gene()
      if (!gene %in% rownames(current_seurat())) {
        return(plotly_empty() %>% layout(title = paste("Gene", gene, "not found in this dataset")))
      }
      group_col <- "seurat_clusters"
      metadata_cols <- colnames(current_seurat()@meta.data)
      for (col in c("cell_type", "celltype", "cell.type", "predicted_celltype")) {
        if (col %in% metadata_cols) { group_col <- col; break }
      }
      if (!group_col %in% metadata_cols) {
        return(plotly_empty() %>% layout(title = "No grouping information available"))
      }
      expr_data <- FetchData(current_seurat(), vars = c(gene, group_col))
      colnames(expr_data) <- c("Expression", "Group")
      expr_data$Group <- factor(expr_data$Group)
      
      expr_data$Expression <- pmax(expr_data$Expression, 0)
      
      # Use celltype_palette colors (same as UMAP)
      vln_groups <- levels(expr_data$Group)
      vln_colors <- celltype_palette[vln_groups]
      missing_vln <- is.na(vln_colors)
      if (any(missing_vln)) vln_colors[missing_vln] <- scales::hue_pal()(sum(missing_vln))
      
      p <- ggplot(expr_data, aes(x = Group, y = Expression, fill = Group)) +
        geom_violin(scale = "width", trim = TRUE) +
        scale_fill_manual(values = vln_colors) +
        scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
        theme_minimal(base_family = unified_font_family) +
        theme(
          legend.position = "none",
          axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
          axis.text.y = element_text(size = 12),
          axis.title.x = element_text(size = 12),
          axis.title.y = element_text(size = 12),
          plot.title = element_blank()) +
        xlab("Cell Type") +
        ylab("Expression")
      pp <- ggplotly(p) %>% layout(font = unified_font) %>% style(hoverinfo = "none")
      pp
    }, "Error generating violin plot")
  })
  
  output$violin_plot_split <- renderPlotly({
    req(current_seurat(), current_gene(), input$vln_split_condition)
    safe_execute({
      gene <- current_gene()
      if (!gene %in% rownames(current_seurat())) {
        return(plotly_empty() %>% layout(title = paste("Gene", gene, "not found")))
      }
      metadata_cols <- colnames(current_seurat()@meta.data)
      group_col <- "seurat_clusters"
      for (col in c("cell_type", "celltype", "cell.type", "predicted_celltype")) {
        if (col %in% metadata_cols) { group_col <- col; break }
      }
      cond_col <- NULL
      for (col in c("condition", "treatment", "stim", "state", "group")) {
        if (col %in% metadata_cols) { cond_col <- col; break }
      }
      if (is.null(cond_col)) {
        return(plotly_empty() %>% layout(title = "No condition info available"))
      }
      sobj <- current_seurat()
      cond_levels <- levels(factor(sobj@meta.data[[cond_col]]))
      is_ctrl <- grepl("^(control|young|ctrl|wt|vehicle|sham|innervat|baseline|normal|healthy)",
                       tolower(cond_levels))
      if (!any(is_ctrl) && all(grepl("\\d+\\s*month", tolower(cond_levels)))) {
        nums <- as.numeric(gsub("[^0-9]", "", cond_levels))
        is_ctrl <- nums == min(nums, na.rm = TRUE)
      }
      if (!any(is_ctrl)) is_ctrl[1] <- TRUE
      ctrl_level <- cond_levels[is_ctrl][1]
      treat_level <- cond_levels[!is_ctrl][1]
      
      expr_data <- FetchData(sobj, vars = c(gene, group_col, cond_col))
      colnames(expr_data) <- c("Expression", "Group", "Condition")
      expr_data$Expression <- pmax(expr_data$Expression, 0)
      expr_data$Group <- factor(expr_data$Group)
      expr_data$Condition <- factor(expr_data$Condition, levels = c(ctrl_level, treat_level))
      
      # Build split violin polygons manually using density()
      groups <- levels(expr_data$Group)
      max_dens <- 0
      dens_list <- list()
      for (g in groups) {
        for (cond in c(ctrl_level, treat_level)) {
          vals <- expr_data$Expression[expr_data$Group == g & expr_data$Condition == cond]
          if (length(vals) < 2) {
            dens_list[[paste(g, cond)]] <- data.frame(x = 0, y = 0)
            next
          }
          d <- density(vals, from = 0, to = max(vals) * 1.1, n = 512, adjust = 0.7)
          # Ensure endpoints converge to 0 for smooth top
          d$y[1] <- 0
          d$y[length(d$y)] <- 0
          max_dens <- max(max_dens, max(d$y))
          dens_list[[paste(g, cond)]] <- data.frame(x = d$x, y = d$y)
        }
      }
      
      poly_data <- do.call(rbind, lapply(seq_along(groups), function(i) {
        g <- groups[i]
        # Per-group max density for "width" scaling
        group_max <- max(
          max(dens_list[[paste(g, ctrl_level)]]$y),
          max(dens_list[[paste(g, treat_level)]]$y), 1e-10)
        polys <- lapply(c(ctrl_level, treat_level), function(cond) {
          dd <- dens_list[[paste(g, cond)]]
          dd$y <- dd$y / group_max * 0.45
          if (cond == ctrl_level) {
            # Left half: center line (bottom→top) then density curve (top→bottom)
            poly <- data.frame(
              x = c(rep(i, nrow(dd)), rev(i - dd$y)),
              y = c(dd$x, rev(dd$x)),
              Condition = cond, Group = g, stringsAsFactors = FALSE)
          } else {
            # Right half: density curve (bottom→top) then center line (top→bottom)
            poly <- data.frame(
              x = c(i + dd$y, rev(rep(i, nrow(dd)))),
              y = c(dd$x, rev(dd$x)),
              Condition = cond, Group = g, stringsAsFactors = FALSE)
          }
          poly
        })
        do.call(rbind, polys)
      }))
      poly_data$Condition <- factor(poly_data$Condition, levels = c(ctrl_level, treat_level))
      poly_data$id <- paste(poly_data$Group, poly_data$Condition)
      
      p <- ggplot(poly_data, aes(x = x, y = y, fill = Condition, group = id)) +
        geom_polygon(color = "black", linewidth = 0.3) +
        scale_x_continuous(breaks = seq_along(groups), labels = groups) +
        scale_y_continuous(limits = c(0, NA), expand = expansion(mult = c(0, 0.05))) +
        scale_fill_manual(values = setNames(c("#00BFC4", "#F8766D"), c(ctrl_level, treat_level))) +
        theme_minimal(base_family = unified_font_family) +
        theme(
          legend.position = "top",
          legend.text = element_text(size = 12),
          axis.text.x = element_text(angle = 45, hjust = 1, size = 12, color = "black"),
          axis.text.y = element_text(size = 12),
          axis.title.x = element_text(size = 12),
          axis.title.y = element_text(size = 12),
          plot.title = element_blank()) +
        xlab("Cell Type") +
        ylab("Expression")
      ggplotly(p, tooltip = "fill") %>% 
        layout(font = unified_font,
               legend = list(orientation = "h", x = 0.5, xanchor = "center", y = 1.05))
    }, "Error generating split violin plot")
  })
  
  # ===== Signature Score =====
  
  observeEvent(input$show_dataset_info_btn_ms, { shinyjs::toggle("dataset_info_panel_ms") })
  
  output$selected_datasets_table_ms <- renderDT({
    req(sample_info_data())
    data <- copy(sample_info_data())
    setnames(data, "Disease/treatment", "Model", skip_absent = TRUE)
    cols <- intersect(c("Model", "MA_ID", "GSE/SRA ID", "Tissue/cell", "Sex", "Mouse Strain", "Intervention Duration", "Control description", "Model description"), colnames(data))
    data <- data[, ..cols]
    datatable(data, options = list(pageLength = 10, scrollX = TRUE, order = list(list(0, "asc"))),
              rownames = FALSE, class = "cell-border stripe hover", selection = "none",
              caption = htmltools::tags$caption(style = "caption-side: bottom; font-size: 11px; color: #666; padding-top: 8px;",
                                                "GA: Gastrocnemius | TA: Tibialis anterior | SOL: Soleus | DP: Diaphragm | EDL: Extensor digitorum longus"))
  })
  
  ms_celltype_prev <- reactiveVal("All")
  observeEvent(input$ms_celltype, {
    sel <- input$ms_celltype
    if (is.null(sel) || length(sel) <= 1) { ms_celltype_prev(sel); return() }
    prev <- ms_celltype_prev()
    if ("All" %in% sel && !("All" %in% prev)) {
      updateSelectInput(session, "ms_celltype", selected = "All")
      ms_celltype_prev("All")
    } else if ("All" %in% sel) {
      updateSelectInput(session, "ms_celltype", selected = setdiff(sel, "All"))
      ms_celltype_prev(setdiff(sel, "All"))
    } else { ms_celltype_prev(sel) }
  }, ignoreInit = TRUE)
  
  # GeomSplitViolin definition
  GeomSplitViolin <- ggproto("GeomSplitViolin", GeomViolin,
                             draw_group = function(self, data, ..., draw_quantiles = NULL) {
                               data <- transform(data,
                                                 xminv = x - violinwidth * (x - xmin),
                                                 xmaxv = x + violinwidth * (xmax - x))
                               grp <- data[1, "group"]
                               newdata <- plyr::arrange(
                                 transform(data, x = if (grp %% 2 == 1) xminv else xmaxv),
                                 if (grp %% 2 == 1) y else -y)
                               newdata <- rbind(newdata[1, ], newdata, newdata[nrow(newdata), ], newdata[1, ])
                               newdata[c(1, nrow(newdata) - 1, nrow(newdata)), "x"] <- round(newdata[1, "x"])
                               if (length(draw_quantiles) > 0 & !scales::zero_range(range(data$y))) {
                                 stopifnot(all(draw_quantiles >= 0), all(draw_quantiles <= 1))
                                 quantiles <- ggplot2:::create_quantile_segment_frame(data, draw_quantiles)
                                 aesthetics <- data[rep(1, nrow(quantiles)), setdiff(names(data), c("x", "y")), drop = FALSE]
                                 aesthetics$alpha <- rep(1, nrow(quantiles))
                                 both <- cbind(quantiles, aesthetics)
                                 quantile_grob <- GeomPath$draw_panel(both, ...)
                                 ggplot2:::ggname("geom_split_violin", grid::grobTree(GeomPolygon$draw_panel(newdata, ...), quantile_grob))
                               } else {
                                 ggplot2:::ggname("geom_split_violin", GeomPolygon$draw_panel(newdata, ...))
                               }
                             }
  )
  
  geom_split_violin <- function(mapping = NULL, data = NULL, stat = "ydensity",
                                position = "identity", ..., draw_quantiles = NULL,
                                trim = TRUE, scale = "area", na.rm = FALSE,
                                show.legend = NA, inherit.aes = TRUE) {
    layer(data = data, mapping = mapping, stat = stat, geom = GeomSplitViolin,
          position = position, show.legend = show.legend, inherit.aes = inherit.aes,
          params = list(trim = trim, scale = scale, draw_quantiles = draw_quantiles, na.rm = na.rm, ...))
  }
  
  ms_result <- reactiveVal(NULL)
  ms_cache <- reactiveVal(list())  # key: "dataset|gene_set_hash" → score vector per cell
  ms_plot_grob <- reactiveVal(NULL)
  
  # Update ms_dataset choices
  
  observe({
    data <- sample_info_data()
    if (is.null(data) || nrow(data) == 0) return()
    first_ds <- data$MA_ID[1]
    updateSelectizeInput(session, "ms_dataset", choices = c("All", data$MA_ID), selected = first_ds)
  })
  
  # Update ms_celltype when dataset changes
  ms_dataset_prev <- reactiveVal("All")
  observeEvent(input$ms_dataset, {
    req(input$ms_dataset)
    sel <- input$ms_dataset
    prev <- ms_dataset_prev()
    if (length(sel) > 1) {
      if ("All" %in% sel && !("All" %in% prev)) {
        updateSelectizeInput(session, "ms_dataset", selected = "All")
        ms_dataset_prev("All")
        return()
      } else if ("All" %in% sel) {
        updateSelectizeInput(session, "ms_dataset", selected = setdiff(sel, "All"))
        ms_dataset_prev(setdiff(sel, "All"))
        return()
      }
    }
    ms_dataset_prev(sel)
    # Resolve dataset list
    data <- sample_info_data()
    if ("All" %in% input$ms_dataset) {
      ds_list <- if (!is.null(data)) data$MA_ID else character(0)
    } else {
      ds_list <- input$ms_dataset
    }
    if (length(ds_list) == 0) return()
    # Load Seurat objects to get all cell types across selected datasets
    all_ct <- character(0)
    cached <- seurat_objects()
    for (ds in ds_list) {
      seurat_path <- file.path("Data/seurat_objects", paste0(ds, ".rds"))
      if (!file.exists(seurat_path)) next
      tryCatch({
        if (ds %in% names(cached)) {
          obj <- cached[[ds]]
        } else {
          obj <- readRDS(seurat_path)
          cached[[ds]] <- obj
        }
        all_ct <- c(all_ct, unique(as.character(obj@meta.data$celltype)))
      }, error = function(e) NULL)
    }
    seurat_objects(cached)
    ct <- sort(unique(all_ct))
    if (length(ct) > 0) {
      updateSelectInput(session, "ms_celltype", choices = c("All", ct), selected = "All")
    }
  }, ignoreInit = TRUE)
  
  # Update ms_pathways selectizeInput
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
    updateSelectizeInput(session, "ms_pathways", choices = pathway_list, server = TRUE)
  })
  
  # Validate genes for Signature Score
  ms_validated_genes <- reactiveVal(NULL)
  
  observeEvent(input$ms_validate_genes_btn, {
    req(input$ms_dataset)
    ds <- input$ms_dataset[1]
    if (ds == "All") {
      data <- sample_info_data()
      ds <- data$MA_ID[1]
    }
    seurat_obj <- load_seurat_object(ds)
    if (is.null(seurat_obj)) {
      showNotification("Load dataset first", type = "warning"); return()
    }
    all_genes <- rownames(seurat_obj)
    
    if (input$ms_input_method == "manual") {
      gene_text <- trimws(input$ms_manual_genes)
      if (!nzchar(gene_text)) {
        gene_text <- "Actb, Gapdh, Myh1"
        updateTextAreaInput(session, "ms_manual_genes", value = gene_text)
      }
      input_genes <- unique(trimws(unlist(strsplit(gene_text, "[,\\s\n\r;]+"))))
    } else {
      req(input$ms_gene_file)
      file_content <- readLines(input$ms_gene_file$datapath, warn = FALSE)
      input_genes <- unique(trimws(unlist(strsplit(file_content, "[,\n\r;\t]+"))))
    }
    input_genes <- input_genes[nzchar(input_genes)]
    # Match (case-insensitive + mouse capitalization)
    genes_mouse <- paste0(toupper(substr(input_genes, 1, 1)), tolower(substr(input_genes, 2, nchar(input_genes))))
    found <- unique(c(input_genes[input_genes %in% all_genes], genes_mouse[genes_mouse %in% all_genes]))
    not_found <- setdiff(input_genes, c(input_genes[input_genes %in% all_genes], input_genes[genes_mouse %in% all_genes]))
    
    ms_validated_genes(found)
    
    output$ms_gene_validation_info <- renderUI({
      div(style = "background-color: #f5f5f5; padding: 8px; border-radius: 3px; margin: 5px 0; font-size: 11px;",
          p(paste0("Found: ", length(found), " / ", length(input_genes)), style = "margin: 0;"),
          if (length(not_found) > 0) p(paste("Not found:", paste(head(not_found, 5), collapse = ", "),
                                             if (length(not_found) > 5) "..." else ""), style = "color: orange; margin: 0;"))
    })
  })
  
  observeEvent(c(input$calculate_ms_btn, input$calculate_ms_btn2), ignoreInit = TRUE, {
    if (is.null(input$ms_dataset) || length(input$ms_dataset) == 0) {
      showNotification("Please select at least one dataset", type = "warning"); return()
    }
    datasets <- input$ms_dataset
    if ("All" %in% datasets) {
      data <- sample_info_data()
      datasets <- data$MA_ID
    }
    
    shinyjs::show("ms_progress")
    on.exit(shinyjs::hide("ms_progress"))
    
    # Get gene list(s) from pathway or manual
    gene_sets_GRCm38 <- NULL
    if (input$ms_input_method == "pathway") {
      selected_pathways <- input$ms_pathways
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
      gene_sets <- lapply(selected_pathways, function(pw) {
        genes <- unique(as.character(pathway_info[as.character(get(pathway_col)) == pw][[symbol_col]]))
        genes[!is.na(genes) & nzchar(genes)]
      })
      names(gene_sets) <- selected_pathways
      # same gene sets with GRCm38 symbols, used for ZN11090497
      pathway_info_38 <- load_pathway_gene_table_GRCm38()
      if (!is.null(pathway_info_38)) {
        gene_sets_GRCm38 <- lapply(selected_pathways, function(pw) {
          genes <- unique(as.character(pathway_info_38[as.character(get(pathway_col)) == pw][[symbol_col]]))
          genes[!is.na(genes) & nzchar(genes)]
        })
        names(gene_sets_GRCm38) <- selected_pathways
      }
    } else if (input$ms_input_method == "upload") {
      validated <- ms_validated_genes()
      if (!is.null(validated) && length(validated) > 0) {
        gene_sets <- list("Uploaded gene set" = validated)
      } else {
        req(input$ms_gene_file)
        file_content <- readLines(input$ms_gene_file$datapath, warn = FALSE)
        genes <- unique(trimws(unlist(strsplit(file_content, "[,\n\r;\t]+"))))
        genes <- genes[nzchar(genes)]
        if (length(genes) == 0) {
          showNotification("No genes found in uploaded file", type = "warning"); return()
        }
        gene_sets <- list("Uploaded gene set" = genes)
      }
    } else {
      validated <- ms_validated_genes()
      if (!is.null(validated) && length(validated) > 0) {
        gene_sets <- list(" " = validated)
      } else {
        gene_text <- trimws(input$ms_manual_genes)
        if (!nzchar(gene_text)) {
          gene_text <- "Actb, Gapdh, Myh1"
          showNotification("No genes entered. Using example genes.", type = "message")
        }
        genes <- unique(trimws(unlist(strsplit(gene_text, "[,\\s\n\r;]+"))))
        genes <- genes[nzchar(genes)]
        gene_sets <- list(" " = genes)
      }
    }
    
    # Model color mapping
    model_colors <- c(Dexamethasone = "#FF9896", Cachexia = "#2CA02C",
                      Denervation = "#1F77B4", Aging = "#D62728")
    ctrl_color <- "grey75"
    
    # Process each dataset
    sinfo <- sample_info_data()
    all_md <- list()
    score_cols <- NULL
    score_labels <- NULL
    dataset_models <- character(0)
    
    for (ds in datasets) {
      seurat_obj <- load_seurat_object(ds)
      if (is.null(seurat_obj)) {
        showNotification(paste("Failed to load:", ds), type = "error"); next
      }
      
      # Get model name from metatable
      ds_model <- trimws(as.character(sinfo[MA_ID == ds, `Disease/treatment`][[1]][1]))
      dataset_models[ds] <- ds_model
      
      # Find condition column
      metadata_cols <- colnames(seurat_obj@meta.data)
      condition_col <- NULL
      for (col in c("condition", "treatment", "stim", "state", "group")) {
        if (col %in% metadata_cols) { condition_col <- col; break }
      }
      if (is.null(condition_col)) {
        showNotification(paste("No condition column in:", ds), type = "error"); next
      }
      
      # Determine condition levels (Control first)
      cond_vals <- unique(as.character(seurat_obj@meta.data[[condition_col]]))
      ctrl_idx <- grep("control|ctrl|innervated|young|5 month", cond_vals, ignore.case = TRUE)
      if (length(ctrl_idx) > 0) {
        group_levels <- c(cond_vals[ctrl_idx[1]], setdiff(cond_vals, cond_vals[ctrl_idx[1]]))
      } else {
        group_levels <- sort(cond_vals)
      }
      
      # Cell Type filter
      all_celltypes <- sort(unique(as.character(seurat_obj@meta.data$celltype)))
      if (!("All" %in% input$ms_celltype)) {
        use_celltypes <- intersect(input$ms_celltype, all_celltypes)
      } else {
        use_celltypes <- all_celltypes
      }
      if (length(use_celltypes) == 0) next
      
      updateSelectInput(session, "ms_celltype", choices = c("All", all_celltypes), selected = input$ms_celltype)
      
      # AddModuleScore (with caching)
      all_genes <- rownames(seurat_obj)
      ds_score_cols <- character(0)
      ds_score_labels <- character(0)
      cache <- ms_cache()
      
      gs_list <- if (ds == "ZN11090497_cancer" && !is.null(gene_sets_GRCm38)) gene_sets_GRCm38 else gene_sets
      for (i in seq_along(gs_list)) {
        gs_genes <- gs_list[[i]]
        gs_genes_mouse <- paste0(toupper(substr(gs_genes, 1, 1)), tolower(substr(gs_genes, 2, nchar(gs_genes))))
        gs_genes_found <- unique(c(gs_genes[gs_genes %in% all_genes], gs_genes_mouse[gs_genes_mouse %in% all_genes]))
        if (length(gs_genes_found) == 0) next
        if (length(gs_genes_found) < 2) {
          if (length(gs_list) == 1) {
            showNotification("Only 1 gene matched. Minimum 2 genes required for module score.", type = "warning")
          } else {
            showNotification(paste0("Gene set '", names(gs_list)[i], "': only 1 gene matched, skipped."), type = "warning")
          }
          next
        }
        
        # Cache key: dataset + sorted gene list
        cache_key <- paste0(ds, "|", digest::digest(sort(gs_genes_found), algo = "md5"))
        col_name <- paste0("ms_", i)
        actual_col <- paste0(col_name, "1")
        
        if (!is.null(cache[[cache_key]])) {
          # Use cached scores
          seurat_obj@meta.data[[actual_col]] <- cache[[cache_key]][rownames(seurat_obj@meta.data)]
        } else {
          seurat_obj <- AddModuleScore(seurat_obj, features = list(gs_genes_found),
                                       name = col_name, ctrl = min(100, length(gs_genes_found)), assay = "RNA")
          # Store in cache
          scores <- seurat_obj@meta.data[[actual_col]]
          names(scores) <- rownames(seurat_obj@meta.data)
          cache[[cache_key]] <- scores
        }
        ds_score_cols <- c(ds_score_cols, actual_col)
        ds_score_labels <- c(ds_score_labels, format_pathway_name(names(gs_list)[i]))
      }
      
      ms_cache(cache)
      
      if (length(ds_score_cols) == 0) next
      if (is.null(score_cols)) { score_cols <- ds_score_cols; score_labels <- ds_score_labels }
      
      # Build plot data
      md <- seurat_obj@meta.data[, c(condition_col, "celltype", ds_score_cols), drop = FALSE]
      md <- md[md$celltype %in% use_celltypes & md[[condition_col]] %in% group_levels, ]
      md$group_original <- md[[condition_col]]
      md$group <- factor(md[[condition_col]], levels = group_levels, labels = c("Control", "Treatment"))
      md$dataset <- ds
      md$model <- ds_model
      md <- md[, c("group", "group_original", "celltype", "dataset", "model", ds_score_cols), drop = FALSE]
      all_md[[ds]] <- md
    }
    
    if (length(all_md) == 0) {
      showNotification("No signature scores could be calculated", type = "error"); return()
    }
    
    combined_md <- do.call(rbind, all_md)
    combined_md$dataset <- factor(combined_md$dataset, levels = datasets)
    
    ms_result(list(md = combined_md, score_cols = score_cols, score_labels = score_labels,
                   group_levels = c("Control", "Treatment"),
                   celltypes = use_celltypes, datasets = datasets,
                   dataset_models = dataset_models,
                   n_genes = sapply(gene_sets, length)))
    showNotification(paste("Signature scores calculated for", length(score_cols), "gene set(s)!"), type = "message")
  })
  
  # Update condition selector when ms_result changes
  
  observe({
    res <- ms_result()
    req(res)
    conds <- unique(as.character(res$md$group_original))
    updateSelectInput(session, "ms_select_condition", choices = c("All", conds), selected = "All")
  })
  
  # Summary info
  output$ms_summary_info <- renderUI({
    res <- ms_result()
    if (is.null(res)) return(NULL)
    sinfo <- sample_info_data()
    
    n_samples <- length(res$datasets)
    models <- unique(unname(res$dataset_models[res$datasets]))
    tissues <- unique(unlist(lapply(res$datasets, function(ds) {
      as.character(sinfo[MA_ID == ds, `Tissue/cell`])
    })))
    
    div(style = "background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); color: white; padding: 15px; border-radius: 8px;",
        h5(paste("\U0001f4ca", n_samples, "Dataset(s) -", paste(models, collapse = " + ")), style = "margin: 0 0 10px 0;"),
        div(style = "display: flex; gap: 15px; flex-wrap: wrap;",
            div(style = "background: rgba(255,255,255,0.2); padding: 8px 12px; border-radius: 5px;",
                strong(length(tissues)), " Tissue(s)"),
            div(style = "background: rgba(255,255,255,0.2); padding: 8px 12px; border-radius: 5px;",
                paste(tissues, collapse = ", "))))
  })
  
  # Split violin plot (manual density polygon - no GeomSplitViolin group issues)
  output$ms_violin_plot <- renderPlotly({
    res <- ms_result()
    req(res)
    
    md <- res$md
    score_cols <- res$score_cols
    score_labels <- res$score_labels
    celltypes <- res$celltypes
    
    # Model color mapping
    model_colors <- c(Dexamethasone = "#FF9896", Cachexia = "#2CA02C",
                      Denervation = "#1F77B4", Aging = "#D62728")
    ctrl_color <- "grey75"
    
    # === Merged mode: no condition split, compare cell types only ===
    if (input$ms_view_mode == "merge_all" || 
        (input$ms_view_mode == "merge_per_cond" && isTRUE(input$ms_select_condition == "All"))) {
      n_modules <- length(score_cols)
      plot_list <- lapply(seq_along(res$datasets), function(ds_idx) {
        ds <- res$datasets[ds_idx]
        ds_md <- md[md$dataset == ds, ]
        valid_ct <- intersect(celltypes, unique(as.character(ds_md$celltype)))
        if (length(valid_ct) == 0) return(NULL)
        
        module_plots <- lapply(seq_along(score_cols), function(mi) {
          sc <- score_cols[mi]
          plot_df <- do.call(rbind, lapply(seq_along(valid_ct), function(ci) {
            ct <- valid_ct[ci]
            vals <- ds_md[[sc]][ds_md$celltype == ct]
            if (length(vals) == 0) return(NULL)
            data.frame(x = ci, y = vals, celltype = ct, stringsAsFactors = FALSE)
          }))
          if (is.null(plot_df) || nrow(plot_df) == 0) return(NULL)
          
          p <- ggplot(plot_df, aes(x = factor(x), y = y, fill = celltype)) +
            geom_violin(color = "black", linewidth = 0.3, alpha = 0.7, width = 0.6) +
            geom_boxplot(width = 0.06, outlier.shape = NA, alpha = 0.6, linewidth = 0.2, fill = "white") +
            scale_x_discrete(labels = valid_ct) +
            scale_fill_manual(values = celltype_palette) +
            scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
            labs(y = if (ds_idx == 1) "Signature score" else "") +
            theme_classic(base_family = "") +
            theme(axis.title.x = element_blank(),
                  axis.title.y = element_text(size = 11),
                  axis.text = element_text(size = 10, color = "black"),
                  axis.text.x = element_text(angle = 45, hjust = 1),
                  legend.position = "none",
                  panel.border = element_blank())
          
          # Significance stars: each celltype vs all others (Wilcoxon)
          star_data <- do.call(rbind, lapply(seq_along(valid_ct), function(ci) {
            ct <- valid_ct[ci]
            v1 <- ds_md[[sc]][ds_md$celltype == ct]
            v2 <- ds_md[[sc]][ds_md$celltype != ct]
            if (length(v1) < 3 || length(v2) < 3) return(NULL)
            pval <- tryCatch(wilcox.test(v1, v2)$p.value, error = function(e) NA)
            ymax <- max(plot_df$y, na.rm = TRUE)
            star <- ifelse(is.na(pval), "", ifelse(pval < 0.05, "*", ""))
            data.frame(x = ci, y = ymax * 1.08, label = star, stringsAsFactors = FALSE)
          }))
          if (!is.null(star_data) && nrow(star_data) > 0) {
            star_data$y <- max(star_data$y, na.rm = TRUE)
            p <- p + geom_text(data = star_data, inherit.aes = FALSE,
                               aes(x = x, y = y, label = label), size = 13 / .pt, vjust = -0.3)
          }
          p
        })
        module_plots <- module_plots[!sapply(module_plots, is.null)]
        if (length(module_plots) == 0) return(NULL)
        list(ds = ds, plots = module_plots)
      })
      plot_list <- plot_list[!sapply(plot_list, is.null)]
      if (length(plot_list) == 0) return(NULL)
      
      n_ds <- length(plot_list)
      n_mod <- length(score_cols)
      n_ct <- length(celltypes)
      per_module <- if (n_ct <= 2 && n_ds <= 1) 280 else 380
      h_px <- 40 + n_mod * per_module
      
      plotly_list <- list()
      for (i in seq_len(n_mod)) {
        for (j in seq_len(n_ds)) {
          p_gg <- plot_list[[j]]$plots[[i]] +
            theme(plot.title = element_blank(), plot.subtitle = element_blank(),
                  plot.margin = margin(2, 2, 2, 2))
          p_ly <- ggplotly(p_gg, tooltip = "none") %>%
            layout(font = list(family = "Helvetica, Arial, sans-serif"), showlegend = FALSE)
          for (tr_idx in seq_along(p_ly$x$data)) {
            if (isTRUE(p_ly$x$data[[tr_idx]]$type == "box")) {
              p_ly$x$data[[tr_idx]]$marker <- list(opacity = 0)
              p_ly$x$data[[tr_idx]]$width <- 0.18
              p_ly$x$data[[tr_idx]]$line <- list(width = 1, color = "black")
              p_ly$x$data[[tr_idx]]$fillcolor <- "rgba(255,255,255,0.6)"
            }
          }
          plotly_list[[length(plotly_list) + 1]] <- p_ly
        }
      }
      
      sp <- subplot(plotly_list, nrows = n_mod, shareX = FALSE, shareY = FALSE,
                    titleX = FALSE, titleY = TRUE, margin = 0.01) %>%
        layout(font = list(family = "Helvetica, Arial, sans-serif"),
               height = h_px, hovermode = FALSE,
               margin = list(b = 40, t = 100, l = 80, r = 60))
      
      x_gap <- 0.03; col_w <- (1 - x_gap * (n_ds - 1)) / n_ds
      y_gap_px <- 110; plot_body_px <- h_px - 140
      y_gap <- if (n_mod > 1) y_gap_px / plot_body_px else 0
      row_h <- (1 - y_gap * (n_mod - 1)) / n_mod
      for (i in seq_len(n_mod)) {
        for (j in seq_len(n_ds)) {
          idx <- (i - 1) * n_ds + j
          ax_suffix <- if (idx == 1) "" else as.character(idx)
          x0 <- (j - 1) * (col_w + x_gap); x1 <- x0 + col_w
          y1 <- 1 - (i - 1) * (row_h + y_gap); y0 <- y1 - row_h
          sp$x$layout[[paste0("xaxis", ax_suffix)]]$domain <- c(x0, x1)
          sp$x$layout[[paste0("yaxis", ax_suffix)]]$domain <- c(y0, y1)
        }
      }
      ann <- list()
      for (j in seq_len(n_ds)) {
        x_pos <- (j - 1) * (col_w + x_gap) + col_w / 2
        ann[[length(ann) + 1]] <- list(text = paste0("<b>", plot_list[[j]]$ds, "</b>"),
                                       x = x_pos, y = 1.06, xref = "paper", yref = "paper",
                                       xanchor = "center", yanchor = "bottom", showarrow = FALSE,
                                       font = list(size = 15, family = "Helvetica, Arial, sans-serif"))
      }
      for (i in seq_len(n_mod)) {
        y_top <- 1 - (i - 1) * (row_h + y_gap)
        ann[[length(ann) + 1]] <- list(text = res$score_labels[i],
                                       x = 0, y = y_top + 0.005, xref = "paper", yref = "paper",
                                       xanchor = "left", yanchor = "bottom", showarrow = FALSE,
                                       font = list(size = 12, family = "Helvetica, Arial, sans-serif"))
      }
      sp <- sp %>% layout(annotations = ann) %>%
        config(displayModeBar = TRUE, displaylogo = FALSE,
               modeBarButtonsToRemove = c("pan2d", "select2d", "lasso2d", "autoScale2d"))
      ms_plot_grob(NULL)
      return(sp)
    }
    # === End merged mode ===
    
    # === Merge per Condition mode: cell type comparison within selected condition ===
    if (input$ms_view_mode == "merge_per_cond") {
      sel_cond <- input$ms_select_condition
      req(sel_cond)
      n_modules <- length(score_cols)
      plot_list <- lapply(seq_along(res$datasets), function(ds_idx) {
        ds <- res$datasets[ds_idx]
        ds_md <- md[md$dataset == ds, ]
        cond_md <- ds_md[ds_md$group_original == sel_cond, ]
        valid_ct <- intersect(celltypes, unique(as.character(cond_md$celltype)))
        if (length(valid_ct) == 0) return(NULL)
        
        module_plots <- lapply(seq_along(score_cols), function(mi) {
          sc <- score_cols[mi]
          plot_df <- do.call(rbind, lapply(seq_along(valid_ct), function(ci) {
            ct <- valid_ct[ci]
            vals <- cond_md[[sc]][cond_md$celltype == ct]
            if (length(vals) == 0) return(NULL)
            data.frame(x = ci, y = vals, celltype = ct, stringsAsFactors = FALSE)
          }))
          if (is.null(plot_df) || nrow(plot_df) == 0) return(NULL)
          
          p <- ggplot(plot_df, aes(x = factor(x), y = y, fill = celltype)) +
            geom_violin(color = "black", linewidth = 0.3, alpha = 0.7, width = 0.6) +
            geom_boxplot(width = 0.06, outlier.shape = NA, alpha = 0.6, linewidth = 0.2, fill = "white") +
            scale_x_discrete(labels = valid_ct) +
            scale_fill_manual(values = celltype_palette) +
            scale_y_continuous(expand = expansion(mult = c(0.05, 0.15))) +
            labs(y = if (ds_idx == 1) "Signature score" else "") +
            theme_classic(base_family = "") +
            theme(axis.title.x = element_blank(),
                  axis.title.y = element_text(size = 11),
                  axis.text = element_text(size = 10, color = "black"),
                  axis.text.x = element_text(angle = 45, hjust = 1),
                  legend.position = "none",
                  panel.border = element_blank())
          
          # Stars: each celltype vs rest within this condition
          star_data <- do.call(rbind, lapply(seq_along(valid_ct), function(ci) {
            ct <- valid_ct[ci]
            v1 <- cond_md[[sc]][cond_md$celltype == ct]
            v2 <- cond_md[[sc]][cond_md$celltype != ct]
            if (length(v1) < 3 || length(v2) < 3) return(NULL)
            pval <- tryCatch(wilcox.test(v1, v2)$p.value, error = function(e) NA)
            ymax <- max(plot_df$y, na.rm = TRUE)
            star <- ifelse(is.na(pval), "", ifelse(pval < 0.05, "*", ""))
            data.frame(x = ci, y = ymax * 1.08, label = star, stringsAsFactors = FALSE)
          }))
          if (!is.null(star_data) && nrow(star_data) > 0) {
            star_data$y <- max(star_data$y, na.rm = TRUE)
            p <- p + geom_text(data = star_data, inherit.aes = FALSE,
                               aes(x = x, y = y, label = label), size = 13 / .pt, vjust = -0.3)
          }
          p
        })
        module_plots <- module_plots[!sapply(module_plots, is.null)]
        if (length(module_plots) == 0) return(NULL)
        list(ds = ds, plots = module_plots)
      })
      plot_list <- plot_list[!sapply(plot_list, is.null)]
      if (length(plot_list) == 0) return(NULL)
      
      n_ds <- length(plot_list)
      n_mod <- length(score_cols)
      n_ct <- length(celltypes)
      per_module <- if (n_ct <= 2 && n_ds <= 1) 280 else 380
      h_px <- 40 + n_mod * per_module
      
      plotly_list <- list()
      for (i in seq_len(n_mod)) {
        for (j in seq_len(n_ds)) {
          p_gg <- plot_list[[j]]$plots[[i]] +
            theme(plot.title = element_blank(), plot.subtitle = element_blank(),
                  plot.margin = margin(2, 2, 2, 2))
          p_ly <- ggplotly(p_gg, tooltip = "none") %>%
            layout(font = list(family = "Helvetica, Arial, sans-serif"), showlegend = FALSE)
          for (tr_idx in seq_along(p_ly$x$data)) {
            if (isTRUE(p_ly$x$data[[tr_idx]]$type == "box")) {
              p_ly$x$data[[tr_idx]]$marker <- list(opacity = 0)
              p_ly$x$data[[tr_idx]]$width <- 0.18
              p_ly$x$data[[tr_idx]]$line <- list(width = 1, color = "black")
              p_ly$x$data[[tr_idx]]$fillcolor <- "rgba(255,255,255,0.6)"
            }
          }
          plotly_list[[length(plotly_list) + 1]] <- p_ly
        }
      }
      
      sp <- subplot(plotly_list, nrows = n_mod, shareX = FALSE, shareY = FALSE,
                    titleX = FALSE, titleY = TRUE, margin = 0.01) %>%
        layout(font = list(family = "Helvetica, Arial, sans-serif"),
               height = h_px, hovermode = FALSE,
               margin = list(b = 40, t = 100, l = 80, r = 60))
      
      x_gap <- 0.03; col_w <- (1 - x_gap * (n_ds - 1)) / n_ds
      y_gap_px <- 110; plot_body_px <- h_px - 140
      y_gap <- if (n_mod > 1) y_gap_px / plot_body_px else 0
      row_h <- (1 - y_gap * (n_mod - 1)) / n_mod
      for (i in seq_len(n_mod)) {
        for (j in seq_len(n_ds)) {
          idx <- (i - 1) * n_ds + j
          ax_suffix <- if (idx == 1) "" else as.character(idx)
          x0 <- (j - 1) * (col_w + x_gap); x1 <- x0 + col_w
          y1 <- 1 - (i - 1) * (row_h + y_gap); y0 <- y1 - row_h
          sp$x$layout[[paste0("xaxis", ax_suffix)]]$domain <- c(x0, x1)
          sp$x$layout[[paste0("yaxis", ax_suffix)]]$domain <- c(y0, y1)
        }
      }
      ann <- list()
      for (j in seq_len(n_ds)) {
        x_pos <- (j - 1) * (col_w + x_gap) + col_w / 2
        ann[[length(ann) + 1]] <- list(text = paste0("<b>", plot_list[[j]]$ds, " (", sel_cond, ")</b>"),
                                       x = x_pos, y = 1.06, xref = "paper", yref = "paper",
                                       xanchor = "center", yanchor = "bottom", showarrow = FALSE,
                                       font = list(size = 16, family = "Helvetica, Arial, sans-serif"))
      }
      for (i in seq_len(n_mod)) {
        y_top <- 1 - (i - 1) * (row_h + y_gap)
        ann[[length(ann) + 1]] <- list(text = res$score_labels[i],
                                       x = 0, y = y_top + 0.005, xref = "paper", yref = "paper",
                                       xanchor = "left", yanchor = "bottom", showarrow = FALSE,
                                       font = list(size = 12, family = "Helvetica, Arial, sans-serif"))
      }
      sp <- sp %>% layout(annotations = ann) %>%
        config(displayModeBar = TRUE, displaylogo = FALSE,
               modeBarButtonsToRemove = c("pan2d", "select2d", "lasso2d", "autoScale2d"))
      ms_plot_grob(NULL)
      return(sp)
    }
    # === End merge per condition mode ===
    
    n_datasets <- length(res$datasets)
    n_modules <- length(score_cols)
    
    # Build one plot per dataset
    plot_list <- lapply(seq_along(res$datasets), function(ds_idx) {
      ds <- res$datasets[ds_idx]
      ds_md <- md[md$dataset == ds, ]
      ds_model <- res$dataset_models[ds]
      treat_color <- model_colors[trimws(ds_model)]
      if (is.null(treat_color) || is.na(treat_color)) {
        # Try case-insensitive match
        match_idx <- which(tolower(names(model_colors)) == tolower(trimws(ds_model)))
        treat_color <- if (length(match_idx) > 0) model_colors[match_idx[1]] else "#E8AF31"
      }
      
      # Use all celltypes present in this dataset
      valid_ct <- intersect(celltypes, unique(as.character(ds_md$celltype)))
      if (length(valid_ct) == 0) return(NULL)
      
      # Build plots per module (pathway)
      module_plots <- lapply(seq_along(score_cols), function(mi) {
        sc <- score_cols[mi]
        sc_label <- score_labels[mi]
        
        # Build density polygons
        poly_data <- do.call(rbind, lapply(seq_along(valid_ct), function(ci) {
          ct <- valid_ct[ci]
          ctrl_vals <- ds_md[[sc]][ds_md$group == "Control" & ds_md$celltype == ct]
          treat_vals <- ds_md[[sc]][ds_md$group == "Treatment" & ds_md$celltype == ct]
          
          all_vals <- c(ctrl_vals, treat_vals)
          if (length(all_vals) < 2) return(NULL)
          y_range <- range(all_vals, na.rm = TRUE)
          
          make_poly <- function(vals, side) {
            if (length(vals) < 2) return(NULL)
            d <- density(vals, n = 256, from = y_range[1], to = y_range[2], adjust = 1.5)
            d$y[1] <- 0; d$y[length(d$y)] <- 0
            data.frame(x_val = d$x, dens = d$y, side = side)
          }
          
          d_ctrl <- make_poly(ctrl_vals, "Control")
          d_treat <- make_poly(treat_vals, "Treatment")
          if (is.null(d_ctrl) && is.null(d_treat)) return(NULL)
          
          # Normalize density to max across available sides
          max_dens <- max(c(if (!is.null(d_ctrl)) d_ctrl$dens,
                            if (!is.null(d_treat)) d_treat$dens), na.rm = TRUE)
          if (max_dens == 0) return(NULL)
          
          result <- NULL
          if (!is.null(d_ctrl)) {
            d_ctrl$dens <- d_ctrl$dens / max_dens * 0.42
            ctrl_poly <- data.frame(
              x = c(rep(ci, nrow(d_ctrl)), rev(ci - d_ctrl$dens)),
              y = c(d_ctrl$x_val, rev(d_ctrl$x_val)),
              fill_group = "Control", celltype = ct, stringsAsFactors = FALSE)
            result <- rbind(result, ctrl_poly)
          }
          if (!is.null(d_treat)) {
            d_treat$dens <- d_treat$dens / max_dens * 0.42
            treat_poly <- data.frame(
              x = c(ci + d_treat$dens, rev(rep(ci, nrow(d_treat)))),
              y = c(d_treat$x_val, rev(d_treat$x_val)),
              fill_group = ds_model, celltype = ct, stringsAsFactors = FALSE)
            result <- rbind(result, treat_poly)
          }
          result
        }))
        
        if (is.null(poly_data) || nrow(poly_data) == 0) return(NULL)
        poly_data$id <- paste(poly_data$celltype, poly_data$fill_group)
        
        # Boxplot data (original scores mapped to same x coordinates)
        box_data <- do.call(rbind, lapply(seq_along(valid_ct), function(ci) {
          ct <- valid_ct[ci]
          ctrl_vals <- ds_md[[sc]][ds_md$group == "Control" & ds_md$celltype == ct]
          treat_vals <- ds_md[[sc]][ds_md$group == "Treatment" & ds_md$celltype == ct]
          rbind(
            if (length(ctrl_vals) > 0) data.frame(x = ci - 0.15, y = ctrl_vals, fill_group = "Control", stringsAsFactors = FALSE),
            if (length(treat_vals) > 0) data.frame(x = ci + 0.15, y = treat_vals, fill_group = ds_model, stringsAsFactors = FALSE)
          )
        }))
        
        # Significance stars
        star_data <- do.call(rbind, lapply(seq_along(valid_ct), function(ci) {
          ct <- valid_ct[ci]
          v1 <- ds_md[[sc]][ds_md$group == "Treatment" & ds_md$celltype == ct]
          v2 <- ds_md[[sc]][ds_md$group == "Control" & ds_md$celltype == ct]
          if (length(v1) < 3 || length(v2) < 3) return(NULL)
          pval <- tryCatch(wilcox.test(v1, v2)$p.value, error = function(e) NA)
          ymax <- max(c(v1, v2), na.rm = TRUE)
          star <- ifelse(is.na(pval), "", ifelse(pval < 0.05, "*", ""))
          data.frame(x = ci, y = ymax * 1.15, label = star, stringsAsFactors = FALSE)
        }))
        
        fill_vals <- setNames(c(ctrl_color, treat_color), c("Control", ds_model))
        # For legend: show all unique models across all datasets (only on first plot)
        all_models <- unique(unname(res$dataset_models[res$datasets]))
        all_fill_vals <- c(Control = ctrl_color, model_colors[all_models])
        legend_breaks <- c("Control", all_models)
        
        p <- ggplot(poly_data, aes(x = x, y = y, fill = fill_group, group = id)) +
          geom_polygon(color = "black", linewidth = 0.3, alpha = 0.7) +
          geom_boxplot(data = box_data, inherit.aes = FALSE,
                       aes(x = x, y = y, group = interaction(x, fill_group), fill = fill_group),
                       width = 0.16, outlier.shape = NA, alpha = 0.6, linewidth = 0.3) +
          scale_x_continuous(breaks = seq_along(valid_ct), labels = valid_ct) +
          scale_fill_manual(values = all_fill_vals, breaks = if (ds_idx == 1) legend_breaks else character(0)) +
          scale_y_continuous(expand = expansion(mult = c(0.05, 0.12))) +
          labs(y = if (ds_idx == 1) "Signature score" else "") +
          theme_classic(base_family = "") +
          theme(legend.title = element_blank(),
                axis.title.x = element_blank(),
                legend.text = element_text(size = 11),
                axis.title.y = element_text(size = 11),
                axis.text = element_text(size = 10, color = "black"),
                axis.text.x = element_text(angle = 45, hjust = 1),
                legend.position = "none",
                panel.border = element_blank())
        
        if (!is.null(star_data) && nrow(star_data) > 0) {
          # Unify star y position
          star_data$y <- max(star_data$y, na.rm = TRUE)
          p <- p + geom_text(data = star_data, inherit.aes = FALSE,
                             aes(x = x, y = y, label = label), size = 13 / .pt, vjust = -0.3)
        }
        p
      })
      
      module_plots <- module_plots[!sapply(module_plots, is.null)]
      if (length(module_plots) == 0) return(NULL)
      
      # Return list of module plots per dataset
      list(ds = ds, ds_model = ds_model, plots = module_plots)
    })
    
    plot_list <- plot_list[!sapply(plot_list, is.null)]
    if (length(plot_list) == 0) return(NULL)
    
    n_ds <- length(plot_list)
    n_mod <- length(res$score_cols)
    
    for (j in seq_len(n_ds)) {
      for (i in seq_len(n_mod)) {
        plot_list[[j]]$plots[[i]] <- plot_list[[j]]$plots[[i]] +
          theme(plot.title = element_blank(), plot.subtitle = element_blank(),
                plot.margin = margin(2, 2, 2, 2))
      }
    }
    
    # Convert to plotly subplot
    
    # Convert each ggplot to plotly and arrange with subplot
    plotly_list <- list()
    for (i in seq_len(n_mod)) {
      for (j in seq_len(n_ds)) {
        p_gg <- plot_list[[j]]$plots[[i]]
        # Only show legend on first plot
        show_leg <- (i == 1 && j == 1)
        p_ly <- ggplotly(p_gg, tooltip = "none") %>%
          layout(font = list(family = "Helvetica, Arial, sans-serif"),
                 showlegend = show_leg)
        # Hide boxplot outliers and increase width
        for (tr_idx in seq_along(p_ly$x$data)) {
          if (isTRUE(p_ly$x$data[[tr_idx]]$type == "box")) {
            p_ly$x$data[[tr_idx]]$marker <- list(opacity = 0)
            p_ly$x$data[[tr_idx]]$width <- 0.2
          }
        }
        plotly_list[[length(plotly_list) + 1]] <- p_ly
      }
    }
    
    n_ct <- length(res$celltypes)
    n_ds2 <- length(res$datasets)
    per_module <- if (n_ct <= 2 && n_ds2 <= 1) 280 else 380
    h_px <- 40 + n_mod * per_module
    
    # Build subplot with minimal margin, then override domains for uniform sizing
    sp <- subplot(plotly_list, nrows = n_mod, shareX = FALSE, shareY = FALSE,
                  titleX = FALSE, titleY = TRUE, margin = 0.01) %>%
      layout(font = list(family = "Helvetica, Arial, sans-serif"),
             height = h_px,
             hovermode = FALSE,
             margin = list(b = 40, t = 100, l = 80, r = 120),
             legend = list(orientation = "v", x = 1.02, xanchor = "left", y = 1, yanchor = "top"))
    
    # Override subplot domains for uniform cell sizes
    x_gap <- 0.03  # small horizontal gap between columns
    plot_body_px <- h_px - 100 - 40  # minus top/bottom margin
    y_gap_px <- 110  # fixed pixel gap between rows
    y_gap <- if (n_mod > 1) y_gap_px / plot_body_px else 0
    col_w <- (1 - x_gap * (n_ds - 1)) / n_ds
    row_h <- (1 - y_gap * (n_mod - 1)) / n_mod
    
    for (i in seq_len(n_mod)) {
      for (j in seq_len(n_ds)) {
        idx <- (i - 1) * n_ds + j
        ax_suffix <- if (idx == 1) "" else as.character(idx)
        x0 <- (j - 1) * (col_w + x_gap)
        x1 <- x0 + col_w
        y1 <- 1 - (i - 1) * (row_h + y_gap)
        y0 <- y1 - row_h
        sp$x$layout[[paste0("xaxis", ax_suffix)]]$domain <- c(x0, x1)
        sp$x$layout[[paste0("yaxis", ax_suffix)]]$domain <- c(y0, y1)
      }
    }
    
    # Annotations: dataset titles (top of each column) + term labels (left of each row)
    ann <- list()
    # Dataset titles
    for (j in seq_len(n_ds)) {
      x_pos <- (j - 1) * (col_w + x_gap) + col_w / 2
      ann[[length(ann) + 1]] <- list(
        text = paste0("<b>", plot_list[[j]]$ds, "</b>"),
        x = x_pos, y = 1.06, xref = "paper", yref = "paper",
        xanchor = "center", yanchor = "bottom", showarrow = FALSE,
        font = list(size = 16, family = "Helvetica, Arial, sans-serif"))
    }
    # Term labels: just above each row's top edge
    for (i in seq_len(n_mod)) {
      y_top <- 1 - (i - 1) * (row_h + y_gap)
      ann[[length(ann) + 1]] <- list(
        text = res$score_labels[i],
        x = 0, y = y_top + 0.005, xref = "paper", yref = "paper",
        xanchor = "left", yanchor = "bottom", showarrow = FALSE,
        font = list(size = 12, family = "Helvetica, Arial, sans-serif"))
    }
    sp <- sp %>% layout(annotations = ann)
    
    sp <- sp %>% config(displayModeBar = TRUE, displaylogo = FALSE,
                        modeBarButtonsToRemove = c("pan2d", "select2d", "lasso2d", "autoScale2d"))
    
    ms_plot_grob(NULL)
    sp
  })
  
  output$ms_violin_plot_ui <- renderUI({
    res <- ms_result()
    n_ds <- if (is.null(res)) 1 else length(res$datasets)
    n_ct <- if (is.null(res)) 5 else length(res$celltypes)
    n_mod <- if (is.null(res)) 1 else length(res$score_cols)
    per_module <- if (n_ct <= 2 && n_ds <= 1) 280 else 380
    h <- 40 + n_mod * per_module
    min_per_ds <- max(350, n_ct * 35)
    w <- if (n_ds <= 1) max(1200, min_per_ds) else if (n_ds <= 3) n_ds * max(525, min_per_ds) else n_ds * min_per_ds
    plotlyOutput("ms_violin_plot", height = paste0(h, "px"), width = paste0(w, "px"))
  })
  
  # ===== Pathway Gene Table for DEG Heatmap =====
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

  # ZN11090497 was aligned to GRCm38: its pathway genes are converted from Entrez IDs to symbols
  # with a GRCm38 (Ensembl release 102) table (Data/ginfo1_GRCm38_102.csv) instead of gene_info.Rdata
  pathway_table_GRCm38 <- reactiveVal(NULL)
  load_pathway_gene_table_GRCm38 <- function() {
    tbl <- pathway_table_GRCm38()
    if (!is.null(tbl)) return(tbl)
    g_path <- "Data/ginfo1_GRCm38_102.csv"
    if (!file.exists(g_path)) return(NULL)
    base <- load_heatmap_pathway_gene_table()
    if (is.null(base)) return(NULL)
    g38 <- fread(g_path, colClasses = "character")
    g38 <- g38[!duplicated(Entrez), .(entrez_gene = Entrez, gene_symbol = Symbol)]
    tbl <- copy(base)
    tbl[, entrez_gene := as.character(entrez_gene)]
    tbl[, gene_symbol := NULL]
    tbl <- merge(tbl, g38, by = "entrez_gene", all.x = TRUE)
    tbl <- tbl[!is.na(gene_symbol) & nzchar(gene_symbol)]
    pathway_table_GRCm38(tbl)
    tbl
  }

  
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
    updateSelectizeInput(session, "heatmap_pathways",
                         choices = pathway_list, server = TRUE)
  })
  
  # ===== ORA Heatmap =====
  ora_datasets <- reactiveVal(list())
  
  observe({
    data <- sample_info_data()
    if (is.null(data) || !is.data.frame(data) || nrow(data) == 0) return()
    
    ora_list <- list()
    for (study_id in data$MA_ID) {
      file_path <- paste0("Data/", study_id, ".csv")
      if (file.exists(file_path)) {
        ora_data <- tryCatch(as.data.frame(fread(file_path)), error = function(e) NULL)
        if (!is.null(ora_data) && nrow(ora_data) > 0) ora_list[[study_id]] <- ora_data
      }
    }
    ora_datasets(ora_list)
    
    if (length(ora_list) > 0) {
      available_studies <- names(ora_list)
      model_choices <- character(0)
      for (model in unique(data[["Disease/treatment"]])) {
        model_studies <- intersect(data$MA_ID[data[["Disease/treatment"]] == model], available_studies)
        if (length(model_studies) > 0) model_choices <- c(model_choices, paste0(model, "_all"))
      }
      all_choices <- c("All", model_choices, available_studies)
      updateSelectInput(session, "ora_dataset", choices = all_choices, selected = "All")
      
      all_celltypes <- unique(unlist(lapply(ora_list, function(d) unique(d$celltype))))
      updateSelectInput(session, "ora_celltype", choices = c("All", sort(all_celltypes)), selected = "All")
    }
  })
  
  # Dataset Info toggle
  observeEvent(input$show_dataset_info_btn_ora, { shinyjs::toggle("dataset_info_panel_ora") })
  
  # Dataset Info table
  output$selected_datasets_table_ora <- renderDT({
    req(sample_info_data())
    data <- copy(sample_info_data())
    setnames(data, "Disease/treatment", "Model", skip_absent = TRUE)
    cols <- intersect(c("Model", "MA_ID", "GSE/SRA ID", "Tissue/cell", "Sex", "Mouse Strain", "Intervention Duration", "Control description", "Model description"), colnames(data))
    data <- data[, ..cols]
    datatable(data, options = list(pageLength = 10, scrollX = TRUE, processing = FALSE, order = list(list(0, "asc"))),
              rownames = FALSE, class = 'cell-border stripe hover', selection = 'none',
              caption = htmltools::tags$caption(style = "caption-side: bottom; font-size: 11px; color: #666; padding-top: 8px;",
                                                "GA: Gastrocnemius | TA: Tibialis anterior | SOL: Soleus | DP: Diaphragm | EDL: Extensor digitorum longus"))
  })
  
  # Summary info box
  output$dataset_selection_info_ora <- renderUI({
    req(input$ora_dataset, sample_info_data())
    sinfo <- sample_info_data()
    ora_list <- ora_datasets()
    available_studies <- names(ora_list)
    
    sel <- input$ora_dataset
    mapping <- list(All = available_studies)
    for (model in unique(sinfo[["Disease/treatment"]])) {
      model_studies <- intersect(sinfo$MA_ID[sinfo[["Disease/treatment"]] == model], available_studies)
      if (length(model_studies) > 0) mapping[[paste0(model, "_all")]] <- model_studies
    }
    selected_studies <- character(0)
    for (s in sel) {
      if (s %in% names(mapping)) selected_studies <- c(selected_studies, mapping[[s]])
      else selected_studies <- c(selected_studies, s)
    }
    selected_studies <- unique(intersect(selected_studies, available_studies))
    selected_data <- sinfo[sinfo$MA_ID %in% selected_studies, ]
    
    if (nrow(selected_data) == 0) return(div("No datasets selected"))
    
    n_datasets <- nrow(selected_data)
    models <- unique(selected_data[["Disease/treatment"]])
    tissues <- unique(selected_data[["Tissue/cell"]])
    
    div(style = "background: linear-gradient(135deg, #667eea 0%, #764ba2 100%); color: white; padding: 15px; border-radius: 8px;",
        h5(paste("\U0001f4ca", n_datasets, "Dataset(s) -", paste(add_abbr(models, model_abbr), collapse = " + ")),
           style = "margin: 0 0 10px 0;"),
        div(style = "display: flex; gap: 15px; flex-wrap: wrap;",
            div(style = "background: rgba(255,255,255,0.2); padding: 8px 12px; border-radius: 5px;",
                strong(length(tissues)), " Tissue(s)"),
            div(style = "background: rgba(255,255,255,0.2); padding: 8px 12px; border-radius: 5px;",
                paste(add_abbr(tissues, tissue_abbr), collapse = ", "))
        )
    )
  })
  
  # Update manual pathway selectizeInput choices (only after Generate)
  observe({
    locked <- ora_locked_settings()
    req(locked)
    ora_list <- ora_datasets()
    req(length(ora_list) > 0)
    
    all_pathways <- unique(unlist(lapply(ora_list, function(d) {
      d_filtered <- d[d$database == locked$database, ]
      unique(d_filtered$Description)
    })))
    all_pathways <- sort(all_pathways[!is.na(all_pathways) & nzchar(all_pathways)])
    
    if (length(all_pathways) > 0) {
      formatted_names <- format_pathway_name(all_pathways)
      ord <- order(formatted_names)
      all_pathways <- all_pathways[ord]
      names(all_pathways) <- formatted_names[ord]
      updateSelectizeInput(session, "ora_manual_pathways",
                           choices = all_pathways, selected = isolate(input$ora_manual_pathways), server = TRUE)
    }
  })
  
  ora_db_changed <- reactiveVal(FALSE)
  ora_last_btn <- reactiveVal(0)
  ora_locked_settings <- reactiveVal(NULL)
  
  ora_saved_locked <- reactiveVal(NULL)
  observeEvent(input$ora_database, {
    saved <- ora_saved_locked()
    current_locked <- ora_locked_settings()
    if (!is.null(current_locked)) {
      ora_saved_locked(current_locked)
      ora_locked_settings(NULL)
      ora_db_changed(TRUE)
    } else if (!is.null(saved) && saved$database == input$ora_database) {
      ora_locked_settings(saved)
      ora_saved_locked(NULL)
      ora_db_changed(FALSE)
    }
  }, ignoreInit = TRUE)
  
  # Generate button: lock dataset/celltype/database/direction
  observeEvent(input$generate_ora_btn, {
    if (ora_db_changed()) {
      updateSelectizeInput(session, "ora_manual_pathways", selected = character(0))
      ora_db_changed(FALSE)
    }
    ora_locked_settings(list(
      datasets = input$ora_dataset,
      celltype = input$ora_celltype,
      database = input$ora_database,
      direction = input$ora_direction,
      timestamp = Sys.time()
    ))
    ora_saved_locked(NULL)
  })
  
  # ORA heatmap reactive - triggers on locked_settings + filter options
  observe({
    req(ora_locked_settings())
    locked <- ora_locked_settings()
    
    # These are reactive (real-time update below the line)
    input$ora_input_method
    if (isolate(ora_locked_settings()$database) == "C2") input$ora_c2_sub
    input$ora_top_pathways
    input$ora_pval_threshold
    input$ora_manual_pathways
    input$ora_side_color
    input$ora_row_cluster
    input$ora_col_cluster
    input$ora_heatmaply_colors
    input$ora_scale
    input$ora_show_row_dend
    input$ora_show_col_dend
    input$ora_hide_pathway_names
    ora_list <- ora_datasets()
    req(length(ora_list) > 0)
    
    shinyjs::show("ora_heatmap_progress")
    on.exit(shinyjs::hide("ora_heatmap_progress"))
    
    data <- sample_info_data()
    available_studies <- names(ora_list)
    
    # Use locked settings for dataset/celltype/database/direction
    sel <- locked$datasets
    ora_database <- locked$database
    ora_direction <- locked$direction
    ora_celltype <- locked$celltype
    
    mapping <- list(All = available_studies)
    for (model in unique(data[["Disease/treatment"]])) {
      model_studies <- intersect(data$MA_ID[data[["Disease/treatment"]] == model], available_studies)
      if (length(model_studies) > 0) mapping[[paste0(model, "_all")]] <- model_studies
    }
    selected_studies <- character(0)
    for (s in sel) {
      if (s %in% names(mapping)) selected_studies <- c(selected_studies, mapping[[s]])
      else selected_studies <- c(selected_studies, s)
    }
    selected_studies <- unique(intersect(selected_studies, available_studies))
    
    # Combine and filter
    combined <- rbindlist(lapply(selected_studies, function(sid) {
      d <- ora_list[[sid]]
      d$sample <- sid
      d
    }), fill = TRUE)
    
    combined <- combined[database == ora_database & direction == ora_direction]
    # C2 sub-database filter
    if (ora_database == "C2" && !is.null(input$ora_c2_sub) && input$ora_c2_sub != "All") {
      combined <- combined[grepl(paste0("^", input$ora_c2_sub, "_"), ID)]
    }
    if (!("All" %in% ora_celltype)) {
      combined <- combined[celltype %in% ora_celltype]
    }
    
    # Pathway selection
    if (input$ora_input_method == "manual") {
      selected_pathways <- input$ora_manual_pathways
      # Remove gene sets not in current database
      valid_pathways <- unique(combined$Description)
      invalid <- setdiff(selected_pathways, valid_pathways)
      if (length(invalid) > 0) {
        selected_pathways <- intersect(selected_pathways, valid_pathways)
        updateSelectizeInput(session, "ora_manual_pathways", selected = selected_pathways)
        showNotification(paste0(length(invalid), " gene set(s) not found in ", ora_database, " and removed."), type = "warning")
      }
      if (is.null(selected_pathways) || length(selected_pathways) < 2) {
        showNotification("Please select at least 2 gene sets for heatmap.", type = "warning")
        output$ora_heatmap_plot <- renderPlotly({ plotly_empty() })
        return()
      }
      combined <- combined[Description %in% selected_pathways]
    } else {
      # Use threshold only to select which pathways to show, then include all p-values
      sig_pathways <- unique(combined[p.adjust <= input$ora_pval_threshold, Description])
      if (length(sig_pathways) == 0) {
        showNotification("No significant gene sets found with current filters", type = "warning")
        output$ora_heatmap_plot <- renderPlotly({ plotly_empty() })
        return()
      }
      combined <- combined[Description %in% sig_pathways]
    }
    
    if (nrow(combined) == 0 && input$ora_input_method != "manual") {
      showNotification("No significant gene sets found with current filters", type = "warning")
      output$ora_heatmap_plot <- renderPlotly({ plotly_empty() })
      return()
    }
    
    # Top N by frequency (for auto mode)
    if (input$ora_input_method == "auto") {
      combined[, gene_ratio_num := sapply(GeneRatio, function(x) { parts <- as.numeric(strsplit(as.character(x), "/")[[1]]); parts[1] / parts[2] })]
      pathway_freq <- combined[, .(N = .N, mean_gr = mean(gene_ratio_num, na.rm = TRUE)), by = Description][order(-N, -mean_gr)]
      top_pathways <- head(pathway_freq$Description, input$ora_top_pathways)
      combined <- combined[Description %in% top_pathways]
    }
    
    # Create matrix
    combined$comparison <- paste0(combined$celltype, "_", combined$sample)
    mat_data <- dcast(combined, Description ~ comparison, value.var = "p.adjust", fun.aggregate = min)
    # Add missing pathways (manual mode) as rows of NA → will become p=1
    if (input$ora_input_method == "manual" && !is.null(input$ora_manual_pathways)) {
      missing_pw <- setdiff(input$ora_manual_pathways, mat_data$Description)
      if (length(missing_pw) > 0) {
        missing_rows <- data.table(Description = missing_pw)
        for (col in setdiff(names(mat_data), "Description")) missing_rows[[col]] <- NA_real_
        mat_data <- rbind(mat_data, missing_rows)
      }
    }
    mat <- as.matrix(mat_data[, -1])
    rownames(mat) <- mat_data$Description
    
    # Transform to -log10
    mat[is.na(mat)] <- 1
    mat <- -log10(mat)
    mat[mat < 0] <- 0
    mat[is.infinite(mat)] <- max(mat[is.finite(mat)], na.rm = TRUE)
    
    # Scale clipping
    scale_max <- if (is.null(input$ora_scale) || is.na(input$ora_scale) || input$ora_scale <= 0) 5 else input$ora_scale
    mat[mat > scale_max] <- scale_max
    
    # Clean pathway names
    full_pathway_names <- format_pathway_name(rownames(mat))
    short_pathway_names <- ifelse(nchar(full_pathway_names) > 80,
                                  paste0(substr(full_pathway_names, 1, 77), "..."),
                                  full_pathway_names)
    rownames(mat) <- short_pathway_names
    
    if (nrow(mat) < 1 || ncol(mat) < 1) {
      showNotification("No data for heatmap"); return()
    }
    
    # mat: rows = pathways, cols = comparisons (same as DEG heatmap where rows=genes, cols=datasets)
    # No transpose needed - pathways on Y axis, comparisons on X axis
    
    # Color side bar
    comp_names <- colnames(mat)
    sinfo <- sample_info_data()
    model_map <- setNames(sinfo[["Disease/treatment"]], sinfo$MA_ID)
    
    comp_ct <- sapply(comp_names, function(cn) sub("_[^_]+$", "", cn))
    comp_sa <- sapply(comp_names, function(cn) sub("^.*_([^_]+_[^_]+)$", "\\1", cn))
    # Better extraction: celltype is before last underscore-separated MA_ID
    comp_sa <- sapply(comp_names, function(cn) {
      for (sid in selected_studies) {
        if (grepl(paste0("_", sid, "$"), cn)) return(sid)
      }
      return(sub("^[^_]+_", "", cn))
    })
    comp_ct <- sapply(seq_along(comp_names), function(i) {
      sub(paste0("_", comp_sa[i], "$"), "", comp_names[i])
    })
    
    col_ann <- data.frame(
      Model = as.factor(sapply(comp_sa, function(s) if (s %in% names(model_map)) model_map[s] else "Unknown")),
      CellType = as.factor(comp_ct),
      row.names = comp_names
    )
    
    # Sort columns by celltype (ABC order)
    col_order <- order(comp_ct, comp_sa)
    mat <- mat[, col_order, drop = FALSE]
    comp_names <- colnames(mat)
    col_ann <- col_ann[comp_names, , drop = FALSE]
    
    model_palette <- c(Aging = "#D62728", Cachexia = "#2CA02C", Denervation = "#1F77B4",
                       Dexamethasone = "#FF9896", DEX = "#FF9896", Disuse = "#E377C2", Cardiotoxin = "#9467BD")
    
    if (input$ora_side_color == "Cell Type") {
      col_side_df <- data.frame(CellType = col_ann$CellType, row.names = comp_names)
      ct_levels <- levels(col_ann$CellType)
      all_colors <- c("#E41A1C","#377EB8","#4DAF4A","#984EA3","#FF7F00","#A65628","#F781BF","#999999",
                      "#66C2A5","#FC8D62","#8DA0CB","#E78AC3","#A6D854","#FFD92F","#E5C494","#B3B3B3",
                      "#1B9E77","#D95F02","#7570B3","#E7298A")
      side_palette <- setNames(all_colors[seq_along(ct_levels)], ct_levels)
      legend_title <- "Cell Type"
      legend_levels <- ct_levels
      legend_palette <- side_palette
    } else {
      col_side_df <- data.frame(Model = col_ann$Model, row.names = comp_names)
      model_levels <- levels(col_ann$Model)
      # Ensure all model levels have a color
      side_palette <- model_palette[model_levels]
      missing <- is.na(side_palette)
      if (any(missing)) {
        extra_colors <- c("#8C564B","#17BECF","#BCBD22","#7F7F7F")
        side_palette[missing] <- extra_colors[seq_len(sum(missing))]
      }
      names(side_palette) <- model_levels
      legend_title <- "Model"
      legend_levels <- model_levels
      legend_palette <- side_palette
    }
    
    # Clustering
    cluster_rows_enabled <- input$ora_row_cluster != "None"
    cluster_cols_enabled <- input$ora_col_cluster != "None"
    min_rows <- if (input$ora_input_method == "manual") 2 else 5
    if (nrow(mat) < min_rows || ncol(mat) < 2) {
      if (ncol(mat) < 2) {
        showNotification("Need at least 2 datasets for heatmap.", type = "warning", duration = 8)
        return()
      }
      showNotification(paste0("Only ", nrow(mat), " pathway(s) found. Need at least ", min_rows, ". Try relaxing the p-value filter or selecting more datasets."), type = "warning", duration = 8)
      return()
    }
    
    row_dend <- NULL; col_dend <- NULL
    dist_method_rows <- NULL; dist_method_cols <- NULL
    
    # Check for zero-variance rows/cols (all NA→0)
    row_var <- apply(mat, 1, var, na.rm = TRUE)
    col_var <- apply(mat, 2, var, na.rm = TRUE)
    if (cluster_rows_enabled && sum(!is.na(row_var) & row_var > 1e-10) < 2) {
      showNotification("Insufficient variation across datasets for gene set clustering. Displaying without clustering.", type = "warning")
      cluster_rows_enabled <- FALSE
    }
    if (cluster_cols_enabled && sum(!is.na(col_var) & col_var > 1e-10) < 2) {
      showNotification("Insufficient variation across gene sets for dataset clustering. Displaying without clustering.", type = "warning")
      cluster_cols_enabled <- FALSE
    }
    
    if (cluster_rows_enabled && nrow(mat) >= 2) {
      if (input$ora_row_cluster %in% c("Spearman", "Pearson")) {
        tryCatch({
          cor_mat <- cor(t(mat), method = tolower(input$ora_row_cluster), use = "complete.obs")
          cor_mat[is.na(cor_mat)] <- 0
          row_dend <- as.dendrogram(hclust(as.dist(1 - cor_mat), method = "complete"))
        }, error = function(e) { dist_method_rows <<- "euclidean" })
      } else { dist_method_rows <- "euclidean" }
    }
    if (cluster_cols_enabled && ncol(mat) >= 2) {
      if (input$ora_col_cluster %in% c("Spearman", "Pearson")) {
        tryCatch({
          cor_mat <- cor(mat, method = tolower(input$ora_col_cluster), use = "complete.obs")
          cor_mat[is.na(cor_mat)] <- 0
          col_dend <- as.dendrogram(hclust(as.dist(1 - cor_mat), method = "complete"))
        }, error = function(e) { dist_method_cols <<- "euclidean" })
      } else { dist_method_cols <- "euclidean" }
    }
    
    # Hover text
    custom_text <- matrix("", nrow = nrow(mat), ncol = ncol(mat))
    for (i in 1:nrow(mat)) {
      for (j in 1:ncol(mat)) {
        raw_p <- 10^(-mat[i, j])
        custom_text[i, j] <- paste0("Pathway: ", full_pathway_names[i], "<br>",
                                    "Dataset: ", colnames(mat)[j], "<br>",
                                    "Model: ", col_ann[colnames(mat)[j], "Model"], "<br>",
                                    "Cell Type: ", col_ann[colnames(mat)[j], "CellType"], "<br>",
                                    "Adj.P: ", formatC(raw_p, format = "e", digits = 2))
      }
    }
    
    # Dimensions (dynamic sizing like Bulk GSEA)
    n_pathways <- nrow(mat)
    n_comparisons <- ncol(mat)
    hide_pathway_labels <- isTRUE(input$ora_hide_pathway_names) && n_pathways > 20
    row_cell_px <- 22
    col_cell_px <- 30
    left_margin <- if (hide_pathway_labels) 80 else min(500, max(250, ceiling(6.5 * max(nchar(rownames(mat)), na.rm = TRUE))))
    right_margin <- 500
    bottom_margin <- min(200, max(120, ceiling(5.5 * max(nchar(colnames(mat)), na.rm = TRUE))))
    top_margin <- 100
    show_row_dend <- isTRUE(input$ora_show_row_dend) && cluster_rows_enabled
    show_col_dend <- isTRUE(input$ora_show_col_dend) && cluster_cols_enabled
    top_dend_px <- if (show_col_dend) 56 else 0
    side_dend_px <- if (show_row_dend) 60 else 0
    model_strip_px <- 22
    plot_domain_h <- top_dend_px + model_strip_px + n_pathways * row_cell_px
    plot_domain_w <- side_dend_px + n_comparisons * col_cell_px
    hv <- if (hide_pathway_labels) 1000 else max(700, top_margin + bottom_margin + plot_domain_h)
    wv <- left_margin + max(n_comparisons * col_cell_px, 200) + right_margin
    
    # Color palette
    color_palette <- switch(input$ora_heatmaply_colors,
                            "Reds" = c("white", "#FCBBA1", "#CB181D"),
                            "Blues" = c("white", "#C6DBEF", "#08519C"),
                            "viridis" = viridis::viridis(256),
                            "plasma" = viridis::plasma(256),
                            c("white", "#FCBBA1", "#CB181D")
    )
    
    output$ora_heatmap_interactive_ui <- renderUI({
      plotlyOutput("ora_heatmap_plot", height = paste0(hv, "px"), width = paste0(wv, "px"))
    })
    
    output$ora_heatmap_plot <- renderPlotly({
      tryCatch({
        # Subplot dimensions - fixed pixel ratios (like DEG heatmap)
        # Subplot ratios based on actual rendered plot domain
        rendered_plot_domain <- hv - top_margin - bottom_margin
        colorbar_ratio <- model_strip_px / max(rendered_plot_domain, 200)
        dend_ratio <- top_dend_px / max(rendered_plot_domain, 200)
        dend_width_ratio <- min(40 / max(wv, 1000), 0.10)
        
        dynamic_subplot_heights <- if (show_col_dend) {
          c(dend_ratio, colorbar_ratio, 1 - dend_ratio - colorbar_ratio)
        } else {
          c(colorbar_ratio, 1 - colorbar_ratio)
        }
        dynamic_subplot_widths <- c(1 - dend_width_ratio, dend_width_ratio)
        
        p <- heatmaply(plot_method = "plotly", mat,
                       col_side_colors = col_side_df, col_side_palette = side_palette,
                       key.title = "-log10(padj)", custom_hovertext = custom_text,
                       colors = color_palette, limits = c(0, scale_max),
                       branches_lwd = 0.01, cellnote = NULL,
                       Rowv = if (!is.null(row_dend)) row_dend else cluster_rows_enabled,
                       Colv = if (!is.null(col_dend)) col_dend else cluster_cols_enabled,
                       cluster_rows = cluster_rows_enabled, cluster_cols = cluster_cols_enabled,
                       dist_method = list(rows = dist_method_rows, cols = dist_method_cols),
                       hclust_method = "complete",
                       show_dendrogram = c(show_row_dend, show_col_dend),
                       dendrogram_line_width = 0.5,
                       subplot_widths = if (show_row_dend) dynamic_subplot_widths else NULL,
                       subplot_heights = dynamic_subplot_heights,
                       main = "", xlab = "", ylab = "",
                       fontsize_row = if (hide_pathway_labels) 0 else 13, fontsize_col = 13,
                       margins = c(60, 100, 100, 100),
                       showticklabels = c(TRUE, !hide_pathway_labels),
                       row_text_angle = 0, column_text_angle = 45,
                       na_color = "white")
        
        # Hide dendrogram axes artifacts
        if (!show_row_dend || !show_col_dend) {
          hide_ax <- list(showticklabels = FALSE, showgrid = FALSE, zeroline = FALSE, showline = FALSE)
          for (nm in grep("^[xy]axis", names(p$x$layout), value = TRUE)) {
            ax <- p$x$layout[[nm]]
            if (!is.null(ax$ticktext)) next
            p$x$layout[[nm]] <- modifyList(ax, hide_ax)
          }
        }
        
        # Layout
        p <- p %>% layout(
          font = unified_font,
          height = hv, width = max(wv, 1000),
          margin = list(t = 180, r = right_margin),
          title = list(
            text = paste("Interactive Over-Representation Analysis Heatmap",
                         paste0("(-log10(Adj.P) Scale: 0 to ", scale_max, ")"),
                         "<br><sub>",
                         "<br>Database: ", ora_database, " | Direction: ", ora_direction,
                         if (hide_pathway_labels) " | Pathway names hidden (>20)" else "",
                         "<br>Pathway clustering: ", input$ora_row_cluster,
                         " | Dataset clustering: ", input$ora_col_cluster,
                         " | ", paste(c(if (show_row_dend) "Pathway dendrograms shown" else NULL, if (show_col_dend) "Dataset dendrograms shown" else NULL), collapse = " | "), if (!show_row_dend && !show_col_dend) " | Dendrograms hidden" else "",
                         "</sub>"),
            font = list(size = 16, family = unified_font$family))
        ) %>% config(displayModeBar = TRUE,
                     modeBarButtonsToRemove = c("pan2d", "select2d", "lasso2d", "autoScale2d"))
        
        # Colorbar: main heatmap only, positioned at top
        ora_scalebar_len <- 100
        ora_scalebar_top_px <- 120
        ora_scalebar_y <- 1 - ora_scalebar_top_px / hv
        p <- p %>% plotly::layout(
          coloraxis = list(colorbar = list(
            title = list(text = ""),
            thicknessmode = "pixels", thickness = 20,
            lenmode = "pixels", len = ora_scalebar_len,
            y = ora_scalebar_y, yanchor = "top"))
        )
        # Use dimension matching to identify main heatmap trace
        ora_expected_dim <- dim(mat)
        ora_main_idx <- which(vapply(p$x$data, function(tr) {
          if (!isTRUE(tr$type == "heatmap") || is.null(tr$z)) return(FALSE)
          identical(dim(as.matrix(tr$z)), ora_expected_dim)
        }, logical(1)))
        if (length(ora_main_idx) == 0) {
          ora_sizes <- vapply(p$x$data, function(tr) {
            if (!isTRUE(tr$type == "heatmap") || is.null(tr$z)) return(0)
            prod(dim(as.matrix(tr$z)))
          }, numeric(1))
          ora_main_idx <- which.max(ora_sizes)
        }
        ora_main_idx <- ora_main_idx[1]
        for (idx in seq_along(p$x$data)) {
          tr <- p$x$data[[idx]]
          if (isTRUE(tr$type == "heatmap")) {
            if (idx == ora_main_idx) {
              p$x$data[[idx]]$showscale <- TRUE
              p$x$data[[idx]]$colorbar <- list(
                thicknessmode = "pixels", thickness = 20,
                lenmode = "pixels", len = ora_scalebar_len,
                title = list(text = ""),
                x = 1.03, xanchor = "left",
                y = ora_scalebar_y, yanchor = "top")
            } else {
              p$x$data[[idx]]$showscale <- FALSE
            }
          }
        }
        
        # Legend annotations - fixed position (same as Bulk)
        total_h <- hv; total_w <- max(wv, 1000)
        legend_plot_w_px <- max(320, total_w - 200)
        legend_step_px <- if(length(legend_levels) > 8) 25 else 35
        legend_step_y <- legend_step_px / total_h
        # Center legend vertically with scale bar
        ora_scalebar_mid_y <- ora_scalebar_y - (ora_scalebar_len / 2) / total_h
        legend_start_y <- ora_scalebar_y
        plot_w_px <- max(n_comparisons * col_cell_px, 200)
        x_square <- 1.032 + 100 / max(plot_w_px, 100)
        x_text <- 1.032 + 120 / max(plot_w_px, 100)
        
        ora_legend_font <- if(length(legend_levels) > 8) 10 else 12
        legend_top_y <- ora_scalebar_y + 35 / total_h
        model_ann <- list(
          list(x = 1.03, y = legend_top_y,
               text = "<b>-log10(Adj.P)</b>", showarrow = FALSE, xref = "paper", yref = "paper",
               xanchor = "left", yanchor = "top", font = list(size = ora_legend_font)),
          list(x = x_square, y = legend_top_y,
               text = paste0("<b>", legend_title, "</b>"), showarrow = FALSE,
               xref = "paper", yref = "paper", xanchor = "left", yanchor = "top",
               font = list(size = ora_legend_font)))
        for (i in seq_along(legend_levels)) {
          y_pos <- legend_top_y - i * legend_step_y
          model_ann[[length(model_ann) + 1]] <- list(x = x_square, y = y_pos,
                                                     text = paste0("<span style='color:", legend_palette[legend_levels[i]], ";font-size:14px'>\u25A0</span>"),
                                                     showarrow = FALSE, xref = "paper", yref = "paper",
                                                     xanchor = "left", yanchor = "top", font = list(size = ora_legend_font))
          model_ann[[length(model_ann) + 1]] <- list(x = x_text, y = y_pos,
                                                     text = legend_levels[i],
                                                     showarrow = FALSE, xref = "paper", yref = "paper",
                                                     xanchor = "left", yanchor = "top", font = list(size = ora_legend_font))
        }
        p <- p %>% layout(annotations = model_ann)
        
        # Star annotations for significant cells (Adj.P < 0.05)
        # heatmaply puts the main heatmap on its own axes (e.g. y3) and reorders
        # rows/cols by clustering. The real labels live in layout ticktext, mapped
        # to integer positions in tickvals. We map label -> position to place stars.
        {
          main_tr <- p$x$data[[ora_main_idx]]
          star_xref <- if (is.null(main_tr$xaxis) || length(main_tr$xaxis) == 0) "x" else main_tr$xaxis
          star_yref <- if (is.null(main_tr$yaxis) || length(main_tr$yaxis) == 0) "y" else main_tr$yaxis
          
          # Convert trace axis id (e.g. "x", "y3") to layout key (e.g. "xaxis", "yaxis3")
          x_layout_key <- sub("^x", "xaxis", star_xref)
          y_layout_key <- sub("^y", "yaxis", star_yref)
          x_ax <- p$x$layout[[x_layout_key]]
          y_ax <- p$x$layout[[y_layout_key]]
          
          # label -> position maps from ticktext/tickvals
          x_labels <- as.character(unlist(x_ax$ticktext, use.names = FALSE))
          x_vals   <- as.numeric(unlist(x_ax$tickvals, use.names = FALSE))
          y_labels <- as.character(unlist(y_ax$ticktext, use.names = FALSE))
          y_vals   <- as.numeric(unlist(y_ax$tickvals, use.names = FALSE))
          
          sig_threshold <- -log10(0.05)  # 1.301
          star_size <- if (n_pathways <= 10) 14 else if (n_pathways <= 30) 11 else 8
          star_ann <- list()
          
          if (length(x_labels) > 0 && length(y_labels) > 0 &&
              length(x_labels) == length(x_vals) && length(y_labels) == length(y_vals)) {
            for (ri in seq_along(y_labels)) {
              rn <- y_labels[ri]
              if (!(rn %in% rownames(mat))) next
              for (ci in seq_along(x_labels)) {
                cn <- x_labels[ci]
                if (!(cn %in% colnames(mat))) next
                v <- mat[rn, cn]
                if (!is.na(v) && v >= sig_threshold) {
                  star_ann[[length(star_ann) + 1L]] <- list(
                    x = x_vals[ci], y = y_vals[ri],
                    text = "<b>*</b>", showarrow = FALSE,
                    xref = star_xref, yref = star_yref,
                    xanchor = "center", yanchor = "middle",
                    font = list(size = star_size, color = "white")
                  )
                }
              }
            }
          }
          
          if (length(star_ann) > 0) {
            existing_anns <- p$x$layout$annotations
            if (is.null(existing_anns)) existing_anns <- list()
            p$x$layout$annotations <- c(existing_anns, star_ann)
          }
        }
        
        # Disable hover on non-heatmap traces
        for (i in seq_along(p$x$data)) {
          if (p$x$data[[i]]$type != "heatmap") p$x$data[[i]]$hoverinfo <- "none"
        }
        
        p
      }, error = function(e) {
        plotly_empty() %>% layout(title = paste("Heatmap error:", e$message))
      })
    })
    showNotification("Over-Representation Analysis Heatmap generated!")
  })
}

tryCatch({
  shinyApp(ui = ui, server = server)
}, error = function(e) {
  cat("Failed to start Shiny application:\n")
  cat("Error:", e$message, "\n")
  cat("\nPlease check:\n")
  cat("1. All required packages are installed\n")
  cat("2. Data files exist in the expected directories:\n")
  cat("   - Data/Metatable.xlsx\n")
  cat("   - Data/seurat_objects/*.rds\n")
  cat("   - Data/GSE_DEG_DATA/*.csv\n")
  cat("3. Working directory is set correctly\n")
  stop(e)
})
