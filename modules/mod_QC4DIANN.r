## QC4DIANN Shiny Module — QC4DIANN_v1.1.0 module for proteOmni

# ── Sidebar UI (moved to dashboard sidebar via switch in proteOmni.R) ──
QC4DIANN_sidebar_ui <- function(id) {
  ns <- NS(id)
  tagList(
    tags$div(class = "sidebar-section-label", "Data Input"),
    tags$div(
      style = "padding:0 16px;",
      fileInput(
        ns("report"),
        "Parquet Report",
        accept = ".parquet",
        placeholder = "report.parquet"
      ),
      fileInput(
        ns("fasta_file"),
        "Protein FASTA (optional)",
        accept = c(".fasta", ".fa", ".faa"),
        placeholder = "proteome.fasta"
      ),
      numericInput(
        ns("missed_cleavages"),
        "Max Missed Cleavages (FASTA digest)",
        value = 1,
        min = 0,
        max = 3,
        step = 1
      )
    ),
    tags$hr(style = "border-color:#2d3741;margin:4px 0;"),
    tags$div(class = "sidebar-section-label", "Protein Matrix Options"),
    tags$div(
      style = "padding:0 16px;",
      selectInput(
        ns("id_header"),
        "Protein Matrix ID Column",
        choices = c(
          "Protein.Ids" = "Protein.Ids",
          "Protein.Names" = "Protein.Names",
          "Genes" = "Genes"
        ),
        selected = "Protein.Ids"
      )
    ),
    tags$hr(style = "border-color:#2d3741;margin:4px 0;"),
    tags$div(class = "sidebar-section-label", "QuantUMS Filters"),
    tags$div(
      style = "padding:0 16px;",
      sliderInput(
        ns("PG.MaxLFQ.Quality"),
        "PG MaxLFQ Quality",
        min = 0,
        max = 1,
        value = 0.75,
        step = 0.05
      ),
      sliderInput(
        ns("Empirical.Quality"),
        "Empirical Quality",
        min = 0,
        max = 1,
        value = 0,
        step = 0.05
      )
    ),
    tags$hr(style = "border-color:#2d3741;margin:4px 0;"),
    tags$div(class = "sidebar-section-label", "Interactive Viewer"),
    tags$div(
      style = "padding:0 16px;",
      selectInput(ns("xcol"), "X Sample", choices = NULL),
      selectInput(ns("ycol"), "Y Sample", choices = NULL),
      numericInput(
        ns("efa_factors"),
        "EFA Latent Factors",
        value = 6,
        min = 1,
        max = 20,
        step = 1
      )
    ),
    tags$hr(style = "border-color:#2d3741;margin:4px 0;"),
    tags$div(class = "sidebar-section-label", "Downloads"),
    tags$div(
      style = "padding:0 16px;",
      downloadButton(
        ns("download_matrix"),
        tagList(icon("download"), " Filtered Protein Matrix"),
        class = "dl-btn",
        style = "width:90%;margin-bottom:8px;"
      )
    ),
    tags$hr(style = "border-color:#2d3741;margin:4px 0;"),
    tags$div(class = "sidebar-section-label", "Modification Diagnostic"),
    tags$div(
      style = "padding:0 16px;",
      sliderInput(
        ns("rt_tolerance"),
        "ΔRT artifact threshold (min)",
        min = 0,
        max = 5,
        value = 0.5,
        step = 0.1
      ),
      numericInput(
        ns("n_peptides_plot"),
        "Peptides to plot (top N)",
        value = 30,
        min = 5,
        max = 500,
        step = 5
      ),
      downloadButton(
        ns("download_mod_diag_plot"),
        tagList(icon("download"), " Download Plot (.png)"),
        class = "dl-btn",
        style = "width:90%;margin-top:8px;"
      )
    )
  )
}

# ── Body UI (2-column layout) ───────────────────────────────────────────────
QC4DIANN_ui <- function(id) {
  ns <- NS(id)
  WIDE_HEIGHT <- "700px"

  tagList(
    fluidRow(infoBoxOutput(ns("info_box1"), width = 12)),
    tabsetPanel(
      id = ns("tabs"),
      type = "tabs",

      # ── TAB 1: QC Filters & Distributions (2-column) ──
      tabPanel(
        "QC Filters & Distributions",
        fluidRow(
          column(
            12,
            box(
              title = "QC Plot Controls",
              status = "primary",
              solidHeader = TRUE,
              width = NULL,
              collapsible = TRUE,
              selectInput(
                ns("qc_plot_select"),
                "Select Graphic",
                choices = c(
                  "Reconstruction of XIC" = "plot1",
                  "Density of Ions (m/z vs RT)" = "plot2",
                  "Retention Time Prediction Error" = "plot3",
                  "Charge State Distribution" = "plot4",
                  "Peptide Length Distribution" = "plot5",
                  "Peptides per Sample" = "plot6",
                  "Proteins per Sample" = "plot7",
                  "Cysteine Counts in Peptides" = "plot15",
                  "Sparsity Profile (Missing Values %)" = "plot8",
                  "Missing Values vs Median Abundance" = "plot9",
                  "Abundance Before and After MAD Normalization" = "plot10",
                  "Missed Cleavage Sites" = "plot11",
                  "MS1 Profile Correlation" = "plot12",
                  "QuantUMS Score Distributions" = "plot13",
                  "Gene Quantity Distribution" = "plot14"
                )
              ),
              actionButton(
                ns("run_qc_plot"),
                "Plot Selected Graphic",
                icon = icon("chart-bar"),
                class = "btn-primary",
                style = "margin-right:8px;margin-bottom:8px;"
              ),
              downloadButton(
                ns("download_qc_plot"),
                tagList(icon("download"), " Download (.png)"),
                class = "dl-btn",
                style = "margin-bottom:8px;"
              )
            )
          ),
          column(
            12,
            box(
              title = "Dynamic QC Plot View",
              status = "primary",
              solidHeader = TRUE,
              width = NULL,
              div(
                class = "plot-wrap",
                tags$div(
                  class = "spinner-overlay",
                  id = ns("sp_qc_main"),
                  icon("spinner", class = "fa-spin")
                ),
                uiOutput(ns("dynamic_qc_plot_ui"))
              )
            )
          )
        )
      ),

      # ── TAB 2: Interactive Viewer ──
      tabPanel(
        "Interactive Viewer",
        fluidRow(column(
          12,
          downloadButton(
            ns("download_all_viewer_plots"),
            tagList(icon("file-zipper"), " Download All Plots (.zip)"),
            class = "dl-btn",
            style = "margin-bottom:12px;"
          )
        )),
        fluidRow(
          box(
            title = "Sample Correlation — Non-normalized log₂(Intensity)",
            status = "primary",
            solidHeader = TRUE,
            width = 7,
            plotlyOutput(ns("Corr"), height = WIDE_HEIGHT)
          ),
          tabBox(
            title = "Similarity Metrics",
            side = "right",
            width = 5,
            tabPanel(
              "Cosine Similarity",
              plotOutput(ns("cosine_similarity"), height = "630px")
            ),
            tabPanel(
              "Euclidean Distance",
              plotOutput(ns("euclidean_distance"), height = "630px")
            ),
            tabPanel(
              "Jaccard Similarity",
              plotOutput(ns("jaccard_similarity"), height = "630px")
            )
          )
        ),
        fluidRow(
          box(
            title = "Principal Component Analysis (PCA)",
            status = "primary",
            solidHeader = TRUE,
            width = 12,
            collapsible = TRUE,
            div(
              class = "plot-wrap",
              tags$div(
                class = "spinner-overlay",
                id = ns("sp_pca"),
                icon("spinner", class = "fa-spin")
              ),
              plotOutput(ns("PCA"), height = WIDE_HEIGHT)
            )
          ),
          box(
            title = "Sample Correlation Matrix",
            status = "primary",
            solidHeader = TRUE,
            width = 12,
            collapsible = TRUE,
            div(
              class = "plot-wrap",
              tags$div(
                class = "spinner-overlay",
                id = ns("sp_hm"),
                icon("spinner", class = "fa-spin")
              ),
              plotOutput(ns("plot_ggpairs"), height = WIDE_HEIGHT)
            )
          ),
          box(
            title = "Exploratory Factor Analysis (EFA)",
            status = "primary",
            solidHeader = TRUE,
            width = 12,
            collapsible = TRUE,
            div(
              class = "plot-wrap",
              tags$div(
                class = "spinner-overlay",
                id = ns("spefa"),
                icon("spinner", class = "fa-spin")
              ),
              plotOutput(ns("plot_efa"), height = WIDE_HEIGHT)
            )
          )
        )
      ),

      # ── TAB 3: Peptide Mapping ──
      tabPanel(
        "Peptide Mapping",
        fluidRow(uiOutput(ns("pep_map_banner"))),
        fluidRow(column(
          12,
          downloadButton(
            ns("download_all_peptide_plots"),
            tagList(icon("file-zipper"), " Download All Plots (.zip)"),
            class = "dl-btn",
            style = "margin-bottom:12px;"
          )
        )),
        fluidRow(box(
          title = "Protein Sequence View",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          fluidRow(
            column(
              3,
              selectizeInput(
                ns("selected_protein"),
                "Select Protein:",
                choices = NULL
              )
            ),
            column(
              3,
              selectInput(
                ns("selected_sample_psv"),
                "Select Sample:",
                choices = NULL
              )
            ),
            column(
              3,
              numericInput(
                ns("aa_per_line"),
                "AAs per line:",
                value = 50,
                min = 10,
                max = 200
              )
            ),
            column(
              3,
              checkboxInput(
                ns("show_sequence"),
                "Show Sequence Letters",
                value = TRUE
              )
            )
          ),
          uiOutput(ns("protein_coverage_plot_ui")),
          Protein3D_ui(ns("prot3d"), embedded = TRUE)
        )),
        fluidRow(box(
          title = "Amino Acid Frequencies (Expected vs Identified)",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_aa"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("plot_aa_freq_ui"))
          )
        )),
        fluidRow(box(
          title = "Proteotypic vs Shared Peptides — Counts",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_pc"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("plot_pep_type_count_ui"))
          )
        )),
        fluidRow(box(
          title = "Proteotypic vs Shared Peptides — Proportions",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_pp"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("plot_pep_type_prop_ui"))
          )
        )),
        fluidRow(box(
          title = "Peptide Mapping Summary Table",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          DTOutput(ns("peptide_table"))
        ))
      ),

      # ── TAB 4: Protease Specificity ──
      tabPanel(
        "Protease Specificity",
        fluidRow(uiOutput(ns("prot_spec_banner"))),
        fluidRow(column(
          12,
          downloadButton(
            ns("download_all_protease_plots"),
            tagList(icon("file-zipper"), " Download All Plots (.zip)"),
            class = "dl-btn",
            style = "margin-bottom:12px;"
          )
        )),
        fluidRow(box(
          title = "Schechter-Berger Sequence Logo (P4–P4') — All Runs Combined",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          plotOutput(ns("seqlogo_all"), height = "420px")
        )),
        fluidRow(box(
          title = "Schechter-Berger Sequence Logo — Per Run",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          uiOutput(ns("seqlogo_perrun_ui"))
        ))
      ),

      # ── TAB: Modification Diagnostic ──────────────────────────────────────
      tabPanel(
        "Modification Diagnostic",
        fluidRow(column(
          12,
          downloadButton(
            ns("download_all_mod_diag_plots"),
            tagList(icon("file-zipper"), " Download All Plots (.zip)"),
            class = "dl-btn",
            style = "margin-bottom:12px;"
          )
        )),
        fluidRow(
          box(
            title = "RT Shift Profile — Modified vs Unmodified Peptides",
            status = "primary",
            solidHeader = TRUE,
            width = 12,
            div(
              class = "plot-wrap",
              tags$div(
                class = "spinner-overlay",
                id = ns("sp_moddiag"),
                icon("spinner", class = "fa-spin")
              ),
              uiOutput(ns("mod_diag_plot_ui"))
            )
          )
        ),
        fluidRow(
          box(
            title = "Modification Diagnostic Table",
            status = "primary",
            solidHeader = TRUE,
            width = 12,
            collapsible = TRUE,
            DT::dataTableOutput(ns("mod_diag_table"))
          )
        )
      ),

      # ── TAB: iBAQ ─────────────────────────────────────────────────────────
      tabPanel(
        "iBAQ",
        fluidRow(uiOutput(ns("ibaq_banner"))),
        fluidRow(box(
          title = "iBAQ Controls",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          fluidRow(
            column(
              3,
              selectInput(
                ns("ibaq_intensity_col"),
                "Precursor intensity",
                choices = c("Precursor.Normalised", "Precursor.Quantity")
              )
            ),
            column(
              2,
              numericInput(
                ns("ibaq_min_len"),
                "Min peptide length",
                value = 6,
                min = 1,
                max = 100,
                step = 1
              )
            ),
            column(
              2,
              numericInput(
                ns("ibaq_max_len"),
                "Max peptide length",
                value = 30,
                min = 1,
                max = 100,
                step = 1
              )
            ),
            column(
              2,
              numericInput(
                ns("ibaq_missed_cleavages"),
                "Missed cleavages",
                value = 0,
                min = 0,
                max = 3,
                step = 1
              )
            ),
            column(
              3,
              numericInput(
                ns("ibaq_top_n"),
                "Top N proteins (bar chart)",
                value = 20,
                min = 1,
                max = 100,
                step = 1
              )
            )
          ),
          fluidRow(
            column(
              3,
              numericInput(
                ns("ibaq_rank_labels"),
                "Labels per facet (ranked abundance)",
                value = 5,
                min = 0,
                max = 50,
                step = 1
              )
            ),
            column(
              3,
              style = "margin-top:25px;",
              checkboxInput(
                ns("ibaq_proteotypic"),
                "Proteotypic precursors only",
                value = TRUE
              )
            ),
            column(
              3,
              style = "margin-top:25px;",
              checkboxInput(
                ns("ibaq_log2"),
                "log₂(iBAQ + 1) in table / export",
                value = TRUE
              )
            )
          ),
          actionButton(
            ns("run_ibaq"),
            "Compute iBAQ",
            icon = icon("calculator"),
            class = "btn-primary",
            style = "margin-right:8px;margin-bottom:8px;"
          ),
          downloadButton(
            ns("download_ibaq_table"),
            tagList(icon("download"), " iBAQ Matrix (.tsv)"),
            class = "dl-btn",
            style = "margin-right:8px;margin-bottom:8px;"
          ),
          downloadButton(
            ns("download_all_ibaq_plots"),
            tagList(icon("file-zipper"), " Download All Plots (.zip)"),
            class = "dl-btn",
            style = "margin-bottom:8px;"
          ),
          uiOutput(ns("ibaq_summary"))
        )),
        fluidRow(box(
          title = "Plot aesthetics",
          status = "info",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          collapsed = FALSE,
          fluidRow(
            column(
              4,
              numericInput(
                ns("ibaq_facet_ncol"),
                "Facet columns",
                value = 4,
                min = 1,
                max = 12,
                step = 1,
                width = "100%"
              )
            ),
            column(
              4,
              numericInput(
                ns("ibaq_font_size"),
                "Font size",
                value = 13,
                min = 8,
                max = 28,
                step = 1,
                width = "100%"
              )
            ),
            column(
              4,
              selectInput(
                ns("ibaq_theme"),
                "Theme",
                choices = c(
                  "Black & White (theme_bw)" = "bw",
                  "Classic (theme_classic)" = "classic",
                  "Minimal (theme_minimal)" = "minimal",
                  "Light (theme_light)" = "light",
                  "Linedraw (theme_linedraw)" = "linedraw",
                  "Grey (theme_grey)" = "grey"
                ),
                selected = "bw",
                width = "100%"
              )
            )
          )
        )),
        fluidRow(box(
          title = "iBAQ Distribution per Sample",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          plotOutput(ns("ibaq_dist_plot"), height = "500px")
        )),
        fluidRow(box(
          title = "Dynamic Range — Ranked Protein Abundance",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          uiOutput(ns("ibaq_rank_plot_ui"))
        )),
        fluidRow(box(
          title = "Most Abundant Proteins — Relative iBAQ",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          uiOutput(ns("ibaq_top_plot_ui"))
        )),
        fluidRow(box(
          title = "iBAQ Table",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          DT::dataTableOutput(ns("ibaq_table"))
        ))
      )
    )
  )
}


# ── Server ──────────────────────────────────────────────────────────────────
QC4DIANN_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    # ── Namespace + helpers declared FIRST ──
    ns <- session$ns

    show_spinner <- function(sid) shinyjs::show(id = sid)
    hide_spinner <- function(sid) shinyjs::hide(id = sid)

    pal <- c(
      proteotypic = "#2D6A4F",
      shared = "#E76F51",
      not_in = "#ADB5BD",
      blue1 = "#1B4965",
      blue2 = "#5FA8D3",
      red1 = "#E76F51",
      green1 = "#2D6A4F"
    )

    # ── Shared helper: save a plot-like object (ggplot / ggmatrix / grob) ──
    # ── Adaptive theme & export sizing helpers ──────────────────────────────
    make_heatmap_theme <- function(n) {
      axis_sz <- if (n <= 20) 12 else if (n <= 50) 9 else 7.5
      theme(
        text = element_text(size = 12),
        axis.text.x = element_text(
          size = axis_sz,
          angle = 90,
          hjust = 1,
          vjust = 0.5
        ),
        axis.text.y = element_text(size = axis_sz, hjust = 1),
        legend.position = "bottom",
        legend.key.width = unit(2.5, "cm")
      )
    }

    # Adjust ggplot text sizes for exported canvases without clobbering angles
    apply_export_theme <- function(obj, n = 1L, kind = "standard") {
      if (!inherits(obj, "ggplot")) {
        return(obj)
      }
      if (kind == "facet") {
        txt_sz <- if (n <= 16) 10 else if (n <= 49) 8.5 else 7.5
        strip_sz <- if (n <= 16) 10 else if (n <= 49) 8.5 else 7
        obj +
          theme(
            axis.text = element_text(size = txt_sz),
            strip.text = element_text(size = strip_sz),
            axis.title = element_text(size = 11),
            legend.text = element_text(size = 10)
          )
      } else if (kind == "hbar") {
        y_sz <- if (n <= 25) 10 else if (n <= 60) 8.5 else 7.5
        obj +
          theme(
            axis.text.y = element_text(size = y_sz),
            axis.text.x = element_text(size = 10),
            axis.title = element_text(size = 11)
          )
      } else if (kind == "vbar") {
        x_sz <- if (n <= 25) 10 else if (n <= 60) 8.5 else 7.5
        obj +
          theme(
            axis.text.x = element_text(size = x_sz),
            axis.text.y = element_text(size = 10),
            axis.title = element_text(size = 11)
          )
      } else {
        obj
      }
    }

    # Memory-safe export: preserves physical inches (limitsize = FALSE) and
    # keeps 300 dpi unless pixel bounds would risk Cairo/RAM failure.
    save_plot_obj <- function(
      fp,
      obj,
      w,
      h,
      base_dpi = 300L,
      n = 1L,
      kind = "standard"
    ) {
      if (is.null(obj)) {
        return(FALSE)
      }
      MAX_DIM_PX <- 16000
      MAX_TOTAL_PX <- 1.5e8

      eff_dpi <- base_dpi
      if (max(w, h) * eff_dpi > MAX_DIM_PX) {
        eff_dpi <- floor(MAX_DIM_PX / max(w, h))
      }
      if ((w * eff_dpi) * (h * eff_dpi) > MAX_TOTAL_PX) {
        eff_dpi <- floor(sqrt(MAX_TOTAL_PX / (w * h)))
      }
      eff_dpi <- max(96L, as.integer(eff_dpi))

      if (inherits(obj, "Heatmap") || inherits(obj, "HeatmapList")) {
        png(fp, width = w, height = h, units = "in", res = eff_dpi)
        on.exit(dev.off(), add = TRUE)
        ComplexHeatmap::draw(obj)
      } else {
        obj_out <- apply_export_theme(obj, n = n, kind = kind)
        ggsave(
          fp,
          obj_out,
          width = w,
          height = h,
          dpi = eff_dpi,
          bg = "white",
          device = "png",
          limitsize = FALSE
        )
      }
      TRUE
    }

    # Dynamic physical dimensions (inches) for Tab 1 QC plots (plot1–plot15)
    calc_qc_plot_dims <- function(plot_id, n_runs, n_mat, max_lbl = 15L) {
      n_runs <- max(1L, as.integer(n_runs))
      n_mat <- max(1L, as.integer(n_mat))
      max_lbl <- max(8L, as.integer(max_lbl))

      if (
        plot_id %in%
          c(
            "plot1",
            "plot2",
            "plot3",
            "plot4",
            "plot5",
            "plot12",
            "plot13",
            "plot14",
            "plot15"
          )
      ) {
        ncols <- ceiling(sqrt(n_runs))
        nrows <- ceiling(n_runs / ncols)
        list(
          w = max(11, ncols * 3.2 + 1.5),
          h = max(8, nrows * 2.4 + 1.8),
          n = n_runs,
          kind = "facet"
        )
      } else if (plot_id %in% c("plot6", "plot7", "plot11")) {
        list(
          w = max(11, min(20, 8.5 + max_lbl * 0.08)),
          h = max(8, n_runs * 0.26 + 2.0),
          n = n_runs,
          kind = "hbar"
        )
      } else if (plot_id == "plot8") {
        list(
          w = max(11, n_mat * 0.28 + 2.5),
          h = max(8, min(14, 6.0 + max_lbl * 0.07)),
          n = n_mat,
          kind = "vbar"
        )
      } else if (plot_id == "plot10") {
        if (n_mat > 20L) {
          list(
            w = max(11, n_mat * 0.28 + 2.5),
            h = max(10, min(18, 9.0 + max_lbl * 0.07)),
            n = n_mat,
            kind = "vbar"
          )
        } else {
          list(
            w = max(12, n_mat * 0.50 + 2.5),
            h = max(8, min(14, 6.0 + max_lbl * 0.07)),
            n = n_mat,
            kind = "vbar"
          )
        }
      } else {
        # plot9 (2-facet scatter)
        list(w = 12, h = 7, n = n_mat, kind = "standard")
      }
    }

    # ── Dynamic-height helper for Run-faceted plots ─────────────────────────
    qc_plot_h <- reactive({
      d <- data()
      req(d, "Run" %in% names(d))
      n <- length(unique(d$Run))

      grid_rows <- ceiling(sqrt(n))
      max(500L, grid_rows * 180L)
    })

    make_qc_plot_ui <- function(plot_id) {
      renderUI({
        req(data())
        plotOutput(ns(plot_id), height = paste0(qc_plot_h(), "px"))
      })
    }

    output$dynamic_qc_plot_ui <- renderUI({
      req(data())
      plotOutput(ns("dynamic_qc_plot_out"), height = paste0(qc_plot_h(), "px"))
    })

    output$plot_aa_freq_ui <- make_qc_plot_ui("plot_aa_freq")
    output$plot_pep_type_count_ui <- make_qc_plot_ui("plot_pep_type_count")
    output$plot_pep_type_prop_ui <- make_qc_plot_ui("plot_pep_type_prop")

    # ════════════════════════════════════════════════════════════════════════
    # A. DATA REACTIVES
    # ════════════════════════════════════════════════════════════════════════
    data <- reactive({
      req(input$report)
      data_parquet <- arrow::read_parquet(input$report$datapath)

      # Empirical.Quality is only present in newer DIA-NN versions;
      # create it as 0 if absent so downstream code works uniformly
      if (!"Empirical.Quality" %in% names(data_parquet)) {
        data_parquet$Empirical.Quality <- 0
      }

      data_parquet %>%
        dplyr::filter(
          Lib.PG.Q.Value <= 0.01,
          Lib.Q.Value <= 0.01,
          PG.Q.Value <= 0.01,
          PG.MaxLFQ.Quality >=
            ifelse(
              is.null(input$PG.MaxLFQ.Quality),
              0,
              input$PG.MaxLFQ.Quality
            ),
          Empirical.Quality >=
            ifelse(
              is.null(input$Empirical.Quality),
              0,
              input$Empirical.Quality
            )
        ) %>%
        dplyr::mutate(
          File.Name = Run,
          peptide_length = nchar(Stripped.Sequence)
        )
    })

    proteins <- reactive({
      req(data())
      data() %>%
        dplyr::group_by(Run) %>%
        dplyr::summarise(n_proteins = n_distinct(Protein.Ids))
    })

    peptides_per_run <- reactive({
      req(data())
      data() %>%
        dplyr::group_by(Run) %>%
        dplyr::summarise(n_peptides = n_distinct(Stripped.Sequence))
    })

    unique_genes <- reactive({
      req(data())
      id_header <- if (is.null(input$id_header)) {
        "Protein.Ids"
      } else {
        input$id_header
      }
      req(id_header %in% names(data()))
      extract_diann_matrix(
        as.data.frame(data()),
        id.header = id_header,
        quantity.header = "Genes.MaxLFQ.Unique",
        proteotypic.only = FALSE,
        pg.q = 0.01
      )
    })

    observe({
      req(unique_genes())
      cn <- colnames(unique_genes())
      updateSelectInput(session, "xcol", choices = cn)
      updateSelectInput(session, "ycol", choices = cn)
    })

    combined_data <- reactive({
      req(unique_genes())
      raw <- unique_genes() %>%
        log2() %>%
        as.data.frame(check.names = FALSE) %>%
        tidyr::gather("Sample", "Intensity") %>%
        dplyr::mutate(norm = "Raw matrix")
      mad <- unique_genes() %>%
        log2() %>%
        limma::normalizeBetweenArrays(method = "scale") %>%
        as.data.frame(check.names = FALSE) %>%
        tidyr::gather("Sample", "Intensity") %>%
        dplyr::mutate(norm = "MAD normalised")
      dplyr::bind_rows(raw, mad) %>%
        dplyr::mutate(
          norm = factor(norm, levels = c("Raw matrix", "MAD normalised"))
        )
    })

    QuantUMS_scores <- reactive({
      req(input$report)
      df <- arrow::read_parquet(input$report$datapath) %>%
        dplyr::filter(
          Lib.PG.Q.Value <= 0.01,
          Lib.Q.Value <= 0.01,
          PG.Q.Value <= 0.01,
          !stringr::str_detect(Protein.Ids, "cRAP")
        )

      if (!"Empirical.Quality" %in% names(df)) {
        df$Empirical.Quality <- 0
      }
      df %>%
        dplyr::select(
          Run,
          Precursor.Id,
          PG.MaxLFQ.Quality,
          Empirical.Quality,
          Quantity.Quality
        ) %>%
        tidyr::pivot_longer(
          -c(Run, Precursor.Id),
          names_to = "Filter",
          values_to = "Score"
        )
    })

    gene_quantity <- reactive({
      req(data())
      data() %>%
        dplyr::select(Run, PG.MaxLFQ, Genes.MaxLFQ, Genes.MaxLFQ.Unique) %>%
        tidyr::pivot_longer(
          -Run,
          names_to = "protein_metrics",
          values_to = "quantity"
        )
    })

    missing_vs_mean <- reactive({
      req(unique_genes())
      base_df <- function(mat, label) {
        mat %>%
          log2() %>%
          as.data.frame(check.names = FALSE) %>%
          tidyr::gather("Sample", "Intensity") %>%
          dplyr::mutate(missing = is.na(Intensity)) %>%
          dplyr::group_by(Sample) %>%
          dplyr::summarise(
            missing = mean(missing) * 100,
            median_intensity = median(Intensity, na.rm = TRUE)
          ) %>%
          dplyr::mutate(norm = label)
      }
      dplyr::bind_rows(
        base_df(unique_genes(), "Non normalised"),
        base_df(
          limma::normalizeBetweenArrays(log2(unique_genes()), method = "scale"),
          "MAD normalised"
        )
      ) %>%
        dplyr::mutate(
          norm = factor(norm, levels = c("Non normalised", "MAD normalised"))
        )
    })

    MS_corr <- reactive({
      req(input$report)
      data_parquet <- arrow::read_parquet(input$report$datapath)

      if (!"Empirical.Quality" %in% names(data_parquet)) {
        data_parquet$Empirical.Quality <- 0
      }

      data_parquet %>%
        dplyr::filter(
          Lib.PG.Q.Value <= 0.01,
          Lib.Q.Value <= 0.01,
          PG.Q.Value <= 0.01
        ) %>%
        dplyr::mutate(File.Name = Run)
    })

    pca_data <- reactive({
      req(unique_genes())
      mat <- unique_genes() %>% log2() %>% na.omit()
      req(nrow(mat) >= 2, ncol(mat) >= 2)
      pca_res <- prcomp(t(mat), scale. = TRUE)
      scores <- as.data.frame(pca_res$x)
      scores$Sample <- rownames(scores)
      ve <- summary(pca_res)$importance[2, ] * 100
      n_samp <- nrow(scores)
      lbl_sz <- if (n_samp > 60) 2.5 else if (n_samp > 25) 3.2 else 4
      ggplot(scores, aes(x = PC1, y = PC2, colour = Sample)) +
        geom_point(size = if (n_samp > 60) 2 else 3, alpha = 0.6) +
        ggrepel::geom_text_repel(
          aes(label = Sample),
          size = lbl_sz,
          max.overlaps = Inf,
          min.segment.length = 0
        ) +
        labs(
          x = paste0("PC1 (", round(ve[1], 1), "%)"),
          y = paste0("PC2 (", round(ve[2], 1), "%)")
        ) +
        theme(legend.position = "none")
    })

    fasta_data <- reactive({
      req(input$fasta_file)
      seqinr::read.fasta(
        input$fasta_file$datapath,
        seqtype = "AA",
        as.string = TRUE
      )
    })

    observeEvent(input$fasta_file, {
      showNotification(
        "FASTA loaded — digestion and cleavage window analysis running…",
        duration = 5,
        type = "message"
      )
    })

    digest_fasta <- reactive({
      req(fasta_data())
      mc <- max(0L, min(3L, as.integer(input$missed_cleavages)))
      seqs <- fasta_data()
      result <- purrr::imap_dfr(seqs, function(seq_obj, prot_id) {
        first_word <- strsplit(prot_id, "\\s+")[[1]][1]
        parts <- strsplit(first_word, "\\|")[[1]]
        clean_id <- if (length(parts) >= 2) parts[2] else parts[1]
        aa <- toupper(as.character(seq_obj))
        pieces <- unlist(strsplit(aa, "(?<=[KR])(?!P)", perl = TRUE))
        pieces <- pieces[nchar(pieces) > 0]
        if (mc == 0) {
          peps <- pieces
        } else {
          all_peps <- character()
          for (i in seq_along(pieces)) {
            for (j in i:min(i + mc, length(pieces))) {
              all_peps <- c(all_peps, paste(pieces[i:j], collapse = ""))
            }
          }
          peps <- all_peps
        }
        peps <- peps[nchar(peps) >= 6 & nchar(peps) <= 52]
        if (length(peps) == 0) {
          return(NULL)
        }
        tibble::tibble(protein_id = clean_id, peptide = peps)
      })
      result
    })

    peptide_type <- reactive({
      req(digest_fasta())
      digest_fasta() %>%
        dplyr::group_by(peptide) %>%
        dplyr::summarise(
          n_proteins = n_distinct(protein_id),
          proteotypic = n_proteins == 1,
          .groups = "drop"
        )
    })

    peptide_mapping <- reactive({
      req(data(), peptide_type())
      as.data.frame(data()) %>%
        dplyr::select(Run, Stripped.Sequence) %>%
        dplyr::distinct() %>%
        dplyr::left_join(
          peptide_type(),
          by = c("Stripped.Sequence" = "peptide")
        ) %>%
        dplyr::mutate(
          type = dplyr::case_when(
            is.na(proteotypic) ~ "Not in FASTA",
            proteotypic ~ "Proteotypic",
            TRUE ~ "Shared"
          ),
          type = factor(
            type,
            levels = c("Proteotypic", "Shared", "Not in FASTA")
          )
        )
    })

    peptide_summary <- reactive({
      req(peptide_mapping())
      peptide_mapping() %>%
        dplyr::group_by(Run, type) %>%
        dplyr::summarise(n = n(), .groups = "drop")
    })

    extract_one_window <- function(pep, prot_id, full_seqs) {
      if (
        is.null(prot_id) ||
          length(prot_id) == 0 ||
          is.na(prot_id) ||
          nchar(prot_id) == 0
      ) {
        return(rep(NA_character_, 8))
      }
      if (!(prot_id %in% names(full_seqs))) {
        return(rep(NA_character_, 8))
      }
      seq <- full_seqs[[prot_id]]
      if (is.null(seq) || length(seq) == 0 || is.na(seq[1])) {
        return(rep(NA_character_, 8))
      }
      seq <- seq[1]
      pos <- regexpr(pep, seq, fixed = TRUE)
      if (pos == -1L) {
        return(rep(NA_character_, 8))
      }
      start <- as.integer(pos)
      end <- start + nchar(pep) - 1L
      p_side <- substr(seq, max(1L, start - 4L), start - 1L)
      pp_side <- substr(seq, end + 1L, min(nchar(seq), end + 4L))
      p_side <- paste0(strrep("-", 4L - nchar(p_side)), p_side)
      pp_side <- paste0(pp_side, strrep("-", 4L - nchar(pp_side)))
      c(
        substr(p_side, 1, 1),
        substr(p_side, 2, 2),
        substr(p_side, 3, 3),
        substr(p_side, 4, 4),
        substr(pp_side, 1, 1),
        substr(pp_side, 2, 2),
        substr(pp_side, 3, 3),
        substr(pp_side, 4, 4)
      )
    }

    cleavage_windows <- reactive({
      req(data(), fasta_data())
      full_seqs <- sapply(fasta_data(), function(x) toupper(as.character(x)[1]))
      names(full_seqs) <- sapply(names(full_seqs), function(n) {
        fw <- trimws(strsplit(n, "\\s+")[[1]][1])
        p <- strsplit(fw, "\\|")[[1]]
        if (length(p) >= 2) p[2] else p[1]
      })
      identified <- as.data.frame(data()) %>%
        dplyr::select(Run, Stripped.Sequence, Protein.Ids) %>%
        dplyr::distinct() %>%
        dplyr::mutate(
          prot_id = sapply(Protein.Ids, function(ids) {
            if (is.na(ids) || nchar(ids) == 0) {
              return(NA_character_)
            }
            first <- trimws(strsplit(ids, ";")[[1]][1])
            parts <- strsplit(first, "\\|")[[1]]
            if (length(parts) >= 2) parts[2] else parts[1]
          })
        )
      windows <- mapply(
        extract_one_window,
        pep = identified$Stripped.Sequence,
        prot_id = identified$prot_id,
        MoreArgs = list(full_seqs = full_seqs),
        SIMPLIFY = TRUE,
        USE.NAMES = FALSE
      )
      if (!is.matrix(windows)) {
        windows <- matrix(windows, nrow = 8)
      }
      identified %>%
        dplyr::mutate(
          P4 = windows[1, ],
          P3 = windows[2, ],
          P2 = windows[3, ],
          P1 = windows[4, ],
          P1p = windows[5, ],
          P2p = windows[6, ],
          P3p = windows[7, ],
          P4p = windows[8, ]
        ) %>%
        dplyr::filter(!is.na(P1) & P1 != "-" & P1 != "") %>%
        dplyr::select(
          Run,
          peptide = Stripped.Sequence,
          P4,
          P3,
          P2,
          P1,
          P1p,
          P2p,
          P3p,
          P4p
        )
    })

    build_logo_matrix <- function(cw_subset) {
      pos_order <- c("P4", "P3", "P2", "P1", "P1p", "P2p", "P3p", "P4p")
      aa_order <- c(
        "A",
        "C",
        "D",
        "E",
        "F",
        "G",
        "H",
        "I",
        "K",
        "L",
        "M",
        "N",
        "P",
        "Q",
        "R",
        "S",
        "T",
        "V",
        "W",
        "Y"
      )
      long <- cw_subset %>%
        tidyr::pivot_longer(
          cols = tidyr::all_of(pos_order),
          names_to = "position",
          values_to = "aa"
        ) %>%
        dplyr::filter(aa %in% aa_order) %>%
        dplyr::mutate(position = factor(position, levels = pos_order))
      mat <- matrix(
        0,
        nrow = length(aa_order),
        ncol = length(pos_order),
        dimnames = list(aa_order, pos_order)
      )
      for (pos in pos_order) {
        counts <- table(factor(
          long$aa[long$position == pos],
          levels = aa_order
        ))
        mat[, pos] <- as.numeric(counts)
      }
      mat
    }

    # ════════════════════════════════════════════════════════════════════════
    # B. INFO + BANNERS
    # ════════════════════════════════════════════════════════════════════════
    output$info_box1 <- renderInfoBox({
      infoBox(
        title = "Active Filters",
        value = HTML(paste0(
          "Lib.PG.Q.Value ≤ 0.01 &bull; Lib.Q.Value ≤ 0.01 &bull; PG.Q.Value ≤ 0.01<br>",
          "PG MaxLFQ Quality ≥ ",
          input$PG.MaxLFQ.Quality,
          " &bull; Empirical Quality ≥ ",
          input$Empirical.Quality
        )),
        icon = icon("filter"),
        color = "blue",
        fill = TRUE
      )
    })

    output$pep_map_banner <- renderUI({
      if (is.null(input$fasta_file)) {
        div(
          class = "plot-placeholder",
          icon("circle-info", style = "margin-right:10px;"),
          "Upload a Protein FASTA file in the sidebar to enable Peptide Mapping analysis."
        )
      }
    })

    output$prot_spec_banner <- renderUI({
      if (is.null(input$fasta_file)) {
        div(
          class = "plot-placeholder",
          icon("circle-info", style = "margin-right:10px;"),
          "Upload a Protein FASTA file in the sidebar to enable Protease Specificity analysis."
        )
      }
    })

    # ════════════════════════════════════════════════════════════════════════
    # C. QC PLOT REACTIVES (plot1–15)  — helpers on top
    # ════════════════════════════════════════════════════════════════════════
    plot1_obj <- reactive({
      req(data())
      data() %>%
        as.data.frame() %>%
        ggplot(aes(x = RT, y = Precursor.Quantity)) +
        geom_line(color = pal["blue1"], alpha = 0.7) +
        labs(x = "Retention time (min)", y = "Precursor quantity") +
        facet_wrap(~Run, scales = "free_y")
    })

    plot2_obj <- reactive({
      req(data())
      data() %>%
        as.data.frame() %>%
        ggplot(aes(x = RT, y = Precursor.Mz)) +
        ggpointdensity::geom_pointdensity(size = 0.25) +
        viridis::scale_color_viridis(option = "plasma") +
        labs(x = "Retention time (min)", y = "Scan range (m/z)", color = NULL) +
        theme(
          legend.position = "bottom",
          legend.key.width = unit(2, "cm"),
          legend.key.height = unit(0.3, "cm")
        ) +
        facet_wrap(~Run)
    })

    plot3_obj <- reactive({
      req(data())
      data() %>%
        as.data.frame() %>%
        ggplot(aes(x = Precursor.Mz, y = RT - Predicted.RT)) +
        ggpointdensity::geom_pointdensity(size = 0.25) +
        viridis::scale_color_viridis(option = "plasma") +
        geom_hline(
          yintercept = c(-1, 0, 1),
          linetype = "dashed",
          color = "black"
        ) +
        labs(x = "Precursor m/z", y = "RT − Predicted RT (min)", color = NULL) +
        theme(
          legend.position = "bottom",
          legend.key.width = unit(2, "cm"),
          legend.key.height = unit(0.3, "cm")
        ) +
        facet_wrap(~Run)
    })

    plot4_obj <- reactive({
      req(data())
      data() %>%
        as.data.frame() %>%
        ggplot(aes(x = Precursor.Charge)) +
        geom_density(fill = pal["blue1"], alpha = 0.7) +
        labs(x = "Precursor charge", y = "Density") +
        facet_wrap(~Run)
    })

    plot5_obj <- reactive({
      req(data())
      data() %>%
        ggplot(aes(x = peptide_length)) +
        geom_histogram(fill = pal["red1"], alpha = 0.8, binwidth = 1) +
        labs(x = "Peptide length (a.a.)", y = "Count") +
        facet_wrap(~Run, scales = "free_y")
    })

    plot6_obj <- reactive({
      req(peptides_per_run())
      df <- as.data.frame(peptides_per_run())
      txt_sz <- if (nrow(df) > 50) 2.5 else if (nrow(df) > 25) 3.2 else 4.5
        ggplot(df, aes(y = reorder(Run, n_peptides), x = n_peptides)) +
        geom_bar(stat = "identity", fill = pal["blue1"], alpha = 0.85) +
        geom_text(
          aes(label = scales::comma(n_peptides)),
          color = "white",
          size = txt_sz,
          hjust = 1.08
        ) +
        labs(y = NULL, x = "Number of peptides")
    })

    plot7_obj <- reactive({
      req(proteins())
      df <- as.data.frame(proteins())
      txt_sz <- if (nrow(df) > 50) 2.5 else if (nrow(df) > 25) 3.2 else 4.5
        ggplot(df, aes(y = reorder(Run, n_proteins), x = n_proteins)) +
        geom_bar(stat = "identity", fill = pal["green1"], alpha = 0.85) +
        geom_text(
          aes(label = scales::comma(n_proteins)),
          color = "white",
          size = txt_sz,
          hjust = 1.08
        ) +
        labs(y = NULL, x = "Number of proteins")
    })

plot8_obj <- reactive({
      req(unique_genes())
      df <- unique_genes() %>%
        as.data.frame(check.names = FALSE) %>%
        tidyr::gather("Sample", "Intensity") %>%
        dplyr::mutate(missing = is.na(Intensity)) %>%
        dplyr::group_by(Sample) %>%
        dplyr::summarise(missing = mean(missing) * 100)
      n_s <- nrow(df)
      p <- ggplot(df, aes(x = reorder(Sample, -missing), y = missing)) +
        geom_col(fill = pal["blue1"], alpha = 0.85) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.16))) +
        labs(x = NULL, y = "Missing values (%)") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      if (n_s > 25) {
        p +
          geom_text(
            aes(label = round(missing, 1)),
            angle = 90,
            hjust = -0.15,
            vjust = 0.5,
            size = if (n_s > 60) 2.2 else 2.8
          )
      } else {
        p +
          geom_text(aes(label = round(missing, 1)), vjust = -0.4, size = 4)
      }
    })

    plot9_obj <- reactive({
      req(missing_vs_mean())
      missing_vs_mean() %>%
        ggplot(aes(x = missing, y = median_intensity)) +
        geom_point(size = 3, alpha = 0.8, color = pal["blue1"]) +
        geom_smooth(method = "lm", se = FALSE, color = pal["red1"]) +
        labs(x = "Missing values (%)", y = "Median log₂(intensity)") +
        facet_wrap(~norm)
    })

plot10_obj <- reactive({
      req(combined_data())
      df <- as.data.frame(combined_data())
      n_s <- dplyr::n_distinct(df$Sample)
      ggplot(df, aes(x = Sample, y = Intensity, fill = norm)) +
        scale_fill_manual(
          values = c(
            "Raw matrix" = pal[["red1"]],
            "MAD normalised" = pal[["blue1"]]
          )
        ) +
        geom_boxplot(alpha = 0.75) +
        theme(
          axis.text.x = element_text(angle = 45, hjust = 1),
          legend.position = "none"
        ) +
        labs(x = NULL, y = "log₂(Intensity)") +
        facet_wrap(~norm, ncol = if (n_s > 20) 1L else 2L)
    })

    plot11_obj <- reactive({
      req(data())
      data() %>%
        as.data.frame() %>%
        dplyr::mutate(
          specificity = dplyr::case_when(
            stringr::str_detect(
              Stripped.Sequence,
              "K$|R$"
            ) ~ "Trypsin C-termini",
            stringr::str_detect(Stripped.Sequence, "E$|D$") ~ "GluC C-termini",
            TRUE ~ "Other C-termini"
          )
        ) %>%
        dplyr::group_by(Run, specificity) %>%
        dplyr::summarise(peptides = n(), .groups = "drop") %>%
        ggplot(aes(y = Run, x = peptides, fill = specificity)) +
        geom_col(alpha = 0.85, position = "stack") +
        scale_fill_manual(
          values = c(
            "Trypsin C-termini" = pal[["red1"]],
            "GluC C-termini" = pal[["blue1"]],
            "Other C-termini" = pal[["green1"]]
          )
        ) +
        labs(y = NULL, x = "Count", fill = "Specificity") +
        theme(legend.position = "top")
    })

    plot12_obj <- reactive({
      req(MS_corr(), input$Empirical.Quality)
      MS_corr() %>%
        as.data.frame() %>%
        dplyr::mutate(
          EQScore_cutoff = ifelse(
            Empirical.Quality >= input$Empirical.Quality,
            "Above threshold",
            "Below threshold"
          )
        ) %>%
        ggplot(aes(x = Ms1.Profile.Corr, fill = EQScore_cutoff)) +
        geom_density(alpha = 0.7) +
        scale_fill_manual(
          values = c(
            "Above threshold" = pal[["blue1"]],
            "Below threshold" = pal[["red1"]]
          )
        ) +
        labs(
          x = "MS1 Profile Correlation",
          y = "Density",
          fill = "Empirical Quality"
        ) +
        theme(legend.position = "top") +
        facet_wrap(~Run)
    })

    plot13_obj <- reactive({
      req(QuantUMS_scores())

      empirical_scores <- QuantUMS_scores() %>%
        dplyr::filter(Filter == "Empirical.Quality") %>%
        dplyr::pull(Score)
      has_empirical <- any(empirical_scores != 0, na.rm = TRUE)

      cutoffs <- data.frame(
        Filter = c("PG.MaxLFQ.Quality", "Empirical.Quality"),
        xint = c(input$PG.MaxLFQ.Quality, input$Empirical.Quality)
      )
      cutoffs <- cutoffs[
        !is.na(cutoffs$xint) &
          !(cutoffs$Filter == "Empirical.Quality" &
            (!has_empirical | cutoffs$xint == 0)),
        ,
        drop = FALSE
      ]

      QuantUMS_scores() %>%
        as.data.frame() %>%
        ggplot(aes(x = Score, fill = Filter)) +
        geom_density(alpha = 0.7) +
        geom_vline(
          data = cutoffs,
          aes(xintercept = xint, color = Filter),
          linetype = "dashed",
          linewidth = 0.8,
          show.legend = FALSE
        ) +
        scale_fill_manual(
          values = c(
            "PG.MaxLFQ.Quality" = pal[["red1"]],
            "Empirical.Quality" = pal[["blue1"]],
            "Quantity.Quality" = pal[["green1"]]
          )
        ) +
        scale_color_manual(
          values = c(
            "PG.MaxLFQ.Quality" = pal[["red1"]],
            "Empirical.Quality" = pal[["blue1"]]
          ),
          guide = "none"
        ) +
        labs(x = "Score", y = "Density", fill = NULL) +
        theme(legend.position = "bottom") +
        facet_wrap(~Run)
    })

    plot14_obj <- reactive({
      req(gene_quantity())
      gene_quantity() %>%
        as.data.frame() %>%
        ggplot(aes(x = log2(quantity), fill = protein_metrics)) +
        geom_density(alpha = 0.7) +
        scale_fill_manual(
          values = c(
            "Genes.MaxLFQ" = pal[["red1"]],
            "Genes.MaxLFQ.Unique" = pal[["blue1"]],
            "PG.MaxLFQ" = pal[["green1"]]
          )
        ) +
        labs(x = "log₂(Protein Quantity)", y = "Density", fill = NULL) +
        theme(legend.position = "bottom") +
        facet_wrap(~Run)
    })

plot15_obj <- reactive({
      req(data())
      df <- data() %>%
        as.data.frame() %>%
        dplyr::select(Run, Stripped.Sequence) %>%
        dplyr::distinct() %>%
        dplyr::mutate(
          cysteine_count = stringr::str_count(Stripped.Sequence, "C"),
          cysteine_count_group = ifelse(
            cysteine_count >= 3,
            "3+",
            as.character(cysteine_count)
          )
        ) %>%
        dplyr::count(Run, cysteine_count_group)
      n_r <- dplyr::n_distinct(df$Run)
      ggplot(df, aes(x = cysteine_count_group, y = n)) +
        geom_bar(
          stat = "identity",
          position = "dodge",
          fill = pal["blue1"],
          color = "black"
        ) +
        geom_text(
          aes(label = n),
          vjust = -0.4,
          size = if (n_r > 25) 2.4 else 3.5
        ) +
        scale_y_continuous(expand = expansion(mult = c(0, 0.18))) +
        labs(x = "Cysteine counts in peptides", y = "Count") +
        facet_wrap(~Run, scales = "free_y")
    })

    # ── Dynamic QC plot dispatcher ──
    current_qc_plot_obj <- eventReactive(input$run_qc_plot, {
      req(input$qc_plot_select)
      show_spinner("sp_qc_main")
      switch(
        input$qc_plot_select,
        "plot1" = plot1_obj(),
        "plot2" = plot2_obj(),
        "plot3" = plot3_obj(),
        "plot4" = plot4_obj(),
        "plot5" = plot5_obj(),
        "plot6" = plot6_obj(),
        "plot7" = plot7_obj(),
        "plot8" = plot8_obj(),
        "plot9" = plot9_obj(),
        "plot10" = plot10_obj(),
        "plot11" = plot11_obj(),
        "plot12" = plot12_obj(),
        "plot13" = plot13_obj(),
        "plot14" = plot14_obj(),
        "plot15" = plot15_obj()
      )
    })

    output$dynamic_qc_plot_out <- renderPlot({
      on.exit(hide_spinner("sp_qc_main"), add = TRUE)
      req(current_qc_plot_obj())
      current_qc_plot_obj()
    })

    # ════════════════════════════════════════════════════════════════════════
    # D. AA FREQUENCY PLOT
    # ════════════════════════════════════════════════════════════════════════
    plot_aa_freq_obj <- reactive({
      req(input$fasta_file, data())
      base_aas <- c(
        "A",
        "C",
        "D",
        "E",
        "F",
        "G",
        "H",
        "I",
        "K",
        "L",
        "M",
        "N",
        "P",
        "Q",
        "R",
        "S",
        "T",
        "V",
        "W",
        "Y"
      )
      seqs <- fasta_data()
      all_fasta_aa <- paste0(sapply(seqs, as.character), collapse = "")
      all_fasta_aa <- toupper(gsub("[^A-Za-z]", "", all_fasta_aa))
      aa_counts <- table(strsplit(all_fasta_aa, "")[[1]])
      aa_counts <- aa_counts[names(aa_counts) %in% base_aas]
      expected_freq <- as.data.frame(
        aa_counts / sum(aa_counts, na.rm = TRUE) * 100
      )
      colnames(expected_freq) <- c("AA", "Frequency")
      expected_freq$Type <- "Expected (FASTA)"

      d_df <- as.data.frame(data())
      obs_list <- lapply(unique(d_df$Run), function(r) {
        p_data <- d_df[d_df$Run == r, ] %>%
          dplyr::select(Stripped.Sequence) %>%
          dplyr::distinct()
        pep_aa <- paste0(p_data$Stripped.Sequence, collapse = "")
        tc <- table(strsplit(pep_aa, "")[[1]])
        tc <- tc[names(tc) %in% base_aas]
        if (sum(tc, na.rm = TRUE) > 0) {
          f <- as.data.frame(tc / sum(tc, na.rm = TRUE) * 100)
          colnames(f) <- c("AA", "Frequency")
          f$Type <- "Identified (Peptides)"
          f$Run <- r
          f
        } else {
          NULL
        }
      })
      obs_df <- do.call(rbind, obs_list)

      exp_repl <- do.call(
        rbind,
        lapply(unique(obs_df$Run), function(r) {
          df <- expected_freq
          df$Run <- r
          df
        })
      )
      comb_df <- rbind(exp_repl, obs_df)
      comb_df$Type <- factor(
        comb_df$Type,
        levels = c("Expected (FASTA)", "Identified (Peptides)")
      )

      ggplot(comb_df, aes(x = AA, y = Frequency, fill = Type)) +
        geom_bar(
          stat = "identity",
          position = "dodge",
          color = "black",
          alpha = 0.85
        ) +
        scale_fill_manual(
          values = c(
            "Expected (FASTA)" = "#ADB5BD",
            "Identified (Peptides)" = pal[["blue1"]]
          )
        ) +
        labs(x = "Amino Acid", y = "Frequency (%)", fill = "") +
        theme(legend.position = "top") +
        facet_wrap(~Run)
    })

    output$plot_aa_freq <- renderPlot({
      on.exit(hide_spinner("sp_aa"), add = TRUE)
      plot_aa_freq_obj()
    })

    # ════════════════════════════════════════════════════════════════════════
    # E. PROTEIN COVERAGE
    # ════════════════════════════════════════════════════════════════════════
    observe({
      req(data())
      tryCatch(
        {
          d <- as.data.frame(data())
          identified_proteins <- unique(unlist(strsplit(as.character(d$Protein.Ids), ";", fixed = TRUE)))
          first_parts <- vapply(
            strsplit(trimws(identified_proteins), "|", fixed = TRUE),
            function(p) if (length(p) >= 2L && grepl("(^|_)(sp|tr)$", p[1L])) p[2L] else p[1L],
            character(1),
            USE.NAMES = FALSE
          )
          valid_proteins <- first_parts[!is.na(first_parts) & nzchar(first_parts)]
          if (length(valid_proteins) > 0) {
            updateSelectizeInput(
              session,
              "selected_protein",
              choices = c("", sort(unique(valid_proteins))),
              server = TRUE
            )
          }
          runs <- sort(unique(d$Run))
          updateSelectInput(
            session,
            "selected_sample_psv",
            choices = c("All Samples", runs)
          )
        },
        error = function(e) {
          showNotification(
            paste("Protein list update error:", e$message),
            type = "error"
          )
        }
      )
    })

    # Coverage helpers (fasta_index_exact, fasta_seq_normalize,
    # protein_ids_contain, protein_coverage) live in modules/utils_fasta.r.
    coverage_plot_data_qc4 <- reactive({
      req(input$selected_protein, data())
      if (input$selected_protein == "") {
        return(list(protein_sequence = NULL))
      }
      if (is.null(input$fasta_file)) {
        return(list(
          info = "Upload a Protein FASTA file in the sidebar to display the 1D sequence map (the 3D viewer below can still fetch structures directly from AlphaFold DB / RCSB PDB)."
        ))
      }
      tp <- input$selected_protein
      tix <- fasta_index_exact(tp, names(fasta_data()))
      if (is.na(tix)) {
        return(list(error = paste("Protein", tp, "not found in FASTA.")))
      }
      pr_seq <- fasta_seq_normalize(fasta_data()[[tix]])

      d_df <- as.data.frame(data())
      # Match whole ';'-separated accession tokens; a plain substring match
      # would also pull in peptides assigned to other accessions.
      pep_df <- d_df[protein_ids_contain(d_df$Protein.Ids, tp), ]
      if (
        !is.null(input$selected_sample_psv) &&
          input$selected_sample_psv != "All Samples"
      ) {
        pep_df <- pep_df[pep_df$Run == input$selected_sample_psv, ]
      }
      if (nrow(pep_df) == 0) {
        return(list(
          error = paste("No peptides for", tp, "in selected sample(s).")
        ))
      }
      agg <- pep_df %>%
        dplyr::group_by(Run, Stripped.Sequence) %>%
        dplyr::summarise(n = n(), .groups = "drop")
      list(protein_sequence = pr_seq, peptides_data = agg)
    })

    output$protein_coverage_plot_ui <- renderUI({
      pd <- coverage_plot_data_qc4()
      if (!is.null(pd$info)) {
        return(div(
          style = "color:#475569;background:#f8fafc;border:1px solid #e2e8f0;border-radius:6px;padding:10px 14px;font-size:13px;",
          icon("circle-info"),
          " ",
          pd$info
        ))
      }
      if (!is.null(pd$error)) {
        return(div(
          style = "color:red;padding:15px;font-weight:bold;",
          pd$error
        ))
      }
      if (is.null(pd$protein_sequence)) {
        return(NULL)
      }
      apl <- max(
        10,
        min(200, ifelse(is.na(input$aa_per_line), 50, input$aa_per_line))
      )
      runs <- unique(pd$peptides_data$Run)
      lines <- max(1, ceiling(nchar(pd$protein_sequence) / apl))
      ph <- max(400, lines * (40 + 20 * length(runs)) + 100)
      plotOutput(ns("protein_coverage_plot"), height = paste0(ph, "px"))
    })

    protein_coverage_grob_obj <- reactive({
      pd <- coverage_plot_data_qc4()
      req(is.null(pd$error), pd$protein_sequence)
      apl <- max(
        10,
        min(200, ifelse(is.na(input$aa_per_line), 50, input$aa_per_line))
      )
      pl <- nchar(pd$protein_sequence)
      runs <- sort(unique(pd$peptides_data$Run))
      nr_runs <- length(runs)

      run_masks <- lapply(runs, function(r) {
        peps <- pd$peptides_data$Stripped.Sequence[pd$peptides_data$Run == r]
        protein_coverage(pd$protein_sequence, peps)$mask
      })
      names(run_masks) <- runs
      nl <- max(1, ceiling(pl / apl))
      plots <- list()
      run_colors <- scales::hue_pal()(max(1, nr_runs))
      names(run_colors) <- runs

      for (li in seq_len(nl)) {
        sp <- (li - 1) * apl + 1
        ep <- min(sp + apl - 1, pl)
        aas <- strsplit(substr(pd$protein_sequence, sp, ep), "")[[1]]
        ad <- data.frame(
          position = sp:ep,
          aa = aas,
          x_pos = seq_along(aas),
          stringsAsFactors = FALSE
        )
        cov_df <- do.call(
          rbind,
          lapply(seq_along(runs), function(i) {
            r <- runs[i]
            mask <- run_masks[[r]][sp:ep]
            d <- data.frame(
              x_pos = seq_along(aas),
              has_peptide = mask,
              Run = r,
              y_pos = -0.5 - ((i - 1) * 0.9)
            )
            d[d$has_peptide, ]
          })
        )

        p <- ggplot() +
          xlim(0.5, apl + 0.5) +
          ylim(-0.5 - (nr_runs * 0.9), 1.5) +
          theme_void() +
          theme(
            plot.margin = margin(5, 5, 5, 5),
            legend.position = if (li == 1) "top" else "none",
            legend.text = element_text(size = if (nr_runs > 30) 7 else 9),
            legend.title = element_text(size = if (nr_runs > 30) 8 else 10)
          )
        p <- p +
          geom_tile(
            data = ad,
            aes(x = x_pos, y = 0.5),
            width = 0.9,
            height = 0.9,
            fill = "lightgray",
            color = "black",
            linewidth = 0.2,
            alpha = 0.3
          )
        if (isTRUE(input$show_sequence)) {
          p <- p +
            geom_text(
              data = ad,
              aes(x = x_pos, y = 0.5, label = aa),
              size = 4,
              fontface = "bold"
            )
        }
        pl2 <- ad[ad$position %% 10 == 0, ]
        if (nrow(pl2) > 0) {
          p <- p +
            geom_text(
              data = pl2,
              aes(x = x_pos, y = 1.2, label = position),
              size = 3,
              color = "black",
              fontface = "bold"
            )
        }
        if (!is.null(cov_df) && nrow(cov_df) > 0) {
          p <- p +
            geom_tile(
              data = cov_df,
              aes(x = x_pos, y = y_pos, fill = Run),
              width = 0.9,
              height = 0.8,
              color = "black",
              linewidth = 0.1
            ) +
            scale_fill_manual(values = run_colors, drop = FALSE) +
            guides(fill = guide_legend(
              nrow = min(8L, ceiling(nr_runs / 10)),
              keyheight = unit(0.35, "cm"),
              keywidth = unit(0.35, "cm")
            ))
        }
        plots[[li]] <- p +
          labs(fill = "Sample", title = paste0("AA ", sp, "-", ep)) +
          theme(plot.title = element_text(size = 10, face = "bold", hjust = 0))
      }
      tg <- grid::textGrob(
        paste("Protein sequence view (length:", pl, "aa)"),
        gp = grid::gpar(fontsize = 16, fontface = "bold")
      )
      combined <- do.call(gridExtra::arrangeGrob, c(plots, ncol = 1))
      gridExtra::arrangeGrob(
        tg,
        combined,
        heights = c(0.5, max(4, nr_runs) * 1.5)
      )
    })

    output$protein_coverage_plot <- renderPlot({
      grob <- protein_coverage_grob_obj()
      req(grob)
      grid::grid.draw(grob)
    })

    # ════════════════════════════════════════════════════════════════════════
    # F. INTERACTIVE VIEWER
    # ════════════════════════════════════════════════════════════════════════
    cosine_obj <- reactive({
      req(unique_genes())
      m <- unique_genes() %>%
        log2() %>%
        as.matrix() %>%
        na.omit()
      # Column-wise cosine similarity (equivalent to lsa::cosine on a matrix)
      cp <- crossprod(m)
      (cp / sqrt(outer(diag(cp), diag(cp)))) %>%
        as.data.frame() %>%
        tibble::rownames_to_column("Sample") %>%
        tidyr::pivot_longer(
          -Sample,
          names_to = "Match",
          values_to = "value"
        ) %>%
        ggplot(aes(x = Sample, y = Match, fill = value)) +
        geom_tile() +
        viridis::scale_fill_viridis(option = "E") +
        make_heatmap_theme(ncol(unique_genes())) +
        labs(x = NULL, y = NULL, fill = "Cosine similarity")
    })

    euclidean_obj <- reactive({
      req(unique_genes())
      unique_genes() %>%
        log2() %>%
        t() %>%
        dist(method = "euclidean") %>%
        as.matrix() %>%
        as.data.frame() %>%
        tibble::rownames_to_column("Sample") %>%
        tidyr::pivot_longer(
          -Sample,
          names_to = "Match",
          values_to = "value"
        ) %>%
        ggplot(aes(x = Sample, y = Match, fill = value)) +
        geom_tile() +
        viridis::scale_fill_viridis(option = "E") +
        make_heatmap_theme(ncol(unique_genes())) +
        labs(x = NULL, y = NULL, fill = "Euclidean distance")
    })

    jaccard_obj <- reactive({
      req(unique_genes())
      # Presence/absence Jaccard similarity on gene identification:
      # |A ∩ B| / |A ∪ B|, where a gene is "present" if quantified (non-NA, > 0).
      m <- as.matrix(unique_genes())
      pres <- !is.na(m) & m > 0
      n <- ncol(pres)
      mat <- matrix(
        NA_real_,
        n,
        n,
        dimnames = list(colnames(pres), colnames(pres))
      )
      for (i in seq_len(n)) {
        for (j in seq_len(n)) {
          inter <- sum(pres[, i] & pres[, j])
          uni <- sum(pres[, i] | pres[, j])
          mat[i, j] <- if (uni > 0) inter / uni else NA_real_
        }
      }
      as.data.frame(mat) %>%
        tibble::rownames_to_column("Sample") %>%
        tidyr::pivot_longer(
          -Sample,
          names_to = "Match",
          values_to = "value"
        ) %>%
        ggplot(aes(x = Sample, y = Match, fill = value)) +
        geom_tile() +
        viridis::scale_fill_viridis(option = "E", limits = c(0, 1)) +
        make_heatmap_theme(ncol(unique_genes())) +
        labs(x = NULL, y = NULL, fill = "Jaccard similarity (gene ID)")
    })

    output$cosine_similarity <- renderPlot({
      cosine_obj()
    })
    output$euclidean_distance <- renderPlot({
      euclidean_obj()
    })
    output$jaccard_similarity <- renderPlot({
      jaccard_obj()
    })

    # ── Sample-correlation scatterplot matrix (ggpairs) ──
    plot_ggpairs_obj <- reactive({
      req(unique_genes())
      d_mat <- unique_genes() %>% log2()
      d_mat[is.na(d_mat)] <- 0
      n_s <- ncol(d_mat)
      if (n_s < 2) {
        return(NULL)
      }
      cor_sz <- if (n_s <= 10) 4 else if (n_s <= 25) 3 else 2.2
      strip_sz <- if (n_s <= 10) 10 else if (n_s <= 25) 8 else 6.5
      GGally::ggpairs(
        d_mat,
        lower = list(
          continuous = GGally::wrap(
            "points",
            alpha = 0.3,
            size = if (n_s > 25) 0.4 else 0.8,
            color = "#1B4965"
          )
        ),
        diag = list(
          continuous = GGally::wrap(
            "densityDiag",
            fill = "#5FA8D3",
            alpha = 0.8
          )
        ),
        upper = list(
          continuous = GGally::wrap(
            "cor",
            size = cor_sz,
            color = "black",
            stars = FALSE
          )
        )
      ) +
        theme_bw() +
        theme(
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = strip_sz)
        )
    })

    output$plot_ggpairs <- renderPlot({
      on.exit(hide_spinner("sp_hm"), add = TRUE)
      plot_ggpairs_obj()
    })

    # ── Exploratory Factor Analysis ──
    plot_efa_obj <- reactive({
      req(unique_genes(), input$efa_factors)
      df <- unique_genes() %>%
        log2() %>%
        na.omit() %>%
        as.data.frame(check.names = FALSE)
      tryCatch(
        {
          fit <- lavaan::efa(data = df, nfactors = input$efa_factors)
          if ("efaList" %in% class(fit)) {
            est <- lavaan::standardizedSolution(fit[[1]])
            loadings <- est[est$op == "=~", ]
            ggplot(loadings, aes(x = lhs, y = est.std)) +
              geom_boxplot(outliers = FALSE, fill = "#5FA8D3", alpha = 0.3) +
              geom_jitter(width = 0.2, color = "#1B4965", alpha = 0.7) +
              geom_hline(
                yintercept = 0.9,
                linetype = "dashed",
                color = "#E76F51"
              ) +
              ggrepel::geom_text_repel(
                data = subset(loadings, abs(est.std) > 0.9),
                aes(label = rhs),
                size = 3,
                color = "red",
                max.overlaps = Inf,
                min.segment.length = 0
              ) +
              theme_bw() +
              labs(
                x = "Latent Factor",
                y = "Standardized Loading",
                title = paste0(
                  "Exploratory Factor Analysis (",
                  input$efa_factors,
                  " Factors)"
                )
              ) +
              theme(text = element_text(size = 14))
          } else {
            ggplot() +
              theme_void() +
              ggtitle("EFA did not return expected model")
          }
        },
        error = function(e) {
          ggplot() +
            theme_void() +
            annotate(
              "text",
              x = 0.5,
              y = 0.5,
              label = paste0("EFA failed:\n", e$message)
            )
        }
      )
    })

    output$plot_efa <- renderPlot({
      on.exit(hide_spinner("spefa"), add = TRUE)
      plot_efa_obj()
    })

    # ── Interactive scatter (Corr) ──
    output$Corr <- renderPlotly({
      req(unique_genes(), input$xcol, input$ycol)
      cn <- colnames(unique_genes())
      req(input$xcol %in% cn, input$ycol %in% cn)
      p <- unique_genes() %>%
        log2() %>%
        as.data.frame(check.names = FALSE) %>%
        ggplot(aes(x = !!sym(input$xcol), y = !!sym(input$ycol))) +
        geom_point(alpha = 0.6) +
        geom_smooth(method = "lm", se = FALSE, color = pal["red1"]) +
        labs(
          x = paste0("log₂(", input$xcol, ")"),
          y = paste0("log₂(", input$ycol, ")")
        )
      ggplotly(p)
    })

    # ── PCA ──
    output$PCA <- renderPlot({
      on.exit(hide_spinner("sp_pca"), add = TRUE)
      req(pca_data())
      pca_data()
    })

    # ════════════════════════════════════════════════════════════════════════
    # G. PEPTIDE MAPPING PLOTS & TABLE
    # ════════════════════════════════════════════════════════════════════════
    plot_pep_count_obj <- reactive({
      req(peptide_summary())
      peptide_summary() %>%
        ggplot(aes(y = Run, x = n, fill = type)) +
        geom_bar(stat = "identity", position = "stack", alpha = 0.85) +
        geom_text(
          aes(label = n),
          position = position_stack(vjust = 0.5),
          size = if (dplyr::n_distinct(peptide_summary()$Run) > 60) 2.2 else 3,
          color = "white",
          fontface = "bold"
        ) +
        scale_fill_manual(
          values = c(
            "Proteotypic" = pal[["green1"]],
            "Shared" = pal[["red1"]],
            "Not in FASTA" = pal[["not_in"]]
          )
        ) +
        labs(y = NULL, x = "Number of peptides", fill = "Peptide type") +
        theme(legend.position = "top")
    })

    plot_pep_prop_obj <- reactive({
      req(peptide_summary())
      peptide_summary() %>%
        dplyr::group_by(Run) %>%
        dplyr::mutate(prop = n / sum(n) * 100) %>%
        ggplot(aes(y = Run, x = prop, fill = type)) +
        geom_bar(stat = "identity", position = "stack", alpha = 0.85) +
        geom_text(
          aes(label = sprintf("%.1f%%", prop)),
          position = position_stack(vjust = 0.5),
          size = if (dplyr::n_distinct(peptide_summary()$Run) > 60) 2.2 else 3,
          color = "white",
          fontface = "bold"
        ) +
        scale_fill_manual(
          values = c(
            "Proteotypic" = pal[["green1"]],
            "Shared" = pal[["red1"]],
            "Not in FASTA" = pal[["not_in"]]
          )
        ) +
        labs(y = NULL, x = "Proportion (%)", fill = "Peptide type") +
        theme(legend.position = "top")
    })

    output$plot_pep_type_count <- renderPlot({
      req(input$fasta_file)
      on.exit(hide_spinner("sp_pc"), add = TRUE)
      plot_pep_count_obj()
    })

    output$plot_pep_type_prop <- renderPlot({
      req(input$fasta_file)
      on.exit(hide_spinner("sp_pp"), add = TRUE)
      plot_pep_prop_obj()
    })

    output$peptide_table <- DT::renderDT(
      {
        req(input$fasta_file, peptide_mapping())
        peptide_mapping() %>%
          dplyr::group_by(Run, type) %>%
          dplyr::summarise(n_peptides = n(), .groups = "drop") %>%
          tidyr::pivot_wider(
            names_from = type,
            values_from = n_peptides,
            values_fill = 0
          ) %>%
          dplyr::rename(Sample = Run) %>%
          DT::datatable(
            rownames = FALSE,
            options = list(pageLength = 20, dom = "tp"),
            class = "cell-border stripe hover"
          )
      },
      server = FALSE
    )

    # ════════════════════════════════════════════════════════════════════════
    # H. PROTEASE SPECIFICITY (SeqLogos)
    # ════════════════════════════════════════════════════════════════════════
    seqlogo_x_scale <- scale_x_continuous(
      breaks = 1:8,
      labels = c("P4", "P3", "P2", "P1", "P1'", "P2'", "P3'", "P4'")
    )

    seqlogo_all_obj <- reactive({
      req(input$fasta_file)
      cw <- cleavage_windows()
      req(nrow(cw) > 0)
      mat <- build_logo_matrix(cw)
      ggseqlogo::ggseqlogo(mat, method = "prob", seq_type = "aa") +
        seqlogo_x_scale +
        labs(
          title = "All Runs — Schechter-Berger P4–P4' Cleavage Specificity",
          x = "Position relative to cleavage site",
          y = "Probability"
        ) +
        theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 14))
    })

    output$seqlogo_all <- renderPlot({
      seqlogo_all_obj()
    })

    seqlogo_perrun_objs <- reactive({
      req(input$fasta_file)
      cw <- cleavage_windows()
      req(nrow(cw) > 0)
      runs <- unique(cw$Run)
      objs <- lapply(runs, function(rn) {
        sub_cw <- dplyr::filter(cw, Run == rn)
        if (nrow(sub_cw) < 10) {
          return(NULL)
        }
        ggseqlogo::ggseqlogo(
          build_logo_matrix(sub_cw),
          method = "prob",
          seq_type = "aa"
        ) +
          seqlogo_x_scale +
          labs(x = "Position (P4–P4')", y = "Probability") +
          theme(plot.title = element_text(hjust = 0.5, face = "bold"))
      })
      names(objs) <- runs
      objs
    })

    output$seqlogo_perrun_ui <- renderUI({
      req(input$fasta_file)
      cw <- cleavage_windows()
      runs <- unique(cw$Run)
      tagList(lapply(seq_along(runs), function(i) {
        fluidRow(box(
          title = paste("Run:", runs[i]),
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          plotOutput(ns(paste0("seqlogo_run_", i)), height = "350px")
        ))
      }))
    })

    observe({
      req(input$fasta_file)
      tryCatch(
        {
          cw <- cleavage_windows()
          req(nrow(cw) > 0)
          runs <- unique(cw$Run)
          for (i in seq_along(runs)) {
            local({
              rn <- runs[i]
              oid <- paste0("seqlogo_run_", i)
              output[[oid]] <- renderPlot({
                req(seqlogo_perrun_objs()[[rn]])
                seqlogo_perrun_objs()[[rn]]
              })
            })
          }
        },
        error = function(e) {
          showNotification(
            paste("Sequence logo error:", e$message),
            type = "error"
          )
        }
      )
    })

    # ════════════════════════════════════════════════════════════════════════
    # H2. iBAQ  (compute_ibaq and helpers live in modules/utils_fasta.r)
    # ════════════════════════════════════════════════════════════════════════
    output$ibaq_banner <- renderUI({
      if (is.null(input$fasta_file)) {
        div(
          class = "plot-placeholder",
          icon("circle-info", style = "margin-right:10px;"),
          "Upload a Protein FASTA file in the sidebar to enable iBAQ calculation."
        )
      }
    })

    # Untransformed iBAQ in long format. Starts from data(), so the sidebar
    # Q-value and QuantUMS filters already apply; compute_ibaq() adds the
    # precursor Q.Value and proteotypic filters on top.
    ibaq_long <- eventReactive(input$run_ibaq, {
      if (is.null(input$report) || is.null(input$fasta_file)) {
        showNotification(
          "Upload a report.parquet and a Protein FASTA to compute iBAQ.",
          type = "warning"
        )
        req(FALSE)
      }
      num <- function(x, default) if (isTruthy(x)) as.integer(x) else default
      min_len <- max(1L, num(input$ibaq_min_len, 6L))
      max_len <- max(min_len, num(input$ibaq_max_len, 30L))
      tryCatch(
        withProgress(message = "Computing iBAQ…", value = 0.3, {
          compute_ibaq(
            data(),
            ibaq_fasta_sequences(fasta_data()),
            intensity_col = input$ibaq_intensity_col,
            proteotypic_only = isTRUE(input$ibaq_proteotypic),
            # PG.MaxLFQ.Quality is controlled by the sidebar slider
            lfq_quality_cutoff = NULL,
            min_peptide_len = min_len,
            max_peptide_len = max_len,
            max_missed_cleavages = min(
              3L,
              max(0L, num(input$ibaq_missed_cleavages, 0L))
            ),
            log2_transform = FALSE,
            output_long = TRUE
          )
        }),
        error = function(e) {
          showNotification(
            paste("iBAQ error:", conditionMessage(e)),
            type = "error",
            duration = 10
          )
          NULL
        }
      )
    })

    ibaq_top_n <- reactive({
      n <- suppressWarnings(as.integer(input$ibaq_top_n))
      if (length(n) == 0 || is.na(n)) 20L else max(1L, min(100L, n))
    })

    # Labels per facet in the ranked-abundance plot; 0 turns labels off
    ibaq_rank_labels <- reactive({
      n <- suppressWarnings(as.integer(input$ibaq_rank_labels))
      if (length(n) == 0 || is.na(n)) 5L else max(0L, min(50L, n))
    })

    # Per-sample rank and relative iBAQ (riBAQ = share of the sample's total
    # iBAQ), with a gene label that falls back to the protein ID.
    ibaq_per_sample <- reactive({
      d <- ibaq_long()
      req(d, nrow(d) > 0)
      labels <- d[!duplicated(d$protein_id), ]
      lab <- labels$protein_id
      if ("Genes" %in% names(labels)) {
        has_gene <- !is.na(labels$Genes) & labels$Genes != ""
        lab[has_gene] <- labels$Genes[has_gene]
      }
      d$label <- make.unique(lab)[match(d$protein_id, labels$protein_id)]
      d %>%
        dplyr::group_by(sample) %>%
        dplyr::mutate(
          riBAQ = iBAQ / sum(iBAQ) * 100,
          rank = dplyr::row_number(dplyr::desc(iBAQ))
        ) %>%
        dplyr::ungroup()
    })

    # Plot aesthetics (facet columns, font size, ggplot2 theme) for iBAQ tab
    ibaq_aesthetics <- reactive({
      ncol_val <- suppressWarnings(as.integer(input$ibaq_facet_ncol %||% 4L))
      if (is.na(ncol_val) || ncol_val < 1L) {
        ncol_val <- 4L
      }
      font_size <- suppressWarnings(as.numeric(input$ibaq_font_size %||% 13))
      if (is.na(font_size) || font_size < 6) {
        font_size <- 13
      }
      theme_name <- input$ibaq_theme %||% "bw"
      list(
        ncol = ncol_val,
        font_size = font_size,
        theme_name = theme_name,
        theme_obj = get_da_theme(theme_name, base_size = font_size)
      )
    })

    # Dynamic pixel heights for the faceted per-sample plots
    ibaq_rank_h <- reactive({
      n <- dplyr::n_distinct(ibaq_per_sample()$sample)
      aes_cfg <- ibaq_aesthetics()
      row_h <- max(260L, as.integer(round(aes_cfg$font_size * 20)))
      max(500L, ceiling(n / aes_cfg$ncol) * row_h)
    })
    ibaq_top_h <- reactive({
      n <- dplyr::n_distinct(ibaq_per_sample()$sample)
      aes_cfg <- ibaq_aesthetics()
      row_px <- max(14L, as.integer(round(aes_cfg$font_size * 1.15)))
      max(500L, ceiling(n / aes_cfg$ncol) * (ibaq_top_n() * row_px + 70L))
    })

    output$ibaq_rank_plot_ui <- renderUI({
      plotOutput(ns("ibaq_rank_plot"), height = paste0(ibaq_rank_h(), "px"))
    })
    output$ibaq_top_plot_ui <- renderUI({
      plotOutput(ns("ibaq_top_plot"), height = paste0(ibaq_top_h(), "px"))
    })

    ibaq_wide <- reactive({
      d <- ibaq_long()
      req(d, nrow(d) > 0)
      if (isTRUE(input$ibaq_log2)) {
        d$iBAQ <- log2(d$iBAQ + 1)
      }
      d %>%
        dplyr::arrange(sample) %>%
        tidyr::pivot_wider(names_from = sample, values_from = iBAQ) %>%
        dplyr::arrange(protein_id)
    })

    output$ibaq_summary <- renderUI({
      d <- ibaq_long()
      req(d)
      n_unmatched <- length(attr(d, "unmatched_proteins"))
      tags$p(
        style = "margin:6px 0 0 0;",
        icon("circle-info"),
        sprintf(
          " iBAQ computed for %s proteins across %s samples.",
          scales::comma(dplyr::n_distinct(d$protein_id)),
          dplyr::n_distinct(d$sample)
        ),
        if (n_unmatched > 0) {
          sprintf(
            " %s protein group(s) were excluded because their Protein.Group ID is not an accession in the FASTA (multi-protein groups, or a FASTA that differs from the search database).",
            scales::comma(n_unmatched)
          )
        }
      )
    })

    ibaq_dist_obj <- reactive({
      d <- ibaq_long()
      req(d, nrow(d) > 0)
      aes_cfg <- ibaq_aesthetics()
      ggplot(d, aes(x = sample, y = log2(iBAQ + 1))) +
        geom_boxplot(fill = pal[["blue2"]], alpha = 0.75) +
        labs(x = NULL, y = "log₂(iBAQ + 1)") +
        aes_cfg$theme_obj +
        theme(
          text = element_text(size = aes_cfg$font_size),
          axis.title = element_text(face = "bold"),
          axis.text = element_text(color = "black", face = "bold"),
          axis.text.x = element_text(angle = 45, hjust = 1)
        )
    })

    ibaq_rank_obj <- reactive({
      s <- ibaq_per_sample()
      aes_cfg <- ibaq_aesthetics()
      ggplot(s, aes(x = rank, y = log2(iBAQ + 1))) +
        geom_point(color = pal[["blue1"]], alpha = 0.6, size = 0.8) +
        ggrepel::geom_text_repel(
          data = dplyr::filter(s, rank <= ibaq_rank_labels()),
          aes(label = label),
          size = max(2, round(aes_cfg$font_size * 0.65 / ggplot2::.pt, 2)),
          max.overlaps = Inf,
          min.segment.length = 0
        ) +
        labs(x = "Protein rank", y = "log₂(iBAQ + 1)") +
        facet_wrap(~sample, ncol = aes_cfg$ncol) +
        aes_cfg$theme_obj +
        theme(
          text = element_text(size = aes_cfg$font_size),
          strip.text = element_text(color = "black", face = "bold"),
          strip.background = element_blank(),
          axis.title = element_text(face = "bold"),
          axis.text = element_text(color = "black", face = "bold")
        )
    })

    ibaq_top_obj <- reactive({
      top <- ibaq_per_sample() %>%
        dplyr::filter(rank <= ibaq_top_n())
      aes_cfg <- ibaq_aesthetics()
      ggplot(
        top,
        aes(y = tidytext::reorder_within(label, riBAQ, sample), x = riBAQ)
      ) +
        geom_col(fill = pal[["blue1"]], alpha = 0.85) +
        tidytext::scale_y_reordered() +
        labs(y = NULL, x = "Relative iBAQ (% of sample total)") +
        facet_wrap(~sample, ncol = aes_cfg$ncol, scales = "free_y") +
        aes_cfg$theme_obj +
        theme(
          text = element_text(size = aes_cfg$font_size),
          strip.text = element_text(color = "black", face = "bold"),
          strip.background = element_blank(),
          axis.title = element_text(face = "bold"),
          axis.text = element_text(color = "black", face = "bold")
        )
    })

    output$ibaq_dist_plot <- renderPlot({
      ibaq_dist_obj()
    })
    output$ibaq_rank_plot <- renderPlot({
      ibaq_rank_obj()
    })
    output$ibaq_top_plot <- renderPlot({
      ibaq_top_obj()
    })

    output$ibaq_table <- DT::renderDT(
      {
        tbl <- ibaq_wide()
        DT::datatable(
          tbl,
          rownames = FALSE,
          filter = "top",
          options = list(pageLength = 20, scrollX = TRUE)
        ) %>%
          DT::formatRound(
            columns = unique(ibaq_long()$sample),
            digits = 2
          )
      },
      server = TRUE
    )

    output$download_ibaq_table <- downloadHandler(
      filename = function() {
        paste0(
          if (isTRUE(input$ibaq_log2)) "log2_" else "",
          "iBAQ_matrix_",
          Sys.Date(),
          ".tsv"
        )
      },
      content = function(file) {
        data.table::fwrite(ibaq_wide(), file = file, sep = "\t", na = "NA")
      }
    )

    output$download_all_ibaq_plots <- downloadHandler(
      filename = function() {
        paste0("QC4DIANN_iBAQ_plots_", Sys.Date(), ".zip")
      },
      content = function(file) {
        td <- tempdir()
        fps <- character()
        save_p <- function(nm, fn, w = 10, h = 8, n = 1L, kind = "standard") {
          fp <- file.path(td, nm)
          tryCatch(
            {
              if (save_plot_obj(fp, fn(), w, h, n = n, kind = kind)) {
                fps <<- c(fps, fp)
              }
            },
            error = function(e) message("Skip ", nm, ": ", conditionMessage(e))
          )
        }

        d_ibaq <- ibaq_long()
        req(d_ibaq, nrow(d_ibaq) > 0)
        aes_cfg <- ibaq_aesthetics()
        samps <- unique(as.character(d_ibaq$sample))
        n_s <- max(1L, length(samps))
        max_lbl <- max(c(10L, nchar(samps)), na.rm = TRUE)
        facet_ncol <- aes_cfg$ncol
        eff_ncol <- min(facet_ncol, n_s)
        eff_nrow <- ceiling(n_s / facet_ncol)
        font_scale <- max(1, aes_cfg$font_size / 13)

        withProgress(message = "Saving plots...", value = 0, {
          save_p(
            "iBAQ_distribution.png",
            function() ibaq_dist_obj(),
            w = max(12, n_s * 0.28 * font_scale + 2.5),
            h = max(8, min(16, 6.0 + max_lbl * 0.07 * font_scale)),
            n = n_s,
            kind = "standard"
          )
          incProgress(1 / 3)
          save_p(
            "iBAQ_ranked_abundance.png",
            function() ibaq_rank_obj(),
            w = max(14, eff_ncol * (3.4 * max(1, font_scale * 0.9)) + 1.5),
            h = max(8, eff_nrow * (3.0 * max(1, font_scale * 0.9)) + 1.5),
            n = n_s,
            kind = "standard"
          )
          incProgress(1 / 3)
          save_p(
            "iBAQ_top_proteins.png",
            function() ibaq_top_obj(),
            w = max(14, eff_ncol * (4.2 * max(1, font_scale * 0.9)) + 1.5),
            h = max(
              8,
              eff_nrow * (ibaq_top_n() * 0.20 * font_scale + 1.2) + 1.5
            ),
            n = n_s,
            kind = "standard"
          )
          incProgress(1 / 3)
        })

        req(length(fps) > 0)
        utils::zip(file, files = fps, flags = "-j")
      },
      contentType = "application/zip"
    )

    # ════════════════════════════════════════════════════════════════════════
    # I. DOWNLOADS
    # ════════════════════════════════════════════════════════════════════════
    output$download_matrix <- downloadHandler(
      filename = function() {
        id_header <- if (is.null(input$id_header)) {
          "Protein.Ids"
        } else {
          input$id_header
        }
        paste0(
          "filtered_protein_matrix_",
          id_header,
          "_",
          Sys.Date(),
          ".tsv"
        )
      },
      content = function(file) {
        id_header <- if (is.null(input$id_header)) {
          "Protein.Ids"
        } else {
          input$id_header
        }
        data.table::fwrite(
          as.data.frame(unique_genes()) %>%
            tibble::rownames_to_column(id_header),
          file = file,
          # Tab-separated: IDs can contain commas (e.g. the yeast gene
          # "ARG5,6"), which would add a field to an unquoted CSV row.
          sep = "\t",
          na = "NA",
          # fwrite()'s default quote = "auto" wraps every character column
          # (including the ID column) in double quotes even when unnecessary;
          # disable quoting so downstream readers get plain, unquoted IDs.
          quote = FALSE
        )
      }
    )

    output$download_qc_plot <- downloadHandler(
      filename = function() {
        paste0("QC4DIANN_", input$qc_plot_select, "_", Sys.Date(), ".png")
      },
      content = function(file) {
        obj <- current_qc_plot_obj()
        req(obj)
        runs <- tryCatch(unique(as.character(data()$Run)), error = function(e) character())
        n_runs <- max(1L, length(runs))
        mat_cols <- tryCatch(colnames(unique_genes()), error = function(e) runs)
        n_mat <- max(1L, length(mat_cols))
        max_lbl <- max(c(10L, nchar(runs), nchar(mat_cols)), na.rm = TRUE)

        dims <- calc_qc_plot_dims(input$qc_plot_select, n_runs, n_mat, max_lbl)
        save_plot_obj(
          file,
          obj,
          w = dims$w,
          h = dims$h,
          n = dims$n,
          kind = dims$kind
        )
      }
    )

    # ── Download All Plots — Interactive Viewer tab (.zip) ──
    output$download_all_viewer_plots <- downloadHandler(
      filename = function() {
        paste0("QC4DIANN_InteractiveViewer_plots_", Sys.Date(), ".zip")
      },
      content = function(file) {
        td <- tempdir()
        fps <- character()
        save_p <- function(nm, fn, w = 10, h = 8, n = 1L, kind = "standard") {
          fp <- file.path(td, nm)
          tryCatch(
            {
              if (save_plot_obj(fp, fn(), w, h, n = n, kind = kind)) {
                fps <<- c(fps, fp)
              }
            },
            error = function(e) message("Skip ", nm, ": ", conditionMessage(e))
          )
        }

        cn <- tryCatch(colnames(unique_genes()), error = function(e) character())
        n_s <- max(1L, length(cn))
        max_lbl <- max(c(10L, nchar(cn)), na.rm = TRUE)

        # N x N heatmaps: scale tile size smoothly so 100x100 remains legible
        tile_in <- if (n_s <= 20) 0.45 else if (n_s <= 50) 0.26 else 0.20
        hm_dim <- max(10, n_s * tile_in + 2.5 + max_lbl * 0.06)
        pca_w <- max(10, min(22, 9 + sqrt(n_s) * 1.1))
        pca_h <- max(8, min(18, 7 + sqrt(n_s) * 0.9))
        ggp_dim <- max(12, n_s * 1.3 + 2.0)
        efa_f <- if (is.null(input$efa_factors)) 6L else as.integer(input$efa_factors)
        efa_w <- max(10, efa_f * 1.4 + 3.0)
        efa_h <- max(8, min(16, 7 + sqrt(n_s) * 0.6))

        withProgress(message = "Saving plots...", value = 0, {
          save_p("cosine_similarity.png", function() cosine_obj(), w = hm_dim, h = hm_dim)
          incProgress(1 / 6)
          save_p("euclidean_distance.png", function() euclidean_obj(), w = hm_dim, h = hm_dim)
          incProgress(1 / 6)
          save_p("jaccard_similarity.png", function() jaccard_obj(), w = hm_dim, h = hm_dim)
          incProgress(1 / 6)
          save_p("PCA.png", function() pca_data(), w = pca_w, h = pca_h)
          incProgress(1 / 6)
          save_p("sample_correlation_matrix.png", function() plot_ggpairs_obj(), w = ggp_dim, h = ggp_dim)
          incProgress(1 / 6)
          save_p("EFA.png", function() plot_efa_obj(), w = efa_w, h = efa_h)
          incProgress(1 / 6)
        })

        req(length(fps) > 0)
        utils::zip(file, files = fps, flags = "-j")
      },
      contentType = "application/zip"
    )

    # ── Download All Plots — Peptide Mapping tab (.zip) ──
    output$download_all_peptide_plots <- downloadHandler(
      filename = function() {
        paste0("QC4DIANN_PeptideMapping_plots_", Sys.Date(), ".zip")
      },
      content = function(file) {
        td <- tempdir()
        fps <- character()
        save_p <- function(nm, fn, w = 10, h = 8, n = 1L, kind = "standard") {
          fp <- file.path(td, nm)
          tryCatch(
            {
              if (save_plot_obj(fp, fn(), w, h, n = n, kind = kind)) {
                fps <<- c(fps, fp)
              }
            },
            error = function(e) message("Skip ", nm, ": ", conditionMessage(e))
          )
        }

        runs <- tryCatch(unique(as.character(data()$Run)), error = function(e) character())
        n_r <- max(1L, length(runs))
        max_lbl <- max(c(10L, nchar(runs)), na.rm = TRUE)
        aa_ncol <- ceiling(sqrt(n_r))
        aa_nrow <- ceiling(n_r / aa_ncol)

        withProgress(message = "Saving plots...", value = 0, {
          if (!is.null(input$fasta_file)) {
            pd_cov <- tryCatch(coverage_plot_data_qc4(), error = function(e) NULL)
            if (
              !is.null(pd_cov) &&
                is.null(pd_cov$error) &&
                !is.null(pd_cov$protein_sequence)
            ) {
              apl <- max(
                10,
                min(200, ifelse(is.na(input$aa_per_line), 50, input$aa_per_line))
              )
              nl <- max(1, ceiling(nchar(pd_cov$protein_sequence) / apl))
              nr_cov <- length(unique(pd_cov$peptides_data$Run))
              cov_w <- max(12, min(28, apl * 0.22 + 2.5))
              cov_h <- max(8, nl * (0.65 + 0.25 * nr_cov) + 2.5)
              save_p(
                "protein_coverage.png",
                function() protein_coverage_grob_obj(),
                w = cov_w,
                h = cov_h
              )
            }
            save_p(
              "aa_frequency.png",
              function() plot_aa_freq_obj(),
              w = max(12, aa_ncol * 4.2 + 1.5),
              h = max(8, aa_nrow * 2.6 + 1.8),
              n = n_r,
              kind = "facet"
            )
            save_p(
              "peptide_type_counts.png",
              function() plot_pep_count_obj(),
              w = max(11, min(20, 8.5 + max_lbl * 0.08)),
              h = max(8, n_r * 0.26 + 2.0),
              n = n_r,
              kind = "hbar"
            )
            save_p(
              "peptide_type_proportions.png",
              function() plot_pep_prop_obj(),
              w = max(11, min(20, 8.5 + max_lbl * 0.08)),
              h = max(8, n_r * 0.26 + 2.0),
              n = n_r,
              kind = "hbar"
            )
          }
          incProgress(1)
        })

        req(length(fps) > 0)
        utils::zip(file, files = fps, flags = "-j")
      },
      contentType = "application/zip"
    )

    # ── Download All Plots — Protease Specificity tab (.zip) ──
    output$download_all_protease_plots <- downloadHandler(
      filename = function() {
        paste0("QC4DIANN_ProteaseSpecificity_plots_", Sys.Date(), ".zip")
      },
      content = function(file) {
        td <- tempdir()
        fps <- character()
        save_p <- function(nm, fn, w = 10, h = 6) {
          fp <- file.path(td, nm)
          tryCatch(
            {
              if (save_plot_obj(fp, fn(), w, h)) fps <<- c(fps, fp)
            },
            error = function(e) message("Skip ", nm, ": ", conditionMessage(e))
          )
        }

        withProgress(message = "Saving plots...", value = 0, {
          if (!is.null(input$fasta_file)) {
            save_p(
              "seqlogo_all_runs.png",
              function() seqlogo_all_obj(),
              w = 12,
              h = 5
            )
            objs <- tryCatch(seqlogo_perrun_objs(), error = function(e) list())
            for (rn in names(objs)) {
              if (!is.null(objs[[rn]])) {
                safe_rn <- gsub("[^A-Za-z0-9_.-]", "_", rn)
                save_p(
                  paste0("seqlogo_", safe_rn, ".png"),
                  function() objs[[rn]],
                  w = 10,
                  h = 5
                )
              }
            }
          }
          incProgress(1)
        })

        req(length(fps) > 0)
        utils::zip(file, files = fps, flags = "-j")
      },
      contentType = "application/zip"
    )

    # ── Tab 5: Modification Diagnostic Downloads ──
    calc_mod_diag_dims <- function() {
      paired <- mod_diag_data()
      n_samp <- max(1L, dplyr::n_distinct(paired$sample_name))
      n_pepts <- max(1L, length(mod_diag_visible_peptides()))
      ncol_md <- if (n_samp <= 4L) {
        2L
      } else {
        min(5L, as.integer(ceiling(sqrt(n_samp / 2))))
      }
      nrows_md <- ceiling(n_samp / ncol_md)
      list(
        w = max(14, ncol_md * 6.5),
        h = max(6, nrows_md * max(2.5, n_pepts * 0.18 + 1.2) + 1.5),
        n = n_samp
      )
    }

    output$download_mod_diag_plot <- downloadHandler(
      filename = function() {
        paste0("mod_diagnostic_", Sys.Date(), ".png")
      },
      content = function(file) {
        obj <- mod_diag_plot_obj()
        req(obj)
        dims <- calc_mod_diag_dims()
        save_plot_obj(file, obj, w = dims$w, h = dims$h, n = dims$n)
      }
    )

    output$download_all_mod_diag_plots <- downloadHandler(
      filename = function() {
        paste0("QC4DIANN_ModDiagnostic_plots_", Sys.Date(), ".zip")
      },
      content = function(file) {
        td <- tempdir()
        fps <- character()
        withProgress(message = "Saving plot...", value = 0, {
          fp <- file.path(td, "mod_diagnostic.png")
          tryCatch(
            {
              obj <- mod_diag_plot_obj()
              dims <- calc_mod_diag_dims()
              if (save_plot_obj(fp, obj, w = dims$w, h = dims$h, n = dims$n)) {
                fps <<- c(fps, fp)
              }
            },
            error = function(e) message("Skip mod_diagnostic.png: ", conditionMessage(e))
          )
          incProgress(1)
        })

        req(length(fps) > 0)
        utils::zip(file, files = fps, flags = "-j")
      },
      contentType = "application/zip"
    )

    # ════════════════════════════════════════════════════════════════════════
    # MODIFICATION DIAGNOSTIC
    # ════════════════════════════════════════════════════════════════════════
    mod_diag_data <- reactive({
      d <- as.data.frame(data())
      req(d, nrow(d) > 0)
      req(all(
        c("Modified.Sequence", "Stripped.Sequence", "RT", "Run") %in% names(d)
      ))

      d_mod <- d |>
        dplyr::filter(Modified.Sequence != Stripped.Sequence) |>
        dplyr::select(Stripped.Sequence, Modified.Sequence, RT, Run) |>
        dplyr::rename(
          peptide = Stripped.Sequence,
          mod_seq = Modified.Sequence,
          rt_mod = RT,
          sample_name = Run
        )

      d_unmod <- d |>
        dplyr::filter(Modified.Sequence == Stripped.Sequence) |>
        dplyr::group_by(Stripped.Sequence, Run) |>
        dplyr::summarise(
          rt_unmod = median(RT, na.rm = TRUE),
          .groups = "drop"
        ) |>
        dplyr::rename(peptide = Stripped.Sequence, sample_name = Run)

      dplyr::inner_join(d_mod, d_unmod, by = c("peptide", "sample_name")) |>
        dplyr::mutate(
          delta_rt = abs(rt_mod - rt_unmod),
          classification = dplyr::if_else(
            delta_rt <= input$rt_tolerance,
            "Suspected Artifact",
            "Sample-Derived"
          )
        )
    })

    # ── Shared table data for DT + plot ──────────────────────────────────────
    mod_diag_table_data <- reactive({
      paired <- mod_diag_data()
      req(paired, nrow(paired) > 0)
      paired |>
        dplyr::select(
          sample_name,
          peptide,
          mod_seq,
          rt_unmod,
          rt_mod,
          delta_rt,
          classification
        ) |>
        dplyr::arrange(dplyr::desc(delta_rt))
    })

    # ── Peptides visible in the DT (respects user filter + sort) ─────────────
    mod_diag_visible_peptides <- reactive({
      tbl <- mod_diag_table_data()
      n_plot <- max(1L, as.integer(input$n_peptides_plot %||% 30L))
      row_idx <- input$mod_diag_table_rows_all # NULL until DT renders
      if (is.null(row_idx)) {
        idx <- seq_len(min(n_plot, nrow(tbl)))
      } else {
        idx <- row_idx[seq_len(min(n_plot, length(row_idx)))]
      }
      unique(tbl$peptide[idx])
    })

    mod_diag_plot_obj <- reactive({
      paired <- mod_diag_data()
      req(paired, nrow(paired) > 0)

      vis_peptides <- mod_diag_visible_peptides()
      req(length(vis_peptides) > 0)

      plot_data <- paired |>
        dplyr::filter(peptide %in% vis_peptides) |>
        dplyr::mutate(
          peptide = factor(peptide, levels = rev(vis_peptides))
        )
      req(nrow(plot_data) > 0)

      n_samp <- dplyr::n_distinct(plot_data$sample_name)
      ncol_md <- if (n_samp <= 4L) {
        2L
      } else {
        min(5L, as.integer(ceiling(sqrt(n_samp / 2))))
      }

      ggplot(plot_data, aes(y = peptide)) +
        geom_segment(
          aes(
            x = rt_unmod,
            xend = rt_mod,
            yend = peptide,
            color = classification
          ),
          linewidth = 0.7
        ) +
        geom_point(aes(x = rt_unmod), color = "grey50", size = 2) +
        geom_point(aes(x = rt_mod, color = classification), size = 2.5) +
        scale_color_manual(
          values = c(
            "Suspected Artifact" = "#e74c3c",
            "Sample-Derived" = "#2ecc71"
          ),
          name = "Classification"
        ) +
        labs(
          title = "RT shift profile \u2014 modified vs unmodified",
          x = "Retention time (min)",
          y = "Peptide sequence (stripped)",
          caption = paste0(
            "\u0394RT threshold: ",
            input$rt_tolerance,
            " min | Artifact if |\u0394RT| \u2264 threshold"
          )
        ) +
        facet_wrap(~sample_name, ncol = ncol_md, scales = "free") +
        theme_bw() +
        theme(
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          axis.text.y = element_text(size = 7, face = "bold", color = "black"),
          axis.text.x = element_text(face = "bold", color = "black"),
          axis.title = element_text(size = 12, face = "bold"),
          strip.background = element_blank(),
          strip.text = element_text(color = "black", face = "bold"),
          panel.border = element_rect(color = "black", fill = NA),
          legend.position = "bottom",
          legend.text = element_text(size = 12, face = "bold"),
          legend.title = element_text(size = 12, face = "bold"),
          plot.caption = element_text(size = 12, face = "bold")
        )
    })

    output$mod_diag_plot_ui <- renderUI({
      paired <- tryCatch(mod_diag_data(), error = function(e) NULL)
      hide_spinner("sp_moddiag")
      if (is.null(paired) || nrow(paired) == 0) {
        return(tags$p(
          style = "color:#adb5bd;text-align:center;padding:20px;",
          "No paired modified/unmodified peptides found. Load data and ensure it contains 'Modified.Sequence', 'Stripped.Sequence', and 'RT' columns."
        ))
      }
      n_samples <- dplyr::n_distinct(paired$sample_name)
      dynamic_h <- max(400L, min(n_samples * 500L, 2000L))
      plotOutput(ns("mod_diag_plot"), height = paste0(dynamic_h, "px"))
    })

    output$mod_diag_plot <- renderPlot({
      mod_diag_plot_obj()
    })

    output$mod_diag_table <- DT::renderDT(
      {
        tbl <- mod_diag_table_data()
        DT::datatable(
          tbl,
          rownames = FALSE,
          filter = "top",
          options = list(pageLength = 20, scrollX = TRUE)
        ) |>
          DT::formatRound(
            columns = c("rt_unmod", "rt_mod", "delta_rt"),
            digits = 3
          )
      },
      server = TRUE
    )
    # ── Embedded 3D Protein Structure & Peptide Coverage Viewer ──────────────
    diann_3d_records <- reactive({
      req(data())
      d <- as.data.frame(data())
      if (nrow(d) == 0L || !all(c("Protein.Ids", "Stripped.Sequence") %in% names(d))) {
        return(NULL)
      }
      cls <- if ("Proteotypic" %in% names(d)) {
        ifelse(!is.na(d$Proteotypic) & d$Proteotypic != 0, "Proteotypic", "Shared")
      } else {
        ifelse(!is.na(d$Protein.Ids) & grepl(";", d$Protein.Ids, fixed = TRUE), "Shared", "Proteotypic")
      }
      smp <- if ("Run" %in% names(d)) as.character(d$Run) else rep("All", nrow(d))
      dt <- data.table::data.table(
        protein_ids = as.character(d$Protein.Ids),
        peptide = as.character(d$Stripped.Sequence),
        classification = cls,
        sample = smp
      )
      as.data.frame(dt[
        !is.na(peptide) & nzchar(peptide),
        .(count = .N, classification = if (any(classification == "Proteotypic")) "Proteotypic" else "Shared"),
        by = .(protein_ids, peptide, sample)
      ])
    })

    Protein3D_server(
      "prot3d",
      records_r = diann_3d_records,
      fasta_seqs_r = reactive({
        if (is.null(input$fasta_file)) NULL else fasta_data()
      }),
      fasta_headers_r = reactive({
        if (is.null(input$fasta_file)) NULL else names(fasta_data())
      }),
      external_protein_r = reactive(input$selected_protein),
      external_sample_r = reactive(input$selected_sample_psv),
      de_novo = FALSE,
      embedded = TRUE
    )
  })
}
