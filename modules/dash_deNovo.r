## ============================================================
## dash_deNovo.r  —  Casanovo de novo results viewer
##
## Architecture:
##   deNovo_sidebar_ui(id)  → sidebar controls
##   deNovo_body_ui(id)     → tab panels + plots
##   deNovo_ui(id)          → tagList(sidebar, body)  [for convenience]
##   deNovo_server(id)      → module server
##
## Standalone: run as shinyApp at the bottom.
## Embed in proteOmni: source this file, then call
##   deNovo_sidebar_ui("dnv")  in the sidebar
##   deNovo_body_ui("dnv")     in the body
##   deNovo_server("dnv")      in the server
## ============================================================

# ── Libraries ────────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(shiny)
  library(shinydashboard)
  library(shinyjs)
  library(dplyr)
  library(tidyr)
  library(stringr)
  library(ggplot2)
  library(ggseqlogo)
  library(readr)
  library(tibble)
  library(ggpointdensity)
  library(viridis)
  library(colourpicker)
  library(DT)
  library(arrow)
  library(data.table)
  library(NGLVieweR)
})

if (!exists("Fasta_sidebar_ui", mode = "function")) {
  for (.uf in c("modules/utils_fasta.r", "utils_fasta.r")) {
    if (file.exists(.uf)) {
      source(.uf)
      break
    }
  }
}

# ── Ingestion settings ────────────────────────────────────────────────────────
## Number of text lines parsed per chunk when streaming an .mztab to parquet.
DN_CHUNK_LINES <- 200000L
## Cache format version (bump whenever derived columns change; v3 computes
## geometric mean over opt_global_aa_scores / opt_ms_run[1]_aa_scores).
DN_CACHE_VERSION <- 3L
## Max rows materialised for the interactive PSM table.
DN_TABLE_MAX_ROWS <- 50000L
## Columns needed by the plotting code (kept narrow to limit memory use).
DN_PLOT_COLS <- c(
  "filename",
  "score",
  "aa_score_mean",
  "peptide_length",
  "charge",
  "mz_error",
  "retention_time",
  "mod_name",
  "is_modified",
  "gravy",
  "pI",
  "MW",
  "stripped_sequence"
)
DN_NUMERIC_COLS <- c(
  "PSM_ID",
  "search_engine_score[1]",
  "retention_time",
  "charge",
  "exp_mass_to_charge",
  "calc_mass_to_charge"
)

# ── Helper functions ──────────────────────────────────────────────────────────

## Strip modification annotations from the sequence.
## Handles:
##   "[Carbamyl]-ELDDLEALVERR" → "ELDDLEALVERR"
##   "THM+15.995ELGGK"         → "THMELGGK"
##   "WGEAGAEYVVESTGVFTTM[Oxidation]EK" → "WGEAGAEYVVESTGVFTTMEK"
strip_sequence <- function(seq) {
  s <- as.character(seq)
  s <- sub("^\\[.*?\\]-?", "", s)
  s <- gsub("\\[.*?\\]", "", s)
  s <- gsub("[+-][0-9]+\\.?[0-9]*", "", s)
  s <- gsub("[^A-Z]", "", s)
  s
}

## Clean modification names from mzTab format (vectorised):
## "19-Oxidation (M):UNIMOD:35,3-Carbamyl:UNIMOD:5" → "Oxidation (M); Carbamyl"
## "null" / NA                                      → NA
parse_mod_names <- function(x) {
  x <- as.character(x)
  x[!is.na(x) & str_trim(x) %in% c("null", "NULL", "")] <- NA_character_
  x <- str_replace_all(x, "(^|,)\\s*[0-9]+-", "\\1") # strip position prefix
  x <- str_replace_all(x, ":UNIMOD:[^,]*", "") # strip UNIMOD suffix
  str_trim(str_replace_all(x, ",\\s*", "; "))
}

## Geometric mean of the per-residue scores in opt_global_aa_scores /
## opt_ms_run[1]_aa_scores (consistent with the official Casanovo GUI).
mean_aa_scores <- function(x) {
  out <- rep(NA_real_, length(x))
  ok <- !is.na(x) & nzchar(trimws(x))
  if (any(ok)) {
    cleaned <- gsub("\\[|\\]", "", x[ok])
    out[ok] <- vapply(
      str_split(cleaned, "[,;[:space:]]+"),
      function(s) {
        s <- s[nzchar(s)]
        if (!length(s)) {
          return(NA_real_)
        }
        v <- suppressWarnings(as.numeric(s))
        v <- v[is.finite(v)]
        if (!length(v)) {
          return(NA_real_)
        }
        if (any(v <= 0)) {
          return(0)
        }
        exp(mean(log(v)))
      },
      numeric(1)
    )
  }
  out[is.nan(out)] <- NA_real_
  out
}

## Vectorised Kyte–Doolittle GRAVY (utils_fasta::GRAVY is scalar-only)
gravy_vec <- function(seq) {
  hi <- c(
    A = 1.8,
    R = -4.5,
    N = -3.5,
    D = -3.5,
    C = 2.5,
    Q = -3.5,
    E = -3.5,
    G = -0.4,
    H = -3.2,
    I = 4.5,
    L = 3.8,
    K = -3.9,
    M = 1.9,
    F = 2.8,
    P = -1.6,
    S = -0.8,
    T = -0.7,
    W = -0.9,
    Y = -1.3,
    V = 4.2
  )
  counts <- lapply(names(hi), function(aa) str_count(seq, fixed(aa)))
  n_res <- Reduce(`+`, counts)
  total <- Reduce(`+`, Map(`*`, counts, hi))
  out <- total / n_res
  out[is.na(seq) | n_res == 0] <- NA_real_
  out
}


## Map ms_run[i] → sample name from the MTD "ms_run[i]-location" entries.
## "file:///I:/.../THP1_M2_global_3.mzML" → c("ms_run[1]" = "THP1_M2_global_3")
## Supported extensions: .mzML, .mgf, .mzXML, .raw, .d (optionally .gz)
ms_run_sample_names <- function(meta) {
  loc <- meta[grepl("^ms_run\\[[0-9]+\\]-location$", meta$key), , drop = FALSE]
  if (!nrow(loc)) {
    return(character(0))
  }
  ids <- sub("-location$", "", loc$key)
  path <- sub("^file:/+", "", loc$value)
  path <- vapply(path, utils::URLdecode, character(1), USE.NAMES = FALSE)
  # Normalise Windows separators; basename() drops any trailing slash (.d folders)
  fname <- basename(gsub("\\\\", "/", path))
  sample <- sub(
    "\\.(mzml|mgf|mzxml|raw|d)(\\.gz)?$",
    "",
    fname,
    ignore.case = TRUE
  )
  setNames(sample, ids)
}

## Parse MTD lines → data.frame(key, value)
parse_mtd_lines <- function(mtd) {
  if (!length(mtd)) {
    return(data.frame(key = character(0), value = character(0)))
  }
  parts <- str_split_fixed(mtd, "\t", n = 3)
  data.frame(key = parts[, 2], value = parts[, 3], stringsAsFactors = FALSE)
}

## Type-convert one chunk of raw PSM strings and add the derived columns.
## `psm` is an all-character data.frame with PSH column names; `run_names`
## is the ms_run[i] → sample lookup from ms_run_sample_names().
dn_derive_psm <- function(psm, run_names, mztab_file) {
  for (col in intersect(DN_NUMERIC_COLS, names(psm))) {
    psm[[col]] <- suppressWarnings(as.numeric(psm[[col]]))
  }
  for (col in setdiff(DN_NUMERIC_COLS, names(psm))) {
    psm[[col]] <- NA_real_
  }
  # Support Casanovo >= 5.2 (opt_global_aa_scores), legacy Casanovo <= 5.1
  # (opt_ms_run[1]_aa_scores), and bare aa_scores columns.
  if (!"opt_global_aa_scores" %in% names(psm)) {
    aa_col <- which(names(psm) == "opt_ms_run[1]_aa_scores")
    if (!length(aa_col)) {
      aa_col <- grep("aa_scores$", names(psm), ignore.case = TRUE)[1]
    }
    if (length(aa_col) && !is.na(aa_col)) {
      psm$opt_global_aa_scores <- psm[[aa_col]]
    }
  }
  for (col in c(
    "sequence",
    "modifications",
    "opt_global_aa_scores",
    "spectra_ref"
  )) {
    if (!col %in% names(psm)) {
      psm[[col]] <- NA_character_
    }
  }

  psm <- psm |>
    mutate(across(
      where(is.character),
      ~ if_else(. %in% c("null", "NULL", ""), NA_character_, .)
    ))

  score_col <- which(names(psm) == "search_engine_score[1]")
  if (!length(score_col)) {
    score_col <- grep("search_engine_score", names(psm))[1]
  }
  if (!length(score_col) || is.na(score_col)) {
    stop(paste(
      "Cannot find search_engine_score column. Available columns:",
      paste(names(psm), collapse = ", ")
    ))
  }
  names(psm)[score_col] <- "score"

  psm |>
    mutate(
      stripped_sequence = strip_sequence(sequence),
      peptide_length = nchar(stripped_sequence),
      mz_error = exp_mass_to_charge - calc_mass_to_charge,
      mod_name = parse_mod_names(modifications),
      is_modified = !is.na(mod_name),
      aa_score_mean = mean_aa_scores(opt_global_aa_scores),
      gravy = gravy_vec(stripped_sequence),
      pI = as.numeric(calculate_pI(stripped_sequence)),
      MW = as.numeric(calculate_MW(stripped_sequence)),
      # Link each PSM to its original input file via spectra_ref ("ms_run[9]:...")
      ms_run = str_extract(spectra_ref, "^ms_run\\[[0-9]+\\]"),
      sample_name = unname(run_names[ms_run]),
      mztab_file = mztab_file,
      # Facet/group by the original input file (ms_run) when available;
      # fall back to the .mztab name if the location is missing
      filename = if_else(is.na(sample_name), mztab_file, sample_name)
    )
}

## Where to place the parquet cache for a results directory: a hidden folder
## next to the .mztab files when writable, otherwise the session tempdir.
## Override with options(proteOmni.deNovo_parquet_dir = "/path").
dn_parquet_root <- function(dir_path) {
  opt <- getOption("proteOmni.deNovo_parquet_dir", NULL)
  if (!is.null(opt)) {
    return(opt)
  }
  if (file.access(dir_path, mode = 2) == 0) {
    file.path(dir_path, ".proteOmni_parquet")
  } else {
    file.path(tempdir(), "deNovo_parquet")
  }
}

## Stream a Casanovo .mztab file into a chunked parquet dataset.
##
## The file is never fully loaded: it is read `chunk_lines` lines at a time,
## MTD rows are collected as metadata, and each block of PSM rows is typed,
## annotated (dn_derive_psm) and written to <out_dir>/part-NNNNN.parquet.
## A manifest.rds (metadata + ingestion summary) is written alongside so a
## later call with the same unchanged source file reuses the cache.
##
## Returns list(metadata = data.frame(key, value), summary = 1-row tibble,
##              parquet_dir = <out_dir>)
mztab_to_parquet <- function(
  path,
  out_dir,
  chunk_lines = DN_CHUNK_LINES,
  progress = NULL,
  force = FALSE
) {
  mztab_file <- str_extract(basename(path), "^[^\\.]+")
  src_size <- file.size(path)
  src_mtime <- file.mtime(path)
  manifest_path <- file.path(out_dir, "manifest.rds")

  # ── Reuse cache if the source is unchanged ────────────────────────────────
  if (!force && file.exists(manifest_path)) {
    man <- tryCatch(readRDS(manifest_path), error = function(e) NULL)
    parts <- list.files(out_dir, pattern = "^part-.*\\.parquet$")
    if (
      !is.null(man) &&
        length(parts) > 0 &&
        identical(man$cache_version, DN_CACHE_VERSION) &&
        identical(man$source_size, src_size) &&
        isTRUE(abs(as.numeric(man$source_mtime) - as.numeric(src_mtime)) < 1)
    ) {
      man$summary$cached <- TRUE
      return(list(
        metadata = man$metadata,
        summary = man$summary,
        parquet_dir = out_dir
      ))
    }
  }

  # ── Fresh conversion ──────────────────────────────────────────────────────
  if (dir.exists(out_dir)) {
    unlink(list.files(
      out_dir,
      full.names = TRUE,
      all.files = TRUE,
      no.. = TRUE
    ))
  }
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

  t0 <- Sys.time()
  con <- file(path, open = "r")
  on.exit(close(con), add = TRUE)

  mtd_lines <- character(0)
  cols <- NULL
  run_names <- character(0)
  schema <- NULL
  n_lines <- 0L
  n_psm <- 0L
  n_parts <- 0L
  bytes_seen <- 0

  write_chunk <- function(psm_lines) {
    if (!length(psm_lines) || is.null(cols)) {
      return(invisible())
    }
    mat <- str_split_fixed(psm_lines, "\t", n = length(cols))
    psm <- as.data.frame(mat, stringsAsFactors = FALSE)
    colnames(psm) <- cols
    psm$row_type <- NULL
    psm <- dn_derive_psm(psm, run_names, mztab_file)

    tbl <- if (is.null(schema)) {
      t <- arrow::as_arrow_table(psm)
      schema <<- t$schema
      t
    } else {
      arrow::as_arrow_table(psm, schema = schema)
    }
    n_parts <<- n_parts + 1L
    n_psm <<- n_psm + nrow(psm)
    arrow::write_parquet(
      tbl,
      file.path(out_dir, sprintf("part-%05d.parquet", n_parts))
    )
  }

  repeat {
    lines <- readLines(con, n = chunk_lines, warn = FALSE)
    if (!length(lines)) {
      break
    }
    bytes_seen <- bytes_seen + sum(nchar(lines, type = "bytes")) + length(lines)
    n_lines <- n_lines + length(lines)
    lines <- sub("\r$", "", lines)
    prefix <- substr(lines, 1, 3)

    mtd_new <- lines[prefix == "MTD"]
    if (length(mtd_new)) {
      mtd_lines <- c(mtd_lines, mtd_new)
      run_names <- ms_run_sample_names(parse_mtd_lines(mtd_lines))
    }

    if (is.null(cols)) {
      psh <- lines[prefix == "PSH"]
      if (length(psh)) {
        cols <- strsplit(psh[1], "\t")[[1]]
        cols[1] <- "row_type"
      }
    }

    write_chunk(lines[prefix == "PSM"])

    if (is.function(progress)) {
      progress(
        min(0.99, bytes_seen / max(src_size, 1)),
        sprintf("%s: %s PSMs", basename(path), format(n_psm, big.mark = ","))
      )
    }
  }

  meta <- parse_mtd_lines(mtd_lines)
  elapsed <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  parquet_size <- sum(file.size(list.files(
    out_dir,
    pattern = "\\.parquet$",
    full.names = TRUE
  )))

  summary <- tibble::tibble(
    mztab_file = mztab_file,
    source_path = path,
    source_size_mb = round(src_size / 1024^2, 1),
    n_lines = n_lines,
    n_mtd = nrow(meta),
    n_psm = n_psm,
    n_ms_runs = length(run_names),
    n_columns = if (is.null(cols)) 0L else length(cols) - 1L,
    n_chunks = n_parts,
    parquet_size_mb = round(parquet_size / 1024^2, 1),
    elapsed_s = round(elapsed, 1),
    cached = FALSE,
    parquet_dir = out_dir
  )

  saveRDS(
    list(
      cache_version = DN_CACHE_VERSION,
      source_path = path,
      source_size = src_size,
      source_mtime = src_mtime,
      metadata = meta,
      summary = summary,
      created = Sys.time()
    ),
    manifest_path
  )

  list(metadata = meta, summary = summary, parquet_dir = out_dir)
}

## Open all converted parts as one lazy arrow Dataset (nothing is loaded
## into memory until collect()).
open_psm_dataset <- function(parquet_dirs) {
  files <- list.files(
    parquet_dirs,
    pattern = "^part-.*\\.parquet$",
    full.names = TRUE
  )
  if (!length(files)) {
    return(NULL)
  }
  arrow::open_dataset(files, format = "parquet", unify_schemas = TRUE)
}

## Row count of a Dataset or lazy arrow query
dn_nrow <- function(q) {
  if (is.null(q)) {
    return(0L)
  }
  if (inherits(q, "Dataset")) {
    return(nrow(q))
  }
  q |> summarise(n = n()) |> collect() |> pull(n)
}

prep_seqlogo <- function(seqs, width) {
  seqs <- seqs[!is.na(seqs) & nchar(seqs) >= width]
  seqs <- substr(seqs, 1, width)
  seqs[grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", seqs)]
}

theme_dn <- function(...) {
  theme_bw(...) +
    theme(
      plot.title = element_text(size = 15, face = "bold", hjust = 0.5),
      axis.text = element_text(face = "bold", color = "black"),
      axis.title = element_text(size = 12, face = "bold"),
      legend.title = element_text(size = 12, face = "bold", hjust = 0.5),
      legend.title.position = "top",
      strip.background = element_blank(),
      strip.text = element_text(color = "black", face = "bold"),
      panel.border = element_rect(color = "black", fill = NA)
    )
}

sp_wrap <- function(sid, ui_el) {
  div(
    class = "plot-wrap",
    tags$div(
      class = "spinner-overlay",
      id = sid,
      icon("spinner", class = "fa-spin")
    ),
    ui_el
  )
}

# ═══════════════════════════════════════════════════════════════════════════════
# MODULE — SIDEBAR UI
# ═══════════════════════════════════════════════════════════════════════════════
deNovo_sidebar_ui <- function(id) {
  ns <- NS(id)
  tagList(
    tags$div(
      style = "padding:12px 16px 4px;color:#ffffff;font-size:11px;font-weight:700;text-transform:uppercase;letter-spacing:1px;",
      icon("fingerprint"),
      " Casanovo de Novo"
    ),
    tags$div(
      style = "padding: 0 16px; margin-bottom: 12px;",
      textInput(
        ns("mztab_dir"),
        "Path to results directory:",
        placeholder = "/path/to/mztab_files/"
      ),
      actionButton(
        ns("load_dir_btn"),
        "Load Directory",
        icon = icon("folder-open"),
        class = "btn-primary",
        style = "width:80%;"
      )
    ),
    sliderInput(
      ns("score_filter"),
      "Min Casanovo score",
      min = -1,
      max = 1,
      value = -1,
      step = 0.01
    ),
    sliderInput(
      ns("aa_score_filter"),
      "Min geometric mean AA score",
      min = 0,
      max = 1,
      value = 0,
      step = 0.01
    ),
    sliderInput(
      ns("rt_tolerance"),
      "ΔRT artifact threshold (min)",
      min = 0,
      max = 5,
      value = 0.5,
      step = 0.1
    ),
    colourpicker::colourInput(
      ns("plot_color"),
      "Plot colour",
      value = "#2980b9"
    ),
    tags$hr(style = "border-color:#2d3741;margin:6px 0;"),
    tags$div(
      style = "padding:4px 16px;color:#adb5bd;font-size:11px;font-weight:700;text-transform:uppercase;letter-spacing:1px;",
      "SeqLogo options"
    ),
    numericInput(
      ns("nterm_width"),
      "N-terminus width (AA)",
      value = 5,
      min = 2,
      max = 15
    ),
    numericInput(
      ns("cterm_width"),
      "C-terminus width (AA)",
      value = 5,
      min = 2,
      max = 15
    ),
    tags$hr(style = "border-color:#2d3741;margin:6px 0;"),
    selectInput(
      ns("plot_select"),
      "Select Graphic",
      choices = c(
        "Score distribution" = "plot_score",
        "Geometric mean AA-score distribution" = "plot_aa_score",
        "Peptide length distribution" = "plot_length",
        "Charge state distribution" = "plot_charge",
        "m/z error (exp − calc)" = "plot_mz_error",
        "Score vs geometric mean AA score" = "plot_score_vs_aa",
        "Number of retained PSMs vs. score threshold" = "plot_elbow",
        "Retention time vs. m/z error" = "plot_rt_mz_error",
        "Retention time vs. PSM count" = "plot_rt_density",
        "Modifications summary" = "plot_mods",
        "Modified vs Unmodified PSMs" = "plot_mod_pie",
        "GRAVY (Grand Average of Hydropathy)" = "plot_gravy",
        "Isoelectric Point (pI) distribution" = "plot_pi",
        "Median score by peptide length" = "plot_score_length",
        "m/z error vs Casanovo score" = "plot_mz_score",
        "Amino acid frequencies" = "plot_aa_freq",
        "N-terminus SeqLogo" = "plot_nterm",
        "C-terminus SeqLogo" = "plot_cterm",
        "N:C-terminus co-occurrence probability" = "plot_cooccurrence"
      )
    ),
    actionButton(
      ns("run_plot"),
      "Plot Selected Graphic",
      icon = icon("chart-bar"),
      class = "btn-primary",
      style = "width:80%;margin-bottom:8px;"
    ),
    div(
      style = "padding:0 8px;",
      downloadButton(
        ns("download_plot"),
        "⬇ Download Plot (.png)",
        class = "dl-btn",
        style = "width:100%;text-align:left;"
      )
    ),
    Fasta_sidebar_ui(ns("fasta"), show_missed_cleavages = FALSE)
  )
}

# ═══════════════════════════════════════════════════════════════════════════════
# MODULE — BODY UI
# ═══════════════════════════════════════════════════════════════════════════════
deNovo_body_ui <- function(id) {
  ns <- NS(id)
  tagList(
    tabsetPanel(
      id = ns("tabs"),
      type = "tabs",

      # ── Overview ─────────────────────────────────────────────────────────────
      # ── Interactive Plot Viewer ──────────────────────────────────────────────
      tabPanel(
        "Interactive Plot Viewer",
        fluidRow(column(
          12,
          div(
            id = ns("meta_box"),
            style = "background:#1a2332;border:1px solid #2d3741;border-radius:6px;padding:16px;margin:12px 0;",
            h5(
              style = "color:#7fb3d5;margin:0 0 8px 0;font-weight:700;",
              icon("circle-info"),
              " Casanovo Run Summary"
            ),
            uiOutput(ns("metadata_ui")),
            uiOutput(ns("ingest_ui"))
          )
        )),
        fluidRow(infoBoxOutput(ns("info_box"), width = 12)),
        fluidRow(
          box(
            title = "Dynamic Plot View",
            status = "primary",
            solidHeader = TRUE,
            width = 12,
            collapsible = TRUE,
            sp_wrap(ns("spi_main"), uiOutput(ns("dynamic_plot_ui")))
          )
        )
      ),

      # ── PSM Table ────────────────────────────────────────────────────────────
      tabPanel(
        "PSM Table",
        fluidRow(column(
          12,
          div(
            style = "margin:12px 0;",
            DT::dataTableOutput(ns("psm_table"))
          )
        ))
      ),

      # ── 3D Protein Viewer ────────────────────────────────────────────────────
      tabPanel(
        "3D Protein Viewer",
        Protein3D_ui(ns("prot3d"), embedded = FALSE, de_novo = TRUE)
      )
    )
  )
}

## Convenience wrapper (sidebar + body together) for minimal integrations
deNovo_ui <- function(id) {
  tagList(deNovo_sidebar_ui(id), deNovo_body_ui(id))
}

# ═══════════════════════════════════════════════════════════════════════════════
# MODULE — SERVER
# ═══════════════════════════════════════════════════════════════════════════════
deNovo_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    ns <- session$ns
    spin_ids <- paste0("sp", sprintf("%02d", 1:16))
    show_all <- function() lapply(spin_ids, function(s) shinyjs::show(id = s))
    hide_sp <- function(s) shinyjs::hide(id = s)
    rh <- function(fn, sid) {
      on.exit(hide_sp(sid), add = TRUE)
      fn()
    }

    # ── Load raw data (stream .mztab → parquet, keep only a lazy handle) ────────
    ## PSMs are never held in memory as a whole. Each .mztab is converted to a
    ## chunked parquet dataset (cached next to the source); `parquet_dirs` is the
    ## only thing kept here, and every consumer queries it lazily via arrow.
    raw_data_rv <- reactiveValues(
      parquet_dirs = NULL,
      metadata = NULL,
      ingest = NULL,
      stats = NULL,
      version = 0L
    )

    observeEvent(input$load_dir_btn, {
      dir_path <- trimws(input$mztab_dir)
      if (dir_path == "" || !dir.exists(dir_path)) {
        showNotification("Please enter a valid directory path.", type = "error")
        return()
      }
      show_all()
      withProgress(message = "Converting mzTab → parquet...", value = 0, {
        mz_files <- list.files(
          dir_path,
          pattern = "\\.mztab$",
          full.names = TRUE,
          recursive = TRUE
        )
        if (length(mz_files) == 0) {
          showNotification(
            "No .mztab files found in the directory.",
            type = "warning"
          )
          setProgress(1)
          hide_sp("spall")
          return()
        }

        pq_root <- dn_parquet_root(dir_path)
        n <- length(mz_files)
        all_meta <- ingest <- list()
        pq_dirs <- character(0)

        for (i in seq_along(mz_files)) {
          fpath <- mz_files[i]
          fname <- str_extract(basename(fpath), "^[^\\.]+")
          base <- (i - 1) / n
          prog <- function(frac, msg) {
            setProgress(base + frac / n, detail = msg)
          }

          res <- tryCatch(
            mztab_to_parquet(
              fpath,
              out_dir = file.path(pq_root, fname),
              progress = prog
            ),
            error = function(e) {
              showNotification(
                paste0(
                  "Failed to convert ",
                  basename(fpath),
                  ": ",
                  conditionMessage(e)
                ),
                type = "error",
                duration = 10
              )
              NULL
            }
          )
          if (is.null(res)) {
            next
          }
          if (res$summary$n_psm > 0) {
            pq_dirs <- c(pq_dirs, res$parquet_dir)
          }
          if (!is.null(res$metadata) && nrow(res$metadata)) {
            res$metadata$filename <- fname
            all_meta[[fname]] <- res$metadata
          }
          ingest[[fname]] <- res$summary
        }

        if (length(pq_dirs) > 0) {
          setProgress(0.99, detail = "Computing slider ranges...")
          ds <- open_psm_dataset(pq_dirs)
          st <- ds |>
            summarise(
              n = n(),
              score_min = min(score, na.rm = TRUE),
              score_max = max(score, na.rm = TRUE),
              aa_max = max(aa_score_mean, na.rm = TRUE),
              n_files = n_distinct(filename)
            ) |>
            collect()
          raw_data_rv$parquet_dirs <- pq_dirs
          raw_data_rv$metadata <- bind_rows(all_meta)
          raw_data_rv$ingest <- bind_rows(ingest)
          raw_data_rv$stats <- st
          raw_data_rv$version <- raw_data_rv$version + 1L
        } else {
          raw_data_rv$parquet_dirs <- NULL
          raw_data_rv$metadata <- NULL
          raw_data_rv$ingest <- bind_rows(ingest)
          raw_data_rv$stats <- NULL
          showNotification(
            "No PSM rows found in the .mztab files.",
            type = "warning"
          )
        }
        setProgress(1)
      })
    })

    ## Lazy arrow Dataset over every converted part (all files).
    raw_ds <- reactive({
      req(raw_data_rv$parquet_dirs)
      raw_data_rv$version
      open_psm_dataset(raw_data_rv$parquet_dirs)
    })

    # ── Update slider ranges once files are converted ───────────────────────────
    observeEvent(raw_data_rv$stats, {
      st <- raw_data_rv$stats
      req(st)
      if (is.finite(st$score_min) && is.finite(st$score_max)) {
        sc_lo <- floor(st$score_min * 100) / 100
        sc_hi <- ceiling(st$score_max * 100) / 100
        updateSliderInput(
          session,
          "score_filter",
          min = sc_lo,
          max = sc_hi,
          value = sc_lo
        )
      }
      if (is.finite(st$aa_max)) {
        updateSliderInput(
          session,
          "aa_score_filter",
          max = ceiling(st$aa_max * 100) / 100
        )
      }
    })

    # ── Filtered PSM data ───────────────────────────────────────────────────────
    data_q <- reactive({
      ds <- raw_ds()
      req(ds)
      ds |>
        filter(
          is.na(score) | score >= input$score_filter,
          is.na(aa_score_mean) | aa_score_mean >= input$aa_score_filter
        )
    })

    data <- reactive({
      q <- data_q()
      cols <- intersect(DN_PLOT_COLS, names(q))
      q |>
        select(all_of(cols)) |>
        collect()
    })

    meta <- reactive({
      req(raw_data_rv$metadata)
      raw_data_rv$metadata
    })

    # ── Ingestion summary (what was converted, from where, how big) ─────────────
    output$ingest_ui <- renderUI({
      ing <- raw_data_rv$ingest
      req(ing, nrow(ing) > 0)
      th_style <- "padding:3px 8px;color:#7fb3d5;font-weight:bold;text-align:left;border-bottom:1px solid #2d3741;"
      td_style <- "padding:3px 8px;"
      hdr <- c(
        "mzTab file",
        "Source (MB)",
        "PSMs",
        "MS runs",
        "Columns",
        "Chunks",
        "Parquet (MB)",
        "Time (s)",
        "Cache"
      )
      rows <- lapply(seq_len(nrow(ing)), function(i) {
        r <- ing[i, ]
        tags$tr(
          style = if (i %% 2 == 0) "background:#1e2d3d;" else "",
          tags$td(style = td_style, r$mztab_file),
          tags$td(style = td_style, format(r$source_size_mb, big.mark = ",")),
          tags$td(style = td_style, format(r$n_psm, big.mark = ",")),
          tags$td(style = td_style, r$n_ms_runs),
          tags$td(style = td_style, r$n_columns),
          tags$td(style = td_style, r$n_chunks),
          tags$td(style = td_style, format(r$parquet_size_mb, big.mark = ",")),
          tags$td(style = td_style, r$elapsed_s),
          tags$td(
            style = td_style,
            if (isTRUE(r$cached)) "reused" else "converted"
          )
        )
      })
      tot_psm <- sum(ing$n_psm, na.rm = TRUE)
      tagList(
        tags$details(
          open = NA,
          tags$summary(
            style = "color:#7fb3d5;cursor:pointer;font-size:11px;font-weight:700;margin-top:8px;",
            paste0(
              "▶ Ingestion summary (",
              nrow(ing),
              " file",
              if (nrow(ing) != 1) "s" else "",
              ", ",
              format(tot_psm, big.mark = ","),
              " PSMs, ",
              format(sum(ing$source_size_mb), big.mark = ","),
              " MB → ",
              format(sum(ing$parquet_size_mb), big.mark = ","),
              " MB parquet)"
            )
          ),
          tags$table(
            style = "font-size:10px;color:#adb5bd;margin-top:6px;border-collapse:collapse;width:100%;",
            tags$thead(tags$tr(lapply(hdr, function(h) {
              tags$th(style = th_style, h)
            }))),
            tags$tbody(rows)
          ),
          tags$p(
            style = "font-size:10px;color:#6c7a89;margin:6px 0 0 0;",
            "Parquet cache: ",
            tags$code(dirname(ing$parquet_dir[1]))
          )
        )
      )
    })

    # ── Metadata box UI ─────────────────────────────────────────────────────────
    output$metadata_ui <- renderUI({
      m <- meta()
      req(m)
      m <- m |> filter(filename == unique(m$filename)[1])
      key_map <- c(
        "mzTab-version" = "mzTab version",
        "mzTab-mode" = "Mode",
        "description" = "Description",
        "software[1]" = "Software",
        "psm_search_engine_score[1]" = "Score type",
        "fixed_mod[1]" = "Fixed mods",
        "variable_mod[1]" = "Variable mods"
      )
      badge_style <- "background:#243447;border:1px solid #2d3741;border-radius:4px;padding:4px 10px;font-size:11px;color:#e0e0e0;margin:3px;"
      badges <- lapply(names(key_map), function(k) {
        v <- m$value[m$key == k]
        if (!length(v) || is.na(v) || v == "") {
          return(NULL)
        }
        tags$span(
          style = badge_style,
          tags$b(style = "color:#7fb3d5;", key_map[k], ": "),
          v
        )
      })

      sk <- m$key[startsWith(m$key, "software[1]-setting")]
      sv <- m$value[startsWith(m$key, "software[1]-setting")]
      settings_el <- if (length(sk)) {
        tags$details(
          tags$summary(
            style = "color:#7fb3d5;cursor:pointer;font-size:11px;font-weight:700;margin-top:8px;",
            paste0("▶ Model settings (", length(sk), " parameters)")
          ),
          tags$table(
            style = "font-size:10px;color:#adb5bd;margin-top:6px;border-collapse:collapse;width:100%;",
            lapply(seq_along(sk), function(i) {
              tags$tr(
                style = if (i %% 2 == 0) "background:#1e2d3d;" else "",
                tags$td(
                  style = "padding:2px 8px;color:#7fb3d5;font-weight:bold;min-width:220px;",
                  sub("\\s*=.*$", "", sv[i])
                ),
                tags$td(
                  style = "padding:2px 8px;",
                  sub("^[^=]+=\\s*", "", sv[i])
                )
              )
            })
          )
        )
      } else {
        NULL
      }

      tagList(div(style = "display:flex;flex-wrap:wrap;", badges), settings_el)
    })

    # ── Info box ────────────────────────────────────────────────────────────────
    output$info_box <- renderInfoBox({
      # Both counts run in arrow; no rows are pulled into R here
      total <- dn_nrow(raw_ds())
      n <- dn_nrow(data_q())
      pct <- if (total > 0) round(n / total * 100, 1) else 0
      infoBox(
        "PSM Filter",
        paste0(
          format(n, big.mark = ","),
          " / ",
          format(total, big.mark = ","),
          " PSMs  (",
          pct,
          "%)  |  score ≥ ",
          input$score_filter,
          "  |  geom. mean AA score ≥ ",
          input$aa_score_filter
        ),
        icon = icon("filter"),
        color = "black"
      )
    })

    # ── PLOTS ───────────────────────────────────────────────────────────────────

    # ── Dynamic plot height ───────────────────────────────────────────────
    dn_plot_h <- reactive({
      d <- data()
      n <- dplyr::n_distinct(d$filename)
      max(400L, ceiling(n / 3L) * 350L)
    })

    output$dynamic_plot_ui <- renderUI({
      req(data())
      plotOutput(ns("dynamic_plot_out"), height = paste0(dn_plot_h(), "px"))
    })

    # ── Dispatch plot on button click ─────────────────────────────────────────
    observeEvent(input$run_plot, {
      shinyjs::show(id = "spi_main")
    })

    current_plot <- eventReactive(
      input$run_plot,
      {
        switch(
          input$plot_select,
          plot_score = plot_score_obj(),
          plot_aa_score = plot_aa_score_obj(),
          plot_length = plot_length_obj(),
          plot_charge = plot_charge_obj(),
          plot_mz_error = plot_mz_error_obj(),
          plot_score_vs_aa = plot_score_vs_aa_obj(),
          plot_elbow = plot_elbow_obj(),
          plot_rt_mz_error = plot_rt_mz_error_obj(),
          plot_rt_density = plot_rt_density_obj(),
          plot_mods = plot_mods_obj(),
          plot_mod_pie = plot_mod_pie_obj(),
          plot_gravy = plot_gravy_obj(),
          plot_pi = plot_pi_obj(),
          plot_score_length = plot_score_length_obj(),
          plot_mz_score = plot_mz_score_obj(),
          plot_aa_freq = plot_aa_freq_obj(),
          plot_nterm = plot_nterm_obj(),
          plot_cterm = plot_cterm_obj(),
          plot_cooccurrence = plot_cooccurrence_obj()
        )
      },
      ignoreNULL = TRUE
    )

    output$dynamic_plot_out <- renderPlot({
      on.exit(shinyjs::hide(id = "spi_main"), add = TRUE)
      current_plot()
    })

    plot_score_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      ggplot(d, aes(x = score)) +
        geom_histogram(
          bins = 80,
          fill = input$plot_color,
          color = "black",
          alpha = 0.85
        ) +
        geom_vline(
          xintercept = input$score_filter,
          color = "red",
          linetype = "dashed",
          linewidth = 0.8
        ) +
        labs(
          title = "Casanovo score distribution",
          x = "Casanovo Score",
          y = "Count",
          caption = "Red line = current filter threshold"
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn()
    })

    plot_aa_score_obj <- reactive({
      d <- data() |> dplyr::filter(is.finite(aa_score_mean))
      if (nrow(d) == 0) {
        return(
          ggplot() +
            annotate(
              "text",
              x = 0.5,
              y = 0.5,
              label = "Per-residue AA scores not available",
              color = "gray40",
              size = 5
            ) +
            theme_void()
        )
      }
      med_aa <- round(median(d$aa_score_mean, na.rm = TRUE), 3)
      q10 <- round(quantile(d$aa_score_mean, 0.10, na.rm = TRUE), 3)
      interp <- dplyr::case_when(
        med_aa >= 0.9 ~ "high-confidence (most residues well-predicted)",
        med_aa >= 0.7 ~ "moderate confidence (some residues uncertain)",
        TRUE ~ "low confidence (many ambiguous residue predictions)"
      )
      ggplot(d, aes(x = aa_score_mean)) +
        geom_histogram(
          bins = 60,
          fill = input$plot_color,
          color = "black",
          alpha = 0.85
        ) +
        geom_vline(
          xintercept = input$aa_score_filter,
          color = "red",
          linetype = "dashed",
          linewidth = 0.8
        ) +
        geom_vline(
          xintercept = med_aa,
          color = "orange",
          linetype = "dotted",
          linewidth = 0.8
        ) +
        annotate(
          "text",
          x = med_aa,
          y = Inf,
          vjust = 1.5,
          hjust = -0.1,
          label = paste0("median=", med_aa),
          color = "orange",
          size = 3.5,
          fontface = "bold"
        ) +
        labs(
          title = "Geometric mean per-residue AA score",
          x = "Geometric mean AA score (per PSM)",
          y = "Count",
          caption = paste0(
            "Each PSM receives one score per predicted amino acid (opt_global_aa_scores); ",
            "this plot shows the geometric mean across residues in each peptide.\n",
            "Interpretation: scores near 1 = high model confidence; scores near 0 = uncertain prediction.\n",
            "Median = ",
            med_aa,
            " → ",
            interp,
            ".  ",
            "10th percentile = ",
            q10,
            " (filter threshold removes the lowest-scoring PSMs)."
          )
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn() +
        theme(
          plot.caption = element_text(
            size = 10,
            color = "gray40",
            hjust = 0
          )
        )
    })

    plot_length_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      len_range <- range(d$peptide_length, na.rm = TRUE)
      ggplot(d, aes(x = peptide_length)) +
        geom_histogram(
          bins = len_range[2] - len_range[1] + 1,
          fill = input$plot_color,
          color = "black",
          alpha = 0.85
        ) +
        scale_x_continuous(breaks = seq(0, 100, 5)) +
        labs(
          title = "Peptide length distribution",
          x = "Length (AA)",
          y = "Count"
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn()
    })

    plot_charge_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      d |>
        dplyr::count(filename, charge) |>
        mutate(charge = factor(charge)) |>
        ggplot(aes(x = charge, y = n, fill = charge)) +
        geom_col(color = "black", show.legend = FALSE) +
        geom_text(
          aes(label = n),
          vjust = -0.4,
          fontface = "bold",
          size = 4.5
        ) +
        scale_fill_viridis_d(option = "D") +
        labs(
          title = "Charge state distribution",
          x = "Charge (z)",
          y = "Count"
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn()
    })

    plot_mz_error_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      ggplot(d, aes(x = mz_error)) +
        geom_histogram(
          bins = 80,
          fill = input$plot_color,
          color = "black",
          alpha = 0.85
        ) +
        geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
        labs(
          title = "m/z error distribution",
          x = "m/z error in Da (exp m/z − calc m/z)",
          y = "Count",
          caption = "Distribution centred at 0 indicates good mass accuracy"
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn()
    })

    plot_score_vs_aa_obj <- reactive({
      d <- data() |> dplyr::filter(is.finite(score), is.finite(aa_score_mean))
      if (nrow(d) == 0) {
        return(
          ggplot() +
            annotate(
              "text",
              x = 0.5,
              y = 0.5,
              label = "Per-residue AA scores not available",
              color = "gray40",
              size = 5
            ) +
            theme_void()
        )
      }
      ggplot(d, aes(x = score, y = aa_score_mean)) +
        ggpointdensity::geom_pointdensity(size = 0.4, alpha = 0.6) +
        viridis::scale_color_viridis(option = "plasma", name = "Density") +
        geom_smooth(
          method = "lm",
          se = FALSE,
          color = "red",
          linetype = "dashed",
          linewidth = 0.8
        ) +
        labs(
          title = "Casanovo score vs geometric mean AA score",
          x = "Casanovo score",
          y = "Geometric mean per-residue AA score"
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn() +
        theme(
          legend.position = "bottom",
          legend.key.width = unit(1.5, "cm"),
          legend.key.height = unit(0.25, "cm")
        )
    })

    plot_elbow_obj <- reactive({
      # Unfiltered curve; only two columns are materialised
      d_raw <- raw_ds() |>
        dplyr::filter(!is.na(score)) |>
        dplyr::select(filename, score) |>
        collect()
      if (nrow(d_raw) < 10) {
        return(
          ggplot() +
            theme_void()
        )
      }

      df_list <- lapply(unique(d_raw$filename), function(fname) {
        sub_d <- d_raw[d_raw$filename == fname, ]
        if (nrow(sub_d) == 0) {
          return(NULL)
        }
        scores <- sort(sub_d$score, decreasing = TRUE)
        df_c <- data.frame(
          Score_Threshold = scores,
          PSMs_Retained = seq_along(scores),
          filename = fname
        )
        if (nrow(df_c) > 500) {
          idx <- round(seq(1, nrow(df_c), length.out = 500))
          df_c <- df_c[idx, ]
        }
        df_c
      })
      df_curve <- do.call(rbind, df_list)
      if (is.null(df_curve) || nrow(df_curve) == 0) {
        return(
          ggplot() +
            theme_void()
        )
      }

      ggplot(df_curve, aes(x = Score_Threshold, y = PSMs_Retained)) +
        geom_line(color = input$plot_color, linewidth = 1.2) +
        geom_vline(
          xintercept = input$score_filter,
          color = "red",
          linetype = "dashed",
          linewidth = 1
        ) +
        labs(
          title = "Number of retained PSMs vs. Casanovo score threshold",
          x = "Minimum Casanovo score threshold",
          y = "Number of retained PSMs",
          caption = "Red dashed line marks the current score filter threshold."
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn()
    })

    plot_rt_mz_error_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      if (!"retention_time" %in% names(d) || all(is.na(d$retention_time))) {
        return(
          ggplot() +
            annotate(
              "text",
              x = 0.5,
              y = 0.5,
              label = "Retention time not available",
              color = "gray40"
            ) +
            theme_void()
        )
      }
      ggplot(d, aes(x = retention_time, y = mz_error)) +
        ggpointdensity::geom_pointdensity(size = 0.5, alpha = 0.5) +
        viridis::scale_color_viridis(option = "plasma", name = "Density") +
        geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
        geom_smooth(
          method = "gam",
          formula = y ~ s(x, bs = "cs"),
          se = TRUE,
          color = "white",
          linetype = "dashed",
          linewidth = 0.8
        ) +
        labs(
          title = "Retention time vs. m/z error",
          x = "Retention time",
          y = "m/z error in Da (exp − calc)"
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn() +
        theme(
          legend.position = "bottom",
          legend.key.width = unit(1.5, "cm")
        )
    })

    plot_rt_density_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      if (!"retention_time" %in% names(d) || all(is.na(d$retention_time))) {
        return(
          ggplot() +
            annotate(
              "text",
              x = 0.5,
              y = 0.5,
              label = "Retention time not available",
              color = "gray40"
            ) +
            theme_void()
        )
      }
      ggplot(d, aes(x = retention_time)) +
        geom_histogram(
          bins = 80,
          fill = input$plot_color,
          color = "black",
          alpha = 0.85
        ) +
        labs(
          title = "PSM count along LC gradient",
          x = "Retention time",
          y = "Count"
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn()
    })

    plot_mods_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      mod_df <- d |>
        dplyr::filter(!is.na(mod_name)) |>
        tidyr::separate_rows(mod_name, sep = "; ") |>
        dplyr::count(filename, mod_name)
      if (!nrow(mod_df)) {
        return(
          ggplot() +
            annotate(
              "text",
              x = 0.5,
              y = 0.5,
              label = "No modifications in filtered PSMs",
              size = 5,
              color = "gray50"
            ) +
            theme_void()
        )
      }

      ggplot(mod_df, aes(x = n, y = reorder(mod_name, n))) +
        geom_col(fill = input$plot_color, color = "black") +
        geom_text(
          aes(label = n),
          hjust = -0.1,
          fontface = "bold",
          size = 4
        ) +
        scale_x_continuous(expand = expansion(mult = c(0, 0.15))) +
        labs(title = "Modification summary", x = "Count", y = NULL) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn()
    })

    plot_mod_pie_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      d |>
        dplyr::mutate(
          status = ifelse(is_modified, "Modified", "Unmodified")
        ) |>
        dplyr::count(filename, status) |>
        dplyr::group_by(filename) |>
        dplyr::mutate(
          pct = round(n / sum(n) * 100, 1),
          lbl = paste0(status, "\n", n, " (", pct, "%)")
        ) |>
        ggplot(aes(x = "", y = n, fill = status)) +
        geom_col(color = "black", width = 0.5) +
        geom_text(
          aes(label = lbl),
          position = position_stack(vjust = 0.5),
          fontface = "bold",
          size = 5,
          color = "white"
        ) +
        scale_fill_manual(
          values = c(Modified = "#e67e22", Unmodified = "#2980b9")
        ) +
        coord_polar("y") +
        labs(title = "Modified vs unmodified PSMs") +
        facet_wrap(~filename, ncol = 3) +
        theme_void() +
        theme(
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          legend.position = "none"
        )
    })

    plot_gravy_obj <- reactive({
      d <- data() |> filter(!is.na(gravy))
      if (nrow(d) == 0) {
        return(
          ggplot() +
            annotate(
              "text",
              x = 0.5,
              y = 0.5,
              label = "GRAVY not available",
              color = "gray40",
              size = 5
            ) +
            theme_void()
        )
      }
      med_g <- round(median(d$gravy, na.rm = TRUE), 3)
      pct_pos <- round(mean(d$gravy > 0, na.rm = TRUE) * 100, 1)
      pct_neg <- round(mean(d$gravy < 0, na.rm = TRUE) * 100, 1)
      pct_amp <- round(mean(abs(d$gravy) <= 0.3, na.rm = TRUE) * 100, 1)
      pop_label <- dplyr::case_when(
        pct_pos > 60 ~ paste0(
          "predominantly HYDROPHOBIC (",
          pct_pos,
          "% GRAVY > 0)"
        ),
        pct_neg > 60 ~ paste0(
          "predominantly HYDROPHILIC (",
          pct_neg,
          "% GRAVY < 0)"
        ),
        pct_amp > 40 ~ paste0(
          "AMPHIPATHIC tendency (",
          pct_amp,
          "% within −0.3/+0.3)"
        ),
        TRUE ~ paste0(
          "mixed population (hydrophobic: ",
          pct_pos,
          "%, hydrophilic: ",
          pct_neg,
          "%)"
        )
      )
      ggplot(d, aes(x = gravy, fill = after_stat(x))) +
        geom_histogram(bins = 50, color = "black") +
        scale_fill_viridis_c(option = "C", name = "GRAVY") +
        geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
        geom_vline(
          xintercept = med_g,
          color = "orange",
          linetype = "dotted",
          linewidth = 0.9
        ) +
        annotate(
          "text",
          x = med_g,
          y = Inf,
          vjust = 1.5,
          hjust = ifelse(med_g >= 0, -0.1, 1.1),
          label = paste0("median=", med_g),
          color = "orange",
          size = 3.5,
          fontface = "bold"
        ) +
        labs(
          title = "GRAVY distribution",
          x = "GRAVY index",
          y = "Count",
          caption = paste0(
            "Positive = hydrophobic | Negative = hydrophilic | ~0 = amphipathic\n",
            "Population: ",
            pop_label,
            "."
          )
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn() +
        theme(
          legend.position = "bottom",
          legend.key.width = unit(2, "cm"),
          legend.key.height = unit(0.25, "cm"),
          plot.caption = element_text(
            size = 10,
            color = "gray30",
            hjust = 0
          )
        )
    })

    plot_pi_obj <- reactive({
      d <- data() |> filter(!is.na(pI))
      if (nrow(d) == 0) {
        return(
          ggplot() +
            annotate(
              "text",
              x = 0.5,
              y = 0.5,
              label = "pI not available",
              color = "gray40",
              size = 5
            ) +
            theme_void()
        )
      }
      plot_2d_gel(
        d,
        pi_col = "pI",
        mw_col = "MW",
        title = "Virtual 2D Gel",
        facet_col = "filename"
      ) +
        theme(
          legend.position = "bottom",
          legend.key.width = unit(2, "cm"),
          legend.key.height = unit(0.25, "cm")
        )
    })

    plot_score_length_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      d |>
        filter(!is.na(peptide_length)) |>
        group_by(filename, peptide_length) |>
        summarise(
          med = median(score, na.rm = TRUE),
          n = n(),
          .groups = "drop"
        ) |>
        ggplot(aes(x = peptide_length, y = med, size = n)) +
        geom_point(color = input$plot_color, alpha = 0.8) +
        geom_smooth(
          method = "loess",
          se = TRUE,
          color = "red",
          linetype = "dashed",
          linewidth = 0.8,
          show.legend = FALSE
        ) +
        scale_size_continuous(name = "# PSMs") +
        labs(
          title = "Median score by peptide length",
          x = "Peptide length (AA)",
          y = "Median Casanovo score"
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn() +
        theme(legend.position = "bottom")
    })

    plot_mz_score_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      ggplot(d, aes(x = score, y = mz_error)) +
        ggpointdensity::geom_pointdensity(size = 0.5, alpha = 0.5) +
        viridis::scale_color_viridis(option = "plasma", name = "Density") +
        geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
        labs(
          title = "m/z error vs Casanovo score",
          x = "Casanovo score",
          y = "m/z error in Da (exp − calc)"
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn() +
        theme(
          legend.position = "bottom",
          legend.key.width = unit(1.5, "cm"),
          legend.key.height = unit(0.25, "cm")
        )
    })

    plot_nterm_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      w <- max(2, min(15, input$nterm_width))
      seq_lst <- split(d$stripped_sequence, d$filename)
      seq_lst <- lapply(seq_lst, function(s) prep_seqlogo(s, w))
      seq_lst <- seq_lst[sapply(seq_lst, length) >= 5]

      if (length(seq_lst) == 0) {
        return(
          ggplot() +
            annotate(
              "text",
              x = 0.5,
              y = 0.5,
              label = "Not enough sequences for SeqLogo",
              size = 5,
              color = "gray50"
            ) +
            theme_dn()
        )
      }

      ggseqlogo::ggseqlogo(
        lapply(seq_lst, function(x) substr(x, 1, w)),
        method = "bits",
        seq_type = "AA"
      ) +
        labs(
          title = paste0("N-terminus SeqLogo (first ", w, " AA)"),
          x = "Position from N-terminus",
          y = "Bits"
        ) +
        theme_bw() +
        theme(
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          axis.text = element_text(
            size = 10,
            face = "bold",
            color = "black"
          ),
          axis.title = element_text(size = 11, face = "bold")
        )
    })

    plot_cterm_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      w <- max(2, min(15, input$cterm_width))
      seq_lst <- split(d$stripped_sequence, d$filename)
      seq_lst <- lapply(seq_lst, function(seqs) {
        seqs <- seqs[!is.na(seqs) & nchar(seqs) >= w]
        cseqs <- substr(seqs, nchar(seqs) - w + 1, nchar(seqs))
        cseqs[grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", cseqs)]
      })
      seq_lst <- seq_lst[sapply(seq_lst, length) >= 5]

      if (length(seq_lst) == 0) {
        return(
          ggplot() +
            annotate(
              "text",
              x = 0.5,
              y = 0.5,
              label = "Not enough sequences for SeqLogo",
              size = 5,
              color = "gray50"
            ) +
            theme_void()
        )
      }

      ggseqlogo::ggseqlogo(seq_lst, method = "bits", seq_type = "AA") +
        labs(
          title = paste0("C-terminus SeqLogo (last ", w, " AA)"),
          x = paste0("Position (1 = AA at position -", w, " from C-term)"),
          y = "Bits"
        ) +
        theme_bw() +
        theme(
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          axis.text = element_text(
            size = 10,
            face = "bold",
            color = "black"
          ),
          axis.title = element_text(size = 11, face = "bold")
        )
    })

    plot_cooccurrence_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
      aas <- c(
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
      td <- d |>
        filter(!is.na(stripped_sequence), nchar(stripped_sequence) >= 1) |>
        mutate(
          N_aa = substr(stripped_sequence, 1, 1),
          C_aa = substr(
            stripped_sequence,
            nchar(stripped_sequence),
            nchar(stripped_sequence)
          )
        ) |>
        filter(N_aa %in% aas, C_aa %in% aas)
      req(nrow(td) > 0)

      hd <- td |>
        dplyr::count(filename, N_aa, C_aa) |>
        group_by(filename) |>
        mutate(Probability = n / sum(n)) |>
        ungroup() |>
        tidyr::complete(
          filename,
          N_aa = aas,
          C_aa = aas,
          fill = list(Probability = 0)
        ) |>
        mutate(
          N_terminus = factor(N_aa, levels = aas),
          C_terminus = factor(C_aa, levels = aas)
        )

      ggplot(hd, aes(x = C_terminus, y = N_terminus, fill = Probability)) +
        geom_tile(color = "white", linewidth = 0.15) +
        scale_fill_gradient2(
          low = "white",
          mid = "#B8E6D9",
          high = "#1BB99A",
          midpoint = max(hd$Probability) / 2,
          name = "Probability"
        ) +
        labs(
          title = "N:C-terminus co-occurrence",
          x = "C-terminus AA",
          y = "N-terminus AA"
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_minimal(base_size = 11) +
        theme(
          plot.title = element_text(size = 14, hjust = 0.5, face = "bold"),
          axis.text = element_text(
            size = 10,
            face = "bold",
            color = "black"
          ),
          axis.title = element_text(size = 12, face = "bold"),
          legend.title = element_text(size = 10, face = "bold"),
          legend.title.position = "top",
          legend.key.height = unit(0.25, "cm"),
          legend.key.width = unit(1, "cm"),
          legend.position = "bottom",
          panel.border = element_rect(color = "black", fill = NA)
        ) +
        coord_fixed()
    })

    plot_aa_freq_obj <- reactive({
      d <- data()
      req(nrow(d) > 0)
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

      obs_df <- lapply(unique(d$filename), function(fname) {
        sub_d <- d[d$filename == fname, ]
        pep_aa <- paste0(
          sub_d$stripped_sequence[!is.na(sub_d$stripped_sequence)],
          collapse = ""
        )
        if (nchar(pep_aa) == 0) {
          return(NULL)
        }

        tc <- table(strsplit(pep_aa, "")[[1]])
        tc <- tc[names(tc) %in% base_aas]

        freq <- as.data.frame(
          tc / sum(tc, na.rm = TRUE) * 100,
          stringsAsFactors = FALSE
        )
        colnames(freq) <- c("AA", "Frequency")

        missing_aas <- setdiff(base_aas, freq$AA)
        if (length(missing_aas) > 0) {
          freq <- rbind(
            freq,
            data.frame(
              AA = missing_aas,
              Frequency = 0,
              stringsAsFactors = FALSE
            )
          )
        }
        freq$filename <- fname
        freq
      })

      obs_freq <- do.call(rbind, obs_df)
      if (is.null(obs_freq) || nrow(obs_freq) == 0) {
        return(
          ggplot() +
            annotate(
              "text",
              x = 0.5,
              y = 0.5,
              label = "Not enough sequences",
              color = "gray50",
              size = 5
            ) +
            theme_void()
        )
      }

      obs_freq$AA <- factor(obs_freq$AA, levels = base_aas)

      ggplot(obs_freq, aes(x = AA, y = Frequency)) +
        geom_col(fill = input$plot_color, color = "black", alpha = 0.85) +
        labs(
          title = "Amino acid frequencies (identified peptides)",
          x = "Amino acid",
          y = "Frequency (%)"
        ) +
        facet_wrap(~filename, ncol = 3) +
        theme_dn()
    })

    # ── PSM Table ────────────────────────────────────────────────────────────────
    output$psm_table <- DT::renderDataTable({
      n_total <- dn_nrow(data_q())
      req(n_total > 0)

      # Only the first DN_TABLE_MAX_ROWS filtered rows are materialised
      d_show <- data_q() |>
        head(DN_TABLE_MAX_ROWS) |>
        collect() |>
        dplyr::mutate(across(where(is.numeric), ~ round(., 4)))
      caption <- if (n_total > DN_TABLE_MAX_ROWS) {
        htmltools::tags$caption(
          style = "caption-side:top;text-align:left;color:#e67e22;",
          sprintf(
            "Showing the first %s of %s filtered PSMs.",
            format(DN_TABLE_MAX_ROWS, big.mark = ","),
            format(n_total, big.mark = ",")
          )
        )
      } else {
        NULL
      }
      DT::datatable(
        d_show,
        caption = caption,
        options = list(
          scrollX = TRUE,
          pageLength = 25,
          dom = "Bfrtip",
          buttons = c("copy", "csv", "excel")
        ),
        rownames = FALSE,
        filter = "top",
        extensions = "Buttons",
        class = "cell-border stripe hover"
      )
    })

    # ── Download handler ─────────────────────────────────────────────────────────
    output$download_plot <- downloadHandler(
      filename = function() paste0("deNovo_plots_", Sys.Date(), ".zip"),
      content = function(file) {
        td <- tempdir()
        d <- data()
        n_files <- dplyr::n_distinct(d$filename)
        dl_h <- max(12, ceiling(n_files / 3L) * 6L)
        fps <- character()
        save_p <- function(nm, fn, w = 16, h = dl_h) {
          fp <- file.path(td, nm)
          tryCatch(
            {
              ggsave(fp, fn(), width = w, height = h, dpi = 300, bg = "white")
              fps <<- c(fps, fp)
            },
            error = function(e) message("Skip: ", nm)
          )
        }
        withProgress("Saving plots...", value = 0, {
          save_p("01_score.png", function() {
            ggplot(d, aes(x = score)) +
              geom_histogram(
                bins = 80,
                fill = input$plot_color,
                color = "black"
              ) +
              labs(title = "Score distribution", x = "Score", y = "Count") +
              facet_wrap(~filename, ncol = 3) +
              theme_dn()
          })
          incProgress(1 / 18)
          save_p("02_aa_score.png", function() {
            td <- d |> dplyr::filter(is.finite(aa_score_mean))
            if (nrow(td) == 0) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "Per-residue AA scores not available"
                  ) +
                  theme_void()
              )
            }
            ggplot(td, aes(x = aa_score_mean)) +
              geom_histogram(
                bins = 60,
                fill = input$plot_color,
                color = "black"
              ) +
              labs(
                title = "Geometric mean AA-score distribution",
                x = "Geometric mean AA score",
                y = "Count"
              ) +
              facet_wrap(~filename, ncol = 3) +
              theme_dn()
          })
          incProgress(1 / 18)
          save_p("03_length.png", function() {
            ggplot(d, aes(x = peptide_length)) +
              geom_histogram(
                bins = 30,
                fill = input$plot_color,
                color = "black"
              ) +
              labs(
                title = "Peptide length distribution",
                x = "Length (AA)",
                y = "Count"
              ) +
              facet_wrap(~filename, ncol = 3) +
              theme_dn()
          })
          incProgress(1 / 18)
          save_p("04_charge.png", function() {
            d |>
              dplyr::count(filename, charge) |>
              mutate(charge = factor(charge)) |>
              ggplot(aes(x = charge, y = n, fill = charge)) +
              geom_col(color = "black", show.legend = FALSE) +
              scale_fill_viridis_d(option = "D") +
              labs(
                title = "Charge state distribution",
                x = "Charge",
                y = "Count"
              ) +
              facet_wrap(~filename, ncol = 3) +
              theme_dn()
          })
          incProgress(1 / 18)
          save_p("05_mz_error.png", function() {
            ggplot(d, aes(x = mz_error)) +
              geom_histogram(
                bins = 80,
                fill = input$plot_color,
                color = "black"
              ) +
              geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
              labs(
                title = "m/z error distribution",
                x = "Exp − Calc m/z (Da)",
                y = "Count"
              ) +
              facet_wrap(~filename, ncol = 3) +
              theme_dn()
          })
          incProgress(1 / 18)
          save_p("06_score_vs_aa.png", function() {
            td <- d |> dplyr::filter(is.finite(score), is.finite(aa_score_mean))
            if (nrow(td) == 0) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "Per-residue AA scores not available"
                  ) +
                  theme_void()
              )
            }
            ggplot(td, aes(x = score, y = aa_score_mean)) +
              ggpointdensity::geom_pointdensity(size = 0.4, alpha = 0.6) +
              viridis::scale_color_viridis(option = "plasma") +
              labs(
                title = "Score vs geometric mean AA score",
                x = "Score",
                y = "Geometric mean AA score"
              ) +
              facet_wrap(~filename, ncol = 3) +
              theme_dn() +
              theme(legend.position = "bottom")
          })
          incProgress(1 / 18)
          save_p("07_rt_mz_error.png", function() {
            if (
              !"retention_time" %in% names(d) || all(is.na(d$retention_time))
            ) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "No retention time"
                  ) +
                  theme_void()
              )
            }
            ggplot(d, aes(x = retention_time, y = mz_error)) +
              ggpointdensity::geom_pointdensity() +
              viridis::scale_color_viridis(option = "plasma") +
              geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
              labs(
                title = "Retention time vs. m/z error",
                x = "RT",
                y = "m/z error (Da)"
              ) +
              facet_wrap(~filename, ncol = 3) +
              theme_dn()
          })
          incProgress(1 / 18)
          save_p("08_rt_density.png", function() {
            if (
              !"retention_time" %in% names(d) || all(is.na(d$retention_time))
            ) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "No retention time"
                  ) +
                  theme_void()
              )
            }
            ggplot(d, aes(x = retention_time)) +
              geom_histogram(
                bins = 80,
                fill = input$plot_color,
                color = "black"
              ) +
              labs(title = "PSM count along RT", x = "RT", y = "Count") +
              facet_wrap(~filename, ncol = 3) +
              theme_dn()
          })
          incProgress(1 / 18)
          save_p("09_mods.png", function() {
            mod_df <- d |>
              filter(!is.na(mod_name)) |>
              separate_rows(mod_name, sep = "; ") |>
              dplyr::count(filename, mod_name)
            if (!nrow(mod_df)) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "No modifications"
                  ) +
                  theme_void()
              )
            }
            ggplot(mod_df, aes(x = n, y = reorder(mod_name, n))) +
              geom_col(fill = input$plot_color, color = "black") +
              geom_text(aes(label = n), hjust = -0.1) +
              labs(title = "Modification summary", x = "Count", y = NULL) +
              facet_wrap(~filename, ncol = 3) +
              theme_dn()
          })
          incProgress(1 / 18)
          save_p("10_mod_pie.png", function() {
            d |>
              mutate(status = ifelse(is_modified, "Modified", "Unmodified")) |>
              dplyr::count(filename, status) |>
              ggplot(aes(x = "", y = n, fill = status)) +
              geom_col(color = "black") +
              coord_polar("y") +
              scale_fill_manual(
                values = c("Modified" = "#e67e22", "Unmodified" = "#2980b9")
              ) +
              labs(title = "Modified vs Unmodified") +
              facet_wrap(~filename, ncol = 3) +
              theme_void() +
              theme(plot.title = element_text(hjust = 0.5, face = "bold"))
          })
          incProgress(1 / 18)
          save_p("11_gravy.png", function() {
            td <- d |> filter(!is.na(gravy))
            if (nrow(td) == 0) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "GRAVY not available"
                  ) +
                  theme_dn()
              )
            }
            ggplot(td, aes(x = gravy, fill = after_stat(x))) +
              geom_histogram(bins = 50, color = "black") +
              scale_fill_viridis_c(option = "C") +
              geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
              labs(
                title = "GRAVY distribution",
                x = "GRAVY index",
                y = "Count"
              ) +
              facet_wrap(~filename, ncol = 3) +
              theme_dn()
          })
          incProgress(1 / 18)
          save_p("12_pi.png", function() {
            td <- d |> filter(!is.na(pI))
            if (nrow(td) == 0) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "pI not available"
                  ) +
                  theme_dn()
              )
            }
            plot_2d_gel(
              td,
              pi_col = "pI",
              mw_col = "MW",
              title = "2D Gel View: pI vs Molecular Weight",
              facet_col = "filename"
            ) +
              theme_dn()
          })
          incProgress(1 / 18)
          save_p("13_score_length.png", function() {
            td <- d |> filter(!is.na(peptide_length))
            if (nrow(td) == 0) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "Length not available"
                  ) +
                  theme_dn()
              )
            }
            td |>
              group_by(filename, peptide_length) |>
              summarise(
                med = median(score, na.rm = TRUE),
                n = n(),
                .groups = "drop"
              ) |>
              ggplot(aes(x = peptide_length, y = med, size = n)) +
              geom_point(color = input$plot_color) +
              geom_smooth(
                method = "loess",
                se = FALSE,
                color = "red",
                linetype = "dashed"
              ) +
              labs(
                title = "Median score by length",
                x = "Length",
                y = "Median score"
              ) +
              facet_wrap(~filename, ncol = 3) +
              theme_dn()
          })
          incProgress(1 / 18)
          save_p("14_mz_score.png", function() {
            ggplot(d, aes(x = score, y = mz_error)) +
              ggpointdensity::geom_pointdensity() +
              viridis::scale_color_viridis(option = "plasma") +
              geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
              labs(
                title = "m/z error vs score",
                x = "Score",
                y = "m/z error (Da)"
              ) +
              facet_wrap(~filename, ncol = 3) +
              theme_dn()
          })
          incProgress(1 / 18)
          save_p("15_aa_freq.png", function() {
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

            obs_df <- lapply(unique(d$filename), function(fname) {
              sub_d <- d[d$filename == fname, ]
              pep_aa <- paste0(
                sub_d$stripped_sequence[!is.na(sub_d$stripped_sequence)],
                collapse = ""
              )
              if (nchar(pep_aa) == 0) {
                return(NULL)
              }

              tc <- table(strsplit(pep_aa, "")[[1]])
              tc <- tc[names(tc) %in% base_aas]

              freq <- as.data.frame(
                tc / sum(tc, na.rm = TRUE) * 100,
                stringsAsFactors = FALSE
              )
              colnames(freq) <- c("AA", "Frequency")

              missing_aas <- setdiff(base_aas, freq$AA)
              if (length(missing_aas) > 0) {
                freq <- rbind(
                  freq,
                  data.frame(
                    AA = missing_aas,
                    Frequency = 0,
                    stringsAsFactors = FALSE
                  )
                )
              }
              freq$filename <- fname
              freq
            })

            obs_freq <- do.call(rbind, obs_df)
            if (is.null(obs_freq) || nrow(obs_freq) == 0) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "Not enough sequences",
                    color = "gray50",
                    size = 5
                  ) +
                  theme_void()
              )
            }

            obs_freq$AA <- factor(obs_freq$AA, levels = base_aas)

            ggplot(obs_freq, aes(x = AA, y = Frequency)) +
              geom_col(fill = input$plot_color, color = "black") +
              labs(title = "AA Frequencies", x = "AA", y = "Freq (%)") +
              facet_wrap(~filename, ncol = 3) +
              theme_dn()
          })
          incProgress(1 / 18)
          wn <- max(2, min(15, input$nterm_width))
          wc <- max(2, min(15, input$cterm_width))
          save_p("16_nterm.png", function() {
            df <- d |>
              filter(!is.na(stripped_sequence), nchar(stripped_sequence) >= wn)
            if (nrow(df) == 0) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "Not enough sequences"
                  ) +
                  theme_void()
              )
            }
            seqs <- sapply(
              df$stripped_sequence,
              function(x) {
                if (nchar(x) >= wn) {
                  return(substr(x, 1, wn))
                }
                paste0(substr(x, 1, nchar(x)), strrep("-", wn - nchar(x)))
              },
              USE.NAMES = FALSE
            )
            seq_lst <- split(seqs, df$filename)
            seq_lst <- seq_lst[sapply(seq_lst, length) >= 5]
            if (length(seq_lst) == 0) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "Not enough sequences"
                  ) +
                  theme_void()
              )
            }
            ggseqlogo::ggseqlogo(seq_lst, method = "bits", seq_type = "AA") +
              labs(
                title = paste0("N-term SeqLogo (", wn, " AA)"),
                x = "Pos",
                y = "Bits"
              ) +
              theme_bw()
          })
          incProgress(1 / 18)
          save_p("17_cterm.png", function() {
            df <- d |>
              filter(!is.na(stripped_sequence), nchar(stripped_sequence) >= wc)
            if (nrow(df) == 0) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "Not enough sequences"
                  ) +
                  theme_void()
              )
            }
            cseqs <- sapply(
              df$stripped_sequence,
              function(x) {
                substr(x, nchar(x) - wc + 1, nchar(x))
              },
              USE.NAMES = FALSE
            )
            valid <- grepl("^[ACDEFGHIKLMNPQRSTVWY]+$", cseqs)
            seq_lst <- split(cseqs[valid], df$filename[valid])
            seq_lst <- seq_lst[sapply(seq_lst, length) >= 5]
            if (length(seq_lst) == 0) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "Not enough sequences"
                  ) +
                  theme_void()
              )
            }
            ggseqlogo::ggseqlogo(seq_lst, method = "bits", seq_type = "AA") +
              labs(
                title = paste0("C-term SeqLogo (", wc, " AA)"),
                x = "Pos",
                y = "Bits"
              ) +
              theme_bw()
          })
          incProgress(1 / 18)
          save_p("18_cooccurrence.png", function() {
            aas <- c(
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
            td <- d |>
              filter(
                !is.na(stripped_sequence),
                nchar(stripped_sequence) >= 1
              ) |>
              mutate(
                N_aa = substr(stripped_sequence, 1, 1),
                C_aa = substr(
                  stripped_sequence,
                  nchar(stripped_sequence),
                  nchar(stripped_sequence)
                )
              ) |>
              filter(N_aa %in% aas, C_aa %in% aas)
            if (!nrow(td)) {
              return(
                ggplot() +
                  annotate(
                    "text",
                    x = 0.5,
                    y = 0.5,
                    label = "Not enough data"
                  ) +
                  theme_void()
              )
            }
            hd <- td |>
              dplyr::count(filename, N_aa, C_aa) |>
              group_by(filename) |>
              mutate(Probability = n / sum(n)) |>
              ungroup() |>
              tidyr::complete(
                filename,
                N_aa = aas,
                C_aa = aas,
                fill = list(Probability = 0)
              ) |>
              mutate(
                N_terminus = factor(N_aa, levels = aas),
                C_terminus = factor(C_aa, levels = aas)
              )

            ggplot(
              hd,
              aes(x = C_terminus, y = N_terminus, fill = Probability)
            ) +
              geom_tile(color = "white") +
              scale_fill_gradient2(
                low = "white",
                mid = "#B8E6D9",
                high = "#1BB99A",
                midpoint = max(hd$Probability) / 2
              ) +
              labs(title = "N:C co-occurrence", x = "C-term", y = "N-term") +
              facet_wrap(~filename, ncol = 3) +
              theme_minimal() +
              coord_fixed()
          })
          incProgress(1 / 18)
        })
        utils::zip(file, files = fps, flags = "-j")
      },
      contentType = "application/zip"
    )

    # ══════════════════════════════════════════════════════════════════════
    # MODIFICATION DIAGNOSTIC
    # ══════════════════════════════════════════════════════════════════════
    mod_diag_data <- reactive({
      d <- data()
      req(d, nrow(d) > 0)
      req(all(
        c("stripped_sequence", "retention_time", "filename") %in% names(d)
      ))

      # `sequence` (modified form) is not part of DN_PLOT_COLS; pull it from
      # arrow for modified rows only, which is the smaller subset.
      d_mod <- data_q() |>
        dplyr::filter(
          !is.na(is_modified) & is_modified == TRUE,
          !is.na(retention_time)
        ) |>
        dplyr::select(stripped_sequence, sequence, retention_time, filename) |>
        collect() |>
        dplyr::rename(
          peptide = stripped_sequence,
          mod_seq = sequence,
          rt_mod = retention_time,
          sample_name = filename
        )

      d_unmod <- d |>
        dplyr::filter(is.na(is_modified) | is_modified == FALSE) |>
        dplyr::group_by(stripped_sequence, filename) |>
        dplyr::summarise(
          rt_unmod = median(retention_time, na.rm = TRUE),
          .groups = "drop"
        ) |>
        dplyr::rename(peptide = stripped_sequence, sample_name = filename)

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

    mod_diag_plot_obj <- reactive({
      paired <- mod_diag_data()
      req(paired, nrow(paired) > 0)

      top_peptides <- paired |>
        dplyr::group_by(sample_name, peptide) |>
        dplyr::summarise(
          max_delta = max(delta_rt, na.rm = TRUE),
          .groups = "drop"
        ) |>
        dplyr::group_by(sample_name) |>
        dplyr::slice_max(order_by = max_delta, n = 30) |>
        dplyr::pull(peptide) |>
        unique()

      plot_data <- paired |> dplyr::filter(peptide %in% top_peptides)
      req(nrow(plot_data) > 0)

      ggplot(plot_data, aes(y = reorder(peptide, delta_rt))) +
        geom_segment(
          aes(
            x = rt_unmod,
            xend = rt_mod,
            yend = reorder(peptide, delta_rt),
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
          title = "RT shift profile — modified vs unmodified (Casanovo)",
          x = "Retention time (min)",
          y = "Peptide sequence (stripped)",
          caption = paste0(
            "ΔRT threshold: ",
            input$rt_tolerance,
            " min | Artifact if |ΔRT| ≤ threshold"
          )
        ) +
        facet_wrap(~sample_name, ncol = 2, scales = "free") +
        theme_dn() +
        theme(
          axis.text.y = element_text(size = 7),
          legend.position = "bottom",
          plot.caption = element_text(size = 12, face = "bold")
        )
    })

    output$mod_diag_plot_ui <- renderUI({
      paired <- tryCatch(mod_diag_data(), error = function(e) NULL)
      hide_sp("sp_moddiag")
      if (is.null(paired) || nrow(paired) == 0) {
        return(tags$p(
          style = "color:#adb5bd;text-align:center;padding:20px;",
          "No paired modified/unmodified peptides found. Load mzTab files and ensure they contain 'retention_time' and modification data."
        ))
      }
      n_samples <- dplyr::n_distinct(paired$sample_name)
      dynamic_h <- max(400L, min(n_samples * 500L, 2000L))
      plotOutput(ns("mod_diag_plot"), height = paste0(dynamic_h, "px"))
    })

    output$mod_diag_plot <- renderPlot({
      mod_diag_plot_obj()
    })

    output$mod_diag_table <- DT::renderDataTable({
      paired <- mod_diag_data()
      req(paired, nrow(paired) > 0)
      tbl <- paired |>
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
    })

    # ── FASTA Mapping & 3D Protein Structure / De Novo Peptide Coverage Viewer ─
    fasta_seqs <- Fasta_server("fasta", digest = FALSE)
    fasta_index <- reactive({
      fs <- fasta_seqs()
      if (is.null(fs)) NULL else build_proteome_index(fs, il_equivalent = TRUE)
    })

    dn_distinct_peptides <- reactive({
      q <- tryCatch(data_q(), error = function(e) NULL)
      if (is.null(q)) return(NULL)
      if ("filename" %in% names(q)) {
        q |>
          dplyr::filter(!is.na(stripped_sequence), nzchar(stripped_sequence)) |>
          dplyr::count(filename, stripped_sequence, name = "count") |>
          dplyr::collect()
      } else {
        df <- q |>
          dplyr::filter(!is.na(stripped_sequence), nzchar(stripped_sequence)) |>
          dplyr::count(stripped_sequence, name = "count") |>
          dplyr::collect()
        df$filename <- "All"
        df
      }
    })

    dn_3d_records <- reactive({
      pep_df <- dn_distinct_peptides()
      if (is.null(pep_df) || nrow(pep_df) == 0L) {
        return(NULL)
      }
      idx <- fasta_index()
      if (!is.null(idx)) {
        aligned <- align_peptides_to_proteome(
          unique(pep_df$stripped_sequence),
          idx,
          il_equivalent = TRUE
        )
        m <- match(pep_df$stripped_sequence, aligned$peptide)
        pids <- aligned$mapped_proteins[m]
        cls <- aligned$classification[m]
      } else {
        pids <- rep(NA_character_, nrow(pep_df))
        cls <- rep("Unmapped", nrow(pep_df))
      }
      data.frame(
        protein_ids = pids,
        peptide = as.character(pep_df$stripped_sequence),
        classification = cls,
        sample = as.character(pep_df$filename),
        count = as.numeric(pep_df$count),
        stringsAsFactors = FALSE
      )
    })

    Protein3D_server(
      "prot3d",
      records_r = dn_3d_records,
      fasta_seqs_r = fasta_seqs,
      fasta_headers_r = reactive(attr(fasta_seqs(), "fasta_headers")),
      de_novo = TRUE,
      embedded = FALSE
    )
  })
}

# ═══════════════════════════════════════════════════════════════════════════════
# STANDALONE APP  (skipped when sourced inside proteOmni with proteOmni_LOADED=TRUE)
# ═══════════════════════════════════════════════════════════════════════════════
if (!exists("proteOmni_LOADED")) {
  dark_css <- "
    body, .content-wrapper, .main-footer { background-color:#0a111c !important; color:#e0e0e0; }
    .skin-black .main-header .logo,
    .skin-black .main-header .navbar   { background-color:#0d1b2a !important; border-bottom:1px solid #1c2e42; }
    .skin-black .main-sidebar           { background-color:#111e2e !important; }
    .skin-black .sidebar-menu > li.active > a,
    .skin-black .sidebar-menu > li:hover > a { background:#182538 !important; }
    .box { background-color:#111e2e !important; border:1px solid #1c2e42 !important; color:#e0e0e0; }
    .box.box-primary { border-top-color:#2980b9 !important; }
    .box-header.with-border { border-bottom:1px solid #1c2e42; background:#182538 !important; }
    .box-title { color:#7fb3d5 !important; font-weight:700; }
    .nav-tabs-custom { background:#111e2e; border-color:#1c2e42; }
    .nav-tabs-custom>.nav-tabs>li.active>a { border-top:2px solid #2980b9; color:#7fb3d5; background:#182538; }
    .nav-tabs-custom>.nav-tabs>li>a { color:#adb5bd; background:#111e2e; }
    .plot-wrap { position:relative; min-height:250px; }
    .spinner-overlay { display:none; position:absolute; top:50%; left:50%;
                       transform:translate(-50%,-50%); color:#2980b9; font-size:2em; z-index:10; }
    .info-box, .info-box-content { background:#111e2e !important; color:#e0e0e0 !important; }
    .info-box .info-box-icon { background:#1f618d !important; }
    .form-control, input[type='number'] { background:#1a2332 !important; color:#e0e0e0 !important;
                                          border:1px solid #2d3741 !important; }
    .control-label, label { color:#adb5bd !important; font-weight:600; }
    .dl-btn { background-color:#1f618d !important; color:#fff !important;
              border:none !important; border-radius:4px !important; }
    .dl-btn:hover { background-color:#2980b9 !important; }
    .irs--shiny .irs-bar, .irs--shiny .irs-bar-edge { background:#2980b9 !important; border-color:#2980b9 !important; }
    .irs--shiny .irs-handle > i:first-child { background:#2980b9 !important; border-color:#2980b9 !important; }
    .irs--shiny .irs-from, .irs--shiny .irs-to,
    .irs--shiny .irs-single { background:#2980b9 !important; }
    table.dataTable { background:#111e2e !important; color:#e0e0e0 !important; }
    table.dataTable thead th,tr.odd,tr.even { background:#182538 !important; color:#7fb3d5 !important; }
    table.dataTable tbody tr.odd  { background:#111e2e !important; }
    table.dataTable tbody tr.even { background:#0f1b2b !important; }
    table.dataTable tbody tr:hover { background:#1c2e42 !important; }
    .dataTables_wrapper .dataTables_filter input,
    .dataTables_wrapper .dataTables_length select { background:#1a2332 !important; color:#e0e0e0 !important;
                                                     border:1px solid #2d3741 !important; }
    .dataTables_wrapper .dataTables_info,
    .dataTables_wrapper .dataTables_paginate .paginate_button { color:#adb5bd !important; }
    details summary::-webkit-details-marker { color:#7fb3d5; }
  "

  ui <- tagList(
    tags$head(tags$title("de Novo Viewer — Casanovo")),
    useShinyjs(),
    shinydashboard::dashboardPage(
      skin = "black",
      shinydashboard::dashboardHeader(
        title = tags$span(
          style = "color:#ffffff;",
          icon("fingerprint"),
          " de Novo Viewer — Casanovo"
        ),
        titleWidth = 310
      ),
      shinydashboard::dashboardSidebar(
        width = 290,
        tags$head(tags$style(HTML(dark_css))),
        deNovo_sidebar_ui("dnv")
      ),
      shinydashboard::dashboardBody(
        useShinyjs(),
        tags$head(tags$style(HTML(dark_css))),
        deNovo_body_ui("dnv")
      )
    )
  )

  server <- function(input, output, session) {
    deNovo_server("dnv")
  }

  shinyApp(ui = ui, server = server)
}
