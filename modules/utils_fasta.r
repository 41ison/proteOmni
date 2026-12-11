## ============================================================
## utils_fasta.r  —  FASTA parsing and proteotypic peptides
## ============================================================
suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
})

# Reading FASTA purely in R to avoid heavy Bioconductor dependencies
read_fasta_custom <- function(file) {
  lines <- readLines(file)
  header_idx <- grep("^>", lines)
  if (length(header_idx) == 0) {
    return(character(0))
  }

  headers <- sub("^>", "", lines[header_idx])
  # Entry ID: the accession of UniProt-style headers ("sp|P02769|ALBU_BOVIN",
  # also with a prefix such as "contam_sp|..."), otherwise the first word up
  # to any '|'. The database tag has to be the whole first field: testing for
  # "sp"/"tr" anywhere in it reads ">trypsin_pig Porcine trypsin" as
  # UniProt-style and names the entry "Porcine".
  first_word <- sub("\\s.*$", "", trimws(headers))
  prot_ids <- vapply(
    strsplit(first_word, "|", fixed = TRUE),
    function(x) {
      if (length(x) >= 2 && grepl("(^|_)(sp|tr)$", x[1])) x[2] else x[1]
    },
    character(1)
  )

  seqs <- character(length(header_idx))
  starts <- header_idx + 1
  ends <- c(header_idx[-1] - 1, length(lines))

  for (i in seq_along(header_idx)) {
    if (starts[i] <= ends[i]) {
      seqs[i] <- paste(lines[starts[i]:ends[i]], collapse = "")
    }
  }
  names(seqs) <- prot_ids
  return(seqs)
}

# In silico digestion
in_silico_digest <- function(fasta_seqs, max_missed = 2) {
  pep_list <- lapply(fasta_seqs, function(seq) {
    if (is.na(seq) || nchar(seq) == 0) {
      return(character(0))
    }
    cleaved <- strsplit(seq, "(?<=[KR])(?!P)", perl = TRUE)[[1]]

    peps <- cleaved
    if (max_missed > 0 && length(cleaved) > 1) {
      for (m in 1:max_missed) {
        if (length(cleaved) > m) {
          for (i in 1:(length(cleaved) - m)) {
            peps <- c(peps, paste(cleaved[i:(i + m)], collapse = ""))
          }
        }
      }
    }
    # Standard peptide lengths for typical proteomics
    peps <- peps[nchar(peps) >= 6 & nchar(peps) <= 50]
    return(peps)
  })

  len <- sapply(pep_list, length)
  prot_ids <- names(fasta_seqs)

  df <- data.frame(
    protein = rep(prot_ids, len),
    peptide = unlist(pep_list),
    stringsAsFactors = FALSE
  )

  df |> distinct(peptide, protein)
}

# Classifying observed peptides against the defined FASTA search space
classify_peptides <- function(detected_peptides, digest_df) {
  mapping <- digest_df |>
    filter(peptide %in% detected_peptides) |>
    group_by(peptide) |>
    summarise(
      mapped_proteins = paste(unique(protein), collapse = ";"),
      n_proteins = n_distinct(protein),
      .groups = "drop"
    )

  out <- data.frame(
    peptide = unique(detected_peptides),
    stringsAsFactors = FALSE
  )
  out <- left_join(out, mapping, by = "peptide")
  out$classification <- ifelse(
    is.na(out$n_proteins) | out$n_proteins == 0,
    "Unmapped",
    ifelse(out$n_proteins == 1, "Proteotypic", "Shared")
  )
  out
}

# Constructing the PwrQuant-compatible matrix based strictly on proteotypic sum/top3
compute_protein_abundance <- function(
  df,
  pep_col,
  abundance_col,
  class_col,
  mapped_prot_col,
  method = "sum"
) {
  req_cols <- c("filename", pep_col, abundance_col, class_col, mapped_prot_col)

  # Ensure all necessary columns exist (filename defaults to unknown if missing)
  if (!"filename" %in% names(df)) {
    df$filename <- "Unknown"
  }
  missing_cols <- setdiff(req_cols, names(df))
  if (length(missing_cols) > 0) {
    stop(paste("Missing columns:", paste(missing_cols, collapse = ", ")))
  }

  df_sub <- df |>
    filter(!!sym(class_col) == "Proteotypic") |>
    filter(!is.na(!!sym(abundance_col)))

  if (nrow(df_sub) == 0) {
    return(NULL)
  }

  # Top3 or Sum calculation
  if (method == "sum") {
    mat <- df_sub |>
      group_by(!!sym(mapped_prot_col), filename) |>
      summarise(
        Abundance = sum(!!sym(abundance_col), na.rm = TRUE),
        .groups = "drop"
      ) |>
      pivot_wider(
        names_from = filename,
        values_from = Abundance,
        values_fill = NA
      )
  } else if (method == "top3") {
    mat <- df_sub |>
      group_by(!!sym(mapped_prot_col), filename) |>
      slice_max(order_by = !!sym(abundance_col), n = 3, with_ties = FALSE) |>
      summarise(
        Abundance = sum(!!sym(abundance_col), na.rm = TRUE),
        .groups = "drop"
      ) |>
      pivot_wider(
        names_from = filename,
        values_from = Abundance,
        values_fill = NA
      )
  }

  return(mat)
}

# ═══════════════════════════════════════════════════════════════════════════════
# REUSABLE MODULE-SCOPED FASTA MAPPING SUBMODULE (used by InstaNovo & EncyclopeDIA)
# ═══════════════════════════════════════════════════════════════════════════════

Fasta_sidebar_ui <- function(id) {
  ns <- NS(id)
  tagList(
    tags$hr(style = "border-color:#2d3741;margin:6px 0;"),
    tags$div(
      style = "padding:4px 16px;color:#adb5bd;font-size:11px;font-weight:700;text-transform:uppercase;letter-spacing:1px;",
      icon("dna"),
      " FASTA Mapping (optional)"
    ),
    tags$div(
      style = "padding:0 16px;",
      fileInput(
        ns("fasta_file"),
        "Protein FASTA File",
        accept = c(".fasta", ".fa", ".faa"),
        placeholder = "proteome.fasta"
      ),
      numericInput(
        ns("missed_cleavages"),
        "Max missed cleavages",
        value = 2,
        min = 0,
        max = 5
      )
    )
  )
}

Fasta_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    notif_id <- session$ns("fasta_notif")
    reactive({
      if (!isTruthy(input$fasta_file)) {
        return(NULL)
      }

      showNotification(
        "Reading and digesting FASTA...",
        id = notif_id,
        duration = NULL
      )
      seqs <- tryCatch(
        read_fasta_custom(input$fasta_file$datapath),
        error = function(e) {
          showNotification("Failed to read FASTA", type = "error")
          NULL
        }
      )
      if (is.null(seqs)) {
        removeNotification(notif_id)
        return(NULL)
      }

      mc <- suppressWarnings(as.integer(
        if (is.null(input$missed_cleavages)) 2L else input$missed_cleavages
      ))
      if (is.na(mc) || mc < 0L) {
        mc <- 2L
      }
      df <- in_silico_digest(seqs, max_missed = mc)
      removeNotification(notif_id)
      df
    })
  })
}

# ── Global Peptide Property Utilities ──────────────────────────────────────────
GRAVY <- function(sequence) {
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
  mean(sapply(strsplit(sequence, NULL)[[1]], function(aa) hi[aa]), na.rm = TRUE)
}

# Vectorized isoelectric point
calculate_pI <- function(sequence) {
  seqs <- toupper(as.character(sequence))
  n <- length(seqs)
  if (n == 0) {
    return(numeric(0))
  }

  pk_nterm <- 9.69
  pk_cterm <- 2.34
  pk_acid <- c(D = 3.86, E = 4.25, C = 8.33, Y = 10.07) # HA -> A- + H+
  pk_base <- c(H = 6.00, K = 10.53, R = 12.48) # BH+ -> B + H+

  count_res <- function(letter) {
    nchar(gsub(paste0("[^", letter, "]"), "", seqs))
  }

  acid_counts <- vapply(names(pk_acid), count_res, numeric(n))
  base_counts <- vapply(names(pk_base), count_res, numeric(n))
  if (n == 1) {
    dim(acid_counts) <- c(1, length(pk_acid))
    dim(base_counts) <- c(1, length(pk_base))
  }

  n_standard <- nchar(gsub("[^ACDEFGHIKLMNPQRSTVWY]", "", seqs))
  valid <- n_standard > 0 & !is.na(seqs)
  net_charge <- function(pH) {
    pos <- 1 /
      (1 + 10^(pH - pk_nterm)) +
      as.vector(base_counts %*% (1 / (1 + 10^(pH - pk_base))))
    neg <- 1 /
      (1 + 10^(pk_cterm - pH)) +
      as.vector(acid_counts %*% (1 / (1 + 10^(pk_acid - pH))))
    pos - neg
  }

  grid <- seq(0, 14, by = 0.1)
  charges <- vapply(grid, net_charge, numeric(n))
  if (n == 1) {
    dim(charges) <- c(1, length(grid))
  }

  sign_change <- charges[, -1, drop = FALSE] *
    charges[, -ncol(charges), drop = FALSE] <=
    0
  first_cross <- apply(sign_change, 1, function(x) which(x)[1])
  pI <- numeric(n)
  no_cross <- is.na(first_cross)
  if (any(no_cross)) {
    pI[no_cross] <- grid[apply(
      abs(charges[no_cross, , drop = FALSE]),
      1,
      which.min
    )]
  }

  has_cross <- !no_cross
  if (any(has_cross)) {
    lo <- grid[first_cross[has_cross]]
    hi <- grid[first_cross[has_cross] + 1]
    ac <- acid_counts[has_cross, , drop = FALSE]
    bc <- base_counts[has_cross, , drop = FALSE]
    nc_sub <- function(pH) {
      pos <- 1 /
        (1 + 10^(pH - pk_nterm)) +
        rowSums(bc * (1 / (1 + 10^(outer(pH, pk_base, "-")))))
      neg <- 1 /
        (1 + 10^(pk_cterm - pH)) +
        rowSums(ac * (1 / (1 + 10^(-outer(pH, pk_acid, "-")))))
      pos - neg
    }
    for (i in seq_len(60)) {
      mid <- (lo + hi) / 2
      c_mid <- nc_sub(mid)
      lo <- ifelse(c_mid > 0, mid, lo)
      hi <- ifelse(c_mid > 0, hi, mid)
    }
    pI[has_cross] <- (lo + hi) / 2
  }

  pI[!valid] <- NA_real_
  pI
}

# Vectorized average molecular weight (Da) from amino acid composition.
calculate_MW <- function(sequence) {
  seqs <- toupper(as.character(sequence))
  n <- length(seqs)
  if (n == 0) {
    return(numeric(0))
  }
  res_mass <- c(
    A = 71.0788,
    R = 156.1875,
    N = 114.1038,
    D = 115.0886,
    C = 103.1388,
    E = 129.1155,
    Q = 128.1307,
    G = 57.0519,
    H = 137.1411,
    I = 113.1594,
    L = 113.1594,
    K = 128.1741,
    M = 131.1926,
    F = 147.1766,
    P = 97.1167,
    S = 87.0782,
    T = 101.1051,
    W = 186.2132,
    Y = 163.1760,
    V = 99.1326
  )
  water <- 18.01528
  total <- rep(0, n)
  has_res <- rep(FALSE, n)
  for (aa in names(res_mass)) {
    k <- nchar(gsub(paste0("[^", aa, "]"), "", seqs))
    total <- total + k * res_mass[[aa]]
    has_res <- has_res | k > 0
  }
  mw <- total + water
  mw[!has_res | is.na(seqs)] <- NA_real_
  mw
}

point_density_2d <- function(x, y, n = 100) {
  out <- rep(NA_real_, length(x))
  ok <- is.finite(x) & is.finite(y)
  if (
    sum(ok) < 3 ||
      length(unique(x[ok])) < 2 ||
      length(unique(y[ok])) < 2 ||
      !requireNamespace("MASS", quietly = TRUE)
  ) {
    out[ok] <- 1
    return(out)
  }
  dens <- MASS::kde2d(x[ok], y[ok], n = n)
  ix <- findInterval(x[ok], dens$x, all.inside = TRUE)
  iy <- findInterval(y[ok], dens$y, all.inside = TRUE)
  out[ok] <- dens$z[cbind(ix, iy)]
  out
}

plot_2d_gel <- function(
  d,
  pi_col = "pI",
  mw_col = "MW",
  title = "Virtual 2D gel (pI vs MW)",
  facet_col = NULL,
  ncol = 3
) {
  d <- d[is.finite(d[[pi_col]]) & is.finite(d[[mw_col]]), , drop = FALSE]
  if (nrow(d) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate(
          "text",
          x = 0.5,
          y = 0.5,
          label = "No pI / MW data available"
        ) +
        ggplot2::theme_void()
    )
  }
  faceted <- !is.null(facet_col) && facet_col %in% names(d)
  if (faceted) {
    d$.density <- stats::ave(
      seq_len(nrow(d)),
      d[[facet_col]],
      FUN = function(i) point_density_2d(d[[pi_col]][i], d[[mw_col]][i])
    )
  } else {
    d$.density <- point_density_2d(d[[pi_col]], d[[mw_col]])
  }
  p <- ggplot2::ggplot(
    d,
    ggplot2::aes(
      x = .data[[pi_col]],
      y = .data[[mw_col]],
      color = .data[[".density"]]
    )
  ) +
    ggplot2::geom_point(size = 1.5, alpha = 0.8) +
    ggplot2::scale_color_viridis_c(name = "Spot density", option = "D") +
    ggplot2::labs(
      title = title,
      x = "Isoelectric point (pI)",
      y = "Molecular weight (Da)"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", color = "black"),
      plot.title = element_text(size = 11, hjust = 0.5, face = "bold"),
      axis.text = element_text(face = "bold", color = "black"),
      axis.title = element_text(size = 10, face = "bold"),
      legend.title = element_text(size = 9, face = "bold", hjust = 0.5),
      legend.title.position = "top",
      legend.text = element_text(size = 9, face = "bold"),
      legend.key.height = unit(0.25, "cm"),
      legend.key.width = unit(1, "cm"),
      legend.position = "bottom",
      panel.border = element_rect(color = "black", fill = NA)
    )
  if (faceted) {
    p <- p + ggplot2::facet_wrap(stats::reformulate(facet_col), ncol = ncol)
  }
  p
}

# ── Peptide-to-protein coverage ───────────────────────────────────────────────
# Shared by mod_QC4DIANN (section E) and mod_PSManalyst (sequence coverage).

# Normalize a FASTA sequence for matching: one string, no internal whitespace,
# upper case. Some tools emit lower-case FASTA files, which would otherwise
# match zero peptides and report 0% coverage with no error.
fasta_seq_normalize <- function(seq) {
  toupper(gsub("[[:space:]]", "", as.character(seq)[1]))
}

# The '|'-delimited tokens of a FASTA header's identifier field, e.g.
# "sp|P02769|ALBU_BOVIN Albumin OS=..." -> c("sp", "P02769", "ALBU_BOVIN").
fasta_header_tokens <- function(headers) {
  lapply(headers, function(h) {
    strsplit(trimws(strsplit(h, "\\s+")[[1]][1]), "|", fixed = TRUE)[[1]]
  })
}

# Index of the FASTA entry whose accession or entry name equals `target`.
# A substring grep selects the wrong entry (searching "P0231" matches the
# header of "P02310"), so require a whole-token match.
fasta_index_exact <- function(target, headers) {
  toks <- fasta_header_tokens(headers)
  hit <- which(vapply(toks, function(t) target %in% t, logical(1)))
  if (length(hit) == 0) {
    hit <- which(vapply(
      toks,
      function(t) any(tolower(t) == tolower(target)),
      logical(1)
    ))
  }
  if (length(hit) == 0) NA_integer_ else hit[1]
}

# Whether a search-engine protein field ("sp|P1|A_HUMAN;sp|P2|B_HUMAN")
# contains `target` as a complete accession or entry name rather than as a
# substring of some other identifier.
protein_ids_contain <- function(ids, target) {
  vapply(
    ids,
    function(x) {
      if (is.na(x)) {
        return(FALSE)
      }
      toks <- unlist(strsplit(as.character(x), ";", fixed = TRUE))
      toks <- unlist(strsplit(trimws(toks), "|", fixed = TRUE))
      target %in% toks
    },
    logical(1),
    USE.NAMES = FALSE
  )
}

# 1-based start positions of every non-overlapping occurrence of `pep`, so
# peptides in repeat regions are covered wherever they occur, not only once.
peptide_starts <- function(pep, prot_seq) {
  if (length(pep) != 1 || is.na(pep) || nchar(pep) == 0) {
    return(integer(0))
  }
  hits <- as.integer(gregexpr(
    toupper(pep),
    toupper(prot_seq),
    fixed = TRUE
  )[[1]])
  hits[hits > 0L]
}

# Per-residue coverage depth and mask for a set of peptides against one
# protein sequence. `counts` weights each peptide (e.g. PSM counts); NULL
# weights every peptide equally. Returns the number of peptides that did not
# map anywhere in the sequence.
protein_coverage <- function(prot_seq, peptides, counts = NULL) {
  pl <- nchar(prot_seq)
  depth <- numeric(pl)
  mask <- rep(FALSE, pl)
  if (is.null(counts)) {
    counts <- rep(1, length(peptides))
  }
  counts <- ifelse(is.na(counts), 1, counts)
  n_unmapped <- 0L
  for (i in seq_along(peptides)) {
    starts <- peptide_starts(peptides[i], prot_seq)
    if (length(starts) == 0) {
      n_unmapped <- n_unmapped + 1L
      next
    }
    for (s in starts) {
      e <- s + nchar(peptides[i]) - 1L
      if (e > pl) {
        next
      }
      depth[s:e] <- depth[s:e] + counts[i]
      mask[s:e] <- TRUE
    }
  }
  list(depth = depth, mask = mask, n_unmapped = n_unmapped)
}

# Function to extract the protein abundace matrix from the output of the DIA-NN pipeline

extract_diann_matrix <- function(
  x,
  id.header = "Genes",
  quantity.header = "Genes.MaxLFQ.Unique",
  proteotypic.only = FALSE,
  q = 0.01,
  protein.q = 0.01,
  pg.q = 0.01,
  gg.q = 0.01
) {
  df <- as.data.frame(x, stringsAsFactors = FALSE)

  # 1. Filter by proteotypic status if requested
  if (proteotypic.only) {
    df <- df[which(df[["Proteotypic"]] != 0), , drop = FALSE]
  }

  # 2. Filter by validity, positive quantity, and Q-value thresholds
  keep <- which(
    !is.na(df[[id.header]]) &
      df[[id.header]] != "" &
      !is.na(df[[quantity.header]]) &
      df[[quantity.header]] > 0 &
      df[["Q.Value"]] <= q &
      df[["Protein.Q.Value"]] <= protein.q &
      df[["PG.Q.Value"]] <= pg.q &
      df[["GG.Q.Value"]] <= gg.q
  )

  df <- unique(df[keep, c("Run", id.header, quantity.header), drop = FALSE])

  if (nrow(df) == 0) {
    return(matrix(numeric(0), nrow = 0, ncol = 0))
  }

  # 3. Check for duplicate (Run + ID) combinations
  is_duplicated <- any(duplicated(paste0(df[["Run"]], ":", df[[id.header]])))
  ids <- sort(unique(df[[id.header]]))
  files <- sort(unique(df[["Run"]]))

  # 4. Pivot to wide matrix (Rows = IDs, Columns = Run)
  if (is_duplicated) {
    warning(
      "Multiple quantities per id: the maximum of these will be calculated"
    )

    row_fac <- factor(df[[id.header]], levels = ids)
    col_fac <- factor(df[["Run"]], levels = files)
    mat <- tapply(df[[quantity.header]], list(row_fac, col_fac), FUN = max)
    attr(mat, "dimnames") <- list(ids, files)
  } else {
    mat <- matrix(
      NA_real_,
      nrow = length(ids),
      ncol = length(files),
      dimnames = list(ids, files)
    )
    row_idx <- match(df[[id.header]], ids)
    col_idx <- match(df[["Run"]], files)

    mat[cbind(row_idx, col_idx)] <- df[[quantity.header]]
  }

  return(mat)
}

# ── iBAQ from a DIA-NN report ─────────────────────────────────────────────────
# Ported from the iBAQ_for_diann reference script (iBAQ_from_DIANN.R) so the
# app does not need it as a package dependency.
#   iBAQ = summed precursor intensity of a protein in a run /
#          number of theoretically observable peptides of that protein
# Schwanhäusser et al. (2011) Nature 473:337-342.

# Accession for each FASTA header: the second '|' field of UniProt-style
# headers ("sp|P02769|ALBU_BOVIN ..."), otherwise the first word.
fasta_accessions <- function(headers) {
  first <- sub("\\s.*$", "", trimws(sub("^>", "", headers)))
  uniprot <- grepl("^[a-z]{2}\\|[^|]+\\|", first)
  first[uniprot] <- sub("^[a-z]{2}\\|([^|]+)\\|.*$", "\\1", first[uniprot])
  first
}

# Named character vector (accession -> sequence) from a FASTA path or from an
# already-parsed FASTA (seqinr::read.fasta() list, read_fasta_custom() vector).
ibaq_fasta_sequences <- function(fasta) {
  if (is.character(fasta) && length(fasta) == 1 && is.null(names(fasta))) {
    fasta <- read_fasta_custom(fasta)
  }
  seqs <- vapply(fasta, fasta_seq_normalize, character(1), USE.NAMES = FALSE)
  names(seqs) <- fasta_accessions(names(fasta))
  seqs[!duplicated(names(seqs))]
}

# Number of in-silico peptides within [min_len, max_len] for each sequence.
# Peptide lengths with missed cleavages are sums of consecutive fragment
# lengths, so nothing has to be pasted together. NA for empty sequences.
count_theoretical_peptides <- function(
  sequences,
  protease_regex = "(?<=[KR])(?!P)",
  min_len = 6,
  max_len = 30,
  max_missed = 0
) {
  fragments <- strsplit(as.character(sequences), protease_regex, perl = TRUE)
  counts <- vapply(
    fragments,
    function(fr) {
      len <- nchar(fr)
      len <- len[!is.na(len) & len > 0]
      n <- length(len)
      if (n == 0) {
        return(NA_integer_)
      }
      ends <- c(0L, cumsum(len))
      total <- 0L
      for (mc in 0:max_missed) {
        if (n - mc < 1) {
          break
        }
        pep_len <- ends[(mc + 2):(n + 1)] - ends[seq_len(n - mc)]
        total <- total + sum(pep_len >= min_len & pep_len <= max_len)
      }
      as.integer(total)
    },
    integer(1)
  )
  names(counts) <- names(sequences)
  counts
}

build_theoretical_peptide_counts <- function(sequences, ...) {
  counts <- count_theoretical_peptides(sequences, ...)
  tibble::tibble(
    protein_id = names(counts),
    n_theoretical_peptides = unname(counts)
  )
}

# ── iBAQ helpers shared by the search-engine modules (FragPipe, Sage) ─────────

# First word of each FASTA header: the protein identifier that FragPipe and
# Sage report (e.g. "sp|P04075|ALDOA_HUMAN", "contam_sp|P02769|ALBU_BOVIN").
fasta_header_ids <- function(headers) {
  sub("\\s.*$", "", trimws(sub("^>", "", headers)))
}

# Gene name from the "GN=" field of UniProt-style headers; NA when absent.
fasta_header_genes <- function(headers) {
  gene <- rep(NA_character_, length(headers))
  has <- grepl("\\bGN=\\S+", headers)
  gene[has] <- sub("^.*\\bGN=(\\S+).*$", "\\1", headers[has])
  gene
}

# Named sequences (header's first word -> sequence) from an AAStringSet.
fasta_sequences_by_header_id <- function(fasta) {
  seqs <- toupper(gsub("[[:space:]]", "", as.character(fasta)))
  names(seqs) <- fasta_header_ids(names(fasta))
  seqs[!duplicated(names(seqs))]
}

# Index into `sequences` for each protein: match on the header's first word,
# then fall back to the accession for a FASTA whose headers differ from the
# search database. NA when the protein is not in the FASTA.
match_fasta_sequences <- function(protein, accession, sequences) {
  idx <- match(protein, names(sequences))
  miss <- is.na(idx)
  if (any(miss)) {
    idx[miss] <- match(accession[miss], fasta_accessions(names(sequences)))
  }
  idx
}

# Cleavage-site regex for count_theoretical_peptides() from an enzyme rule:
# residues that are cut, residues that block the cut, and the side of the cut
# residue that is cleaved ("C" = after it, "N" = before it).
# NULL when no cut residue is given (e.g. a nonspecific search).
protease_regex_from_rule <- function(cut, nocut = "", sense = "C") {
  residues <- function(x) {
    if (is.null(x) || length(x) == 0 || is.na(x)) {
      return("")
    }
    gsub("[^A-Z]", "", toupper(x))
  }
  cut <- residues(cut)
  nocut <- residues(nocut)
  if (!nzchar(cut)) {
    return(NULL)
  }
  if (identical(toupper(sense), "N")) {
    # (?<=.) keeps strsplit() from splitting at every character on a pure
    # lookahead, and from emitting an empty first fragment.
    paste0(
      "(?<=.)",
      if (nzchar(nocut)) sprintf("(?<![%s])", nocut),
      sprintf("(?=[%s])", cut)
    )
  } else {
    paste0(
      sprintf("(?<=[%s])", cut),
      if (nzchar(nocut)) sprintf("(?![%s])", nocut)
    )
  }
}

# Quality filters for a DIA-NN report. A NULL cutoff (or a column absent from
# the report) skips that filter.
filter_diann_report <- function(
  report,
  q_value_cutoff = 0.01,
  pg_q_value_cutoff = 0.01,
  lib_pg_q_value_cutoff = 0.01,
  proteotypic_only = TRUE,
  lfq_quality_cutoff = 0.50
) {
  keep <- rep(TRUE, nrow(report))
  at_most <- function(col, cutoff) {
    if (!is.null(cutoff) && col %in% names(report)) {
      keep <<- keep & !is.na(report[[col]]) & report[[col]] <= cutoff
    }
  }
  at_most("Q.Value", q_value_cutoff)
  at_most("PG.Q.Value", pg_q_value_cutoff)
  at_most("Lib.PG.Q.Value", lib_pg_q_value_cutoff)
  if (isTRUE(proteotypic_only) && "Proteotypic" %in% names(report)) {
    keep <- keep & !is.na(report$Proteotypic) & report$Proteotypic == 1
  }
  if (
    !is.null(lfq_quality_cutoff) &&
      lfq_quality_cutoff > 0 &&
      "PG.MaxLFQ.Quality" %in% names(report)
  ) {
    keep <- keep &
      !is.na(report$PG.MaxLFQ.Quality) &
      report$PG.MaxLFQ.Quality >= lfq_quality_cutoff
  }
  report[keep, , drop = FALSE]
}

# iBAQ per protein and run.
#   report    : DIA-NN report data frame (e.g. from arrow::read_parquet()).
#   sequences : named sequences from ibaq_fasta_sequences().
# Returns a tibble, wide (one column per run) or long (sample, iBAQ). Protein
# groups whose ID is not a FASTA accession (e.g. "P1;P2" groups, or a FASTA
# that differs from the search database) are dropped; they are listed in the
# "unmatched_proteins" attribute of the result.
compute_ibaq <- function(
  report,
  sequences,
  intensity_col = "Precursor.Normalised",
  q_value_cutoff = 0.01,
  pg_q_value_cutoff = 0.01,
  lib_pg_q_value_cutoff = 0.01,
  proteotypic_only = TRUE,
  lfq_quality_cutoff = 0.50,
  protease_regex = "(?<=[KR])(?!P)",
  min_peptide_len = 6,
  max_peptide_len = 30,
  max_missed_cleavages = 0,
  log2_transform = TRUE,
  output_long = FALSE,
  id_col = "Protein.Group"
) {
  report <- as.data.frame(report, stringsAsFactors = FALSE)
  missing_cols <- setdiff(c(id_col, "Run", intensity_col), names(report))
  if (length(missing_cols) > 0) {
    stop(
      "Missing required columns in the DIA-NN report: ",
      paste(missing_cols, collapse = ", ")
    )
  }

  report <- filter_diann_report(
    report,
    q_value_cutoff = q_value_cutoff,
    pg_q_value_cutoff = pg_q_value_cutoff,
    lib_pg_q_value_cutoff = lib_pg_q_value_cutoff,
    proteotypic_only = proteotypic_only,
    lfq_quality_cutoff = lfq_quality_cutoff
  )
  if (nrow(report) == 0) {
    stop("No rows passed the quality filters; relax the filter thresholds.")
  }

  # id_col may itself be an annotation column (e.g. id_col = "Genes"); it is
  # already reported as protein_id, so it must not be selected twice.
  annot_cols <- setdiff(
    intersect(c("Protein.Names", "Genes"), names(report)),
    id_col
  )
  annot <- report[!duplicated(report[[id_col]]), c(id_col, annot_cols)]
  names(annot)[1] <- "protein_id"

  intensity <- data.frame(
    Run = report$Run,
    protein_id = report[[id_col]],
    intensity = report[[intensity_col]]
  ) |>
    group_by(Run, protein_id) |>
    summarise(sum_intensity = sum(intensity, na.rm = TRUE), .groups = "drop")

  theo <- build_theoretical_peptide_counts(
    sequences,
    protease_regex = protease_regex,
    min_len = min_peptide_len,
    max_len = max_peptide_len,
    max_missed = max_missed_cleavages
  )
  unmatched <- setdiff(unique(intensity$protein_id), theo$protein_id)

  ibaq <- intensity |>
    inner_join(theo, by = "protein_id") |>
    left_join(annot, by = "protein_id") |>
    # Proteins without any observable peptide would divide by zero
    filter(!is.na(n_theoretical_peptides), n_theoretical_peptides > 0) |>
    mutate(iBAQ = sum_intensity / n_theoretical_peptides)
  if (isTRUE(log2_transform)) {
    ibaq$iBAQ <- log2(ibaq$iBAQ + 1)
  }

  id_cols <- c("protein_id", annot_cols, "n_theoretical_peptides")
  out <- ibaq |>
    select(all_of(c(id_cols, "Run", "iBAQ")))
  out <- if (isTRUE(output_long)) {
    out |> rename(sample = Run) |> arrange(protein_id, sample)
  } else {
    out |>
      arrange(Run) |>
      pivot_wider(
        id_cols = all_of(id_cols),
        names_from = Run,
        values_from = iBAQ
      ) |>
      arrange(protein_id)
  }
  attr(out, "unmatched_proteins") <- unmatched
  out
}

# ═══════════════════════════════════════════════════════════════════════════════
# SEQUENCE PROFILING  (backend of modules/mod_SeqProfile.r)
# ═══════════════════════════════════════════════════════════════════════════════
# Sliding-window profiles of a single protein / peptide sequence.
#
# SCALE PROVENANCE: algorithms in this section combine verified functions from
# the CRAN package Peptides (called as Peptides::fn(), never attached) with
# primary-literature / AAindex / IEDB / EMBOSS reference tables:
#   - Henderson-Hasselbalch pKa scales (Lehninger, Bjellqvist, EMBOSS, Sillero)
#   - Kyte & Doolittle (1982) hydropathy; Hopp & Woods (1981) hydrophilicity
#   - Parker, Guo & Hodges (1986) HPLC hydrophilicity (IEDB)
#   - Emini et al. (1985) fractional surface probability (IEDB)
#   - Karplus & Schulz (1985) 3-table neighbor-conditioned flexibility
#     (AAindex KARP850101, KARP850102, KARP850103)
#   - Chou & Fasman (1978) conformational parameters (CHOP780201-03) and
#     4-position beta-turn bend frequencies (f_i .. f_{i+3})
#   - Deleage & Roux (1987) 4-state secondary-structure propensities
#     (AAindex DELR870101-04; ExPASy ProtScale)
#   - Jameson & Wolf (1988) 5-component composite Antigenic Index
#   - Kolaskar & Tongaonkar (1990) semi-empirical B-cell antigenicity (IEDB)
#   - Calis et al. (2013) MHC-I T-cell immunogenicity (IEDB)
#   - von Heijne (1992) TopPred trapezoidal TM hydropathy & positive-inside rule
#   - von Heijne (1986) eukaryotic (-13..+2) signal-peptidase PWM (EMBOSS Esig.euk)
#   - Lupas, Van Dyke & Stock (1991) COILS heptad matrix & Gaussian probability
#     (EMBOSS Epepcoil.dat / pepcoil)
#   - Prilusky et al. (2005) / Uversky et al. (2000) FoldIndex IDR boundary
#   - Campen et al. (2008) TOP-IDP intrinsic disorder propensity scale
#   - Wootton & Federhen (1993) SEG local Shannon sequence entropy
#   - Conchillo-Sole et al. (2007) AGGRESCAN a3v/a4v aggregation propensity
#   - Das & Pappu (2013) FCR / NCPR / charge asymmetry & diagram of states
#   - Boman (2003) protein-binding potential & RP-LC C18 retention (Peptides)

SEQPROFILE_AA <- strsplit("ACDEFGHIKLMNPQRSTVWY", "")[[1]]

# Signals an error the Shiny module can show to the user as a validation
# message instead of a stack trace.
seqprofile_abort <- function(message, class = NULL) {
  stop(structure(
    class = c(class, "seqprofile_error", "error", "condition"),
    list(message = message, call = NULL)
  ))
}

#' Clean pasted sequence text (raw residues or FASTA).
#'
#' Header lines (">...") are dropped, whitespace and digits removed, and the
#' residues upper-cased. When several FASTA entries are pasted only the first
#' is kept; `n_entries` reports how many were found.
#'
#' @param raw_text Character vector, as typed or pasted by the user.
#' @return list(header, sequence, length, invalid_chars, is_valid, n_entries,
#'   illegal_chars). `invalid_chars` are all characters outside the 20
#'   canonical residues (B, Z, X, U, O, * ...); `illegal_chars` is the subset
#'   that is not even a letter or "*", which makes `is_valid` FALSE.
clean_protein_sequence <- function(raw_text) {
  if (is.null(raw_text) || length(raw_text) == 0) {
    raw_text <- ""
  }
  raw_text <- paste(as.character(raw_text), collapse = "\n")
  lines <- trimws(strsplit(raw_text, "\r\n|\r|\n")[[1]])
  lines <- lines[nzchar(lines)]
  is_header <- startsWith(lines, ">")
  # Entry 0 is any text placed before the first header
  entry <- cumsum(is_header)
  n_entries <- length(unique(entry))

  header <- NA_character_
  body <- character(0)
  if (length(lines) > 0) {
    first <- entry == entry[1]
    if (any(is_header & first)) {
      header <- sub("^>\\s*", "", lines[is_header & first][1])
    }
    body <- lines[!is_header & first]
  }

  sequence <- toupper(gsub(
    "[[:space:][:digit:]]",
    "",
    paste(body, collapse = "")
  ))
  chars <- unique(strsplit(sequence, "")[[1]])
  invalid_chars <- sort(setdiff(chars, SEQPROFILE_AA))
  illegal_chars <- invalid_chars[!grepl("^[A-Z*]$", invalid_chars)]

  list(
    header = header,
    sequence = sequence,
    length = nchar(sequence),
    invalid_chars = invalid_chars,
    is_valid = nchar(sequence) > 0 && length(illegal_chars) == 0,
    n_entries = n_entries,
    illegal_chars = illegal_chars
  )
}

#' Sliding windows along a sequence.
#'
#' By default the reported position is the window centre,
#' `start + (window - 1) %/% 2` (for an even window, the residue just left of
#' the midpoint). Directional motif matrices such as signal-peptidase cleavage
#' PWMs may supply `anchor_offset` (`0 <= anchor_offset < window`) to report the
#' score at a specific functional site within each window (e.g. residue `-1`).
#'
#' @return data.frame(position, residue, window_seq), one row per window.
seqprofile_windows <- function(sequence, window, anchor_offset = NULL) {
  n <- nchar(sequence)
  if (n < window) {
    seqprofile_abort(
      sprintf(
        "The sequence has %d residue(s), shorter than the window of %d. Use a longer sequence or a smaller window.",
        n,
        window
      ),
      "seqprofile_short_sequence"
    )
  }
  starts <- seq_len(n - window + 1L)
  offset <- if (is.null(anchor_offset)) {
    (window - 1L) %/% 2L
  } else {
    as.integer(anchor_offset)
  }
  centre <- starts + offset
  data.frame(
    position = as.integer(centre),
    residue = substring(sequence, centre, centre),
    window_seq = substring(sequence, starts, starts + window - 1L),
    stringsAsFactors = FALSE
  )
}

#' Group contiguous positions crossing a threshold into regions.
#'
#' @param profile_df data.frame with `position`, `residue` and `score`, one row
#'   per consecutive position.
#' @param threshold Numeric cutoff; `NA` returns no regions.
#' @param direction "above" keeps `score >= threshold` (or `>` when
#'   `inclusive = FALSE`), "below" keeps `score <= threshold` (or `<` when
#'   `inclusive = FALSE`). Positions with an `NA` score end a region.
#' @param inclusive Logical; when `FALSE`, exact equality with `threshold` does
#'   not trigger a region (used so neutral `0.0` segments are not called net
#'   positive/negative).
#' @return data.frame(region_id, start, end, length, sequence, peak_pos,
#'   peak_score, mean_score, note). `sequence` is the run of window-centre
#'   residues from `start` to `end`.
extract_profile_regions <- function(
  profile_df,
  threshold,
  direction = "above",
  inclusive = TRUE
) {
  direction <- match.arg(direction, c("above", "below"))
  empty <- data.frame(
    region_id = integer(0),
    start = integer(0),
    end = integer(0),
    length = integer(0),
    sequence = character(0),
    peak_pos = integer(0),
    peak_score = numeric(0),
    mean_score = numeric(0),
    note = character(0),
    stringsAsFactors = FALSE
  )
  if (nrow(profile_df) == 0 || length(threshold) != 1 || is.na(threshold)) {
    return(empty)
  }
  score <- profile_df$score
  cmp <- if (direction == "above") {
    if (isTRUE(inclusive)) score >= threshold else score > threshold
  } else {
    if (isTRUE(inclusive)) score <= threshold else score < threshold
  }
  hit <- !is.na(score) & cmp
  if (!any(hit)) {
    return(empty)
  }
  runs <- rle(hit)
  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1L
  keep <- which(runs$values)
  pick <- if (direction == "above") which.max else which.min

  rows <- lapply(seq_along(keep), function(k) {
    idx <- starts[keep[k]]:ends[keep[k]]
    peak <- idx[pick(score[idx])]
    data.frame(
      region_id = k,
      start = profile_df$position[idx[1]],
      end = profile_df$position[idx[length(idx)]],
      length = length(idx),
      sequence = paste(profile_df$residue[idx], collapse = ""),
      peak_pos = profile_df$position[peak],
      peak_score = score[peak],
      mean_score = mean(score[idx]),
      note = "",
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows)
}

# ── Immunological Propensity Scales ───────────────

# Kolaskar & Tongaonkar (1990) FEBS Lett 276(1-2):172-174.
# Source: IEDB B-Cell Analysis Resource (tools.iedb.org/bcell/help/).
SEQPROFILE_SCALE_KOLASKAR <- c(
  A = 1.064,
  C = 1.412,
  D = 0.866,
  E = 0.851,
  F = 1.091,
  G = 0.874,
  H = 1.105,
  I = 1.152,
  K = 0.930,
  L = 1.250,
  M = 0.826,
  N = 0.776,
  P = 1.064,
  Q = 1.015,
  R = 0.873,
  S = 1.012,
  T = 0.909,
  V = 1.383,
  W = 0.893,
  Y = 1.161
)

# Emini et al. (1985) J Virol 55(3):836-839 (fractional surface probability d_n).
# Source: IEDB B-Cell Analysis Resource (tools.iedb.org/bcell/help/).
SEQPROFILE_SCALE_EMINI <- c(
  A = 0.49,
  C = 0.26,
  D = 0.81,
  E = 0.84,
  F = 0.42,
  G = 0.48,
  H = 0.66,
  I = 0.34,
  K = 0.97,
  L = 0.40,
  M = 0.48,
  N = 0.78,
  P = 0.75,
  Q = 0.84,
  R = 0.95,
  S = 0.65,
  T = 0.70,
  V = 0.36,
  W = 0.51,
  Y = 0.76
)

# Parker, Guo & Hodges (1986) Biochemistry 25(19):5425-5432 (HPLC hydrophilicity).
# Source: IEDB B-Cell Analysis Resource (tools.iedb.org/bcell/help/).
SEQPROFILE_SCALE_PARKER <- c(
  A = 2.1,
  C = 1.4,
  D = 10.0,
  E = 7.8,
  F = -9.2,
  G = 5.7,
  H = 2.1,
  I = -8.0,
  K = 5.7,
  L = -9.2,
  M = -4.2,
  N = 7.0,
  P = 2.1,
  Q = 6.0,
  R = 4.2,
  S = 6.5,
  T = 5.2,
  V = -3.7,
  W = -10.0,
  Y = -1.9
)

# Chou & Fasman (1978) Adv Enzymol Relat Areas Mol Biol 47:45-148.
# Conformational parameters P_alpha (CHOP780201), P_beta (CHOP780202), P_turn
# (CHOP780203 / IEDB), and 4-position beta-turn bend frequencies f_i..f_{i+3}.
SEQPROFILE_SCALE_CHOU_FASMAN_ALPHA <- c(
  A = 1.42, C = 0.70, D = 1.01, E = 1.51, F = 1.13,
  G = 0.57, H = 1.00, I = 1.08, K = 1.14, L = 1.21,
  M = 1.45, N = 0.67, P = 0.57, Q = 1.11, R = 0.98,
  S = 0.77, T = 0.83, V = 1.06, W = 1.08, Y = 0.69
)

SEQPROFILE_SCALE_CHOU_FASMAN_BETA <- c(
  A = 0.83, C = 1.19, D = 0.54, E = 0.37, F = 1.38,
  G = 0.75, H = 0.87, I = 1.60, K = 0.74, L = 1.30,
  M = 1.05, N = 0.89, P = 0.55, Q = 1.10, R = 0.93,
  S = 0.75, T = 1.19, V = 1.70, W = 1.37, Y = 1.47
)

SEQPROFILE_SCALE_CHOU_FASMAN_TURN <- c(
  A = 0.66,
  C = 1.19,
  D = 1.46,
  E = 0.74,
  F = 0.60,
  G = 1.56,
  H = 0.95,
  I = 0.47,
  K = 1.01,
  L = 0.59,
  M = 0.60,
  N = 1.56,
  P = 1.52,
  Q = 0.98,
  R = 0.95,
  S = 1.43,
  T = 0.96,
  V = 0.50,
  W = 0.96,
  Y = 1.14
)

SEQPROFILE_MATRIX_CHOU_FASMAN_BEND <- rbind(
  A = c(0.060, 0.076, 0.035, 0.058),
  R = c(0.070, 0.106, 0.099, 0.085),
  D = c(0.147, 0.110, 0.179, 0.081),
  N = c(0.161, 0.083, 0.191, 0.091),
  C = c(0.149, 0.050, 0.117, 0.128),
  E = c(0.056, 0.060, 0.077, 0.064),
  Q = c(0.074, 0.098, 0.037, 0.098),
  G = c(0.102, 0.085, 0.190, 0.152),
  H = c(0.140, 0.047, 0.093, 0.054),
  I = c(0.043, 0.034, 0.013, 0.056),
  L = c(0.061, 0.025, 0.036, 0.070),
  K = c(0.055, 0.115, 0.072, 0.095),
  M = c(0.068, 0.082, 0.014, 0.055),
  F = c(0.059, 0.041, 0.065, 0.065),
  P = c(0.102, 0.301, 0.034, 0.068),
  S = c(0.120, 0.139, 0.125, 0.106),
  T = c(0.086, 0.108, 0.065, 0.079),
  W = c(0.077, 0.013, 0.064, 0.167),
  Y = c(0.082, 0.065, 0.114, 0.125),
  V = c(0.062, 0.048, 0.028, 0.053)
)

# Deleage & Roux (1987) Protein Eng 1(4):289-294 (AAindex DELR870101-04; ExPASy).
SEQPROFILE_SCALE_DR_HELIX <- c(
  A = 1.489, R = 1.224, N = 0.772, D = 0.924, C = 0.966,
  Q = 1.164, E = 1.504, G = 0.510, H = 1.003, I = 1.003,
  L = 1.236, K = 1.172, M = 1.363, F = 1.195, P = 0.492,
  S = 0.739, T = 0.785, W = 1.090, Y = 0.787, V = 0.990
)

SEQPROFILE_SCALE_DR_SHEET <- c(
  A = 0.709, R = 0.920, N = 0.604, D = 0.541, C = 1.191,
  Q = 0.840, E = 0.567, G = 0.657, H = 0.863, I = 1.799,
  L = 1.261, K = 0.721, M = 1.210, F = 1.393, P = 0.354,
  S = 0.928, T = 1.221, W = 1.306, Y = 1.266, V = 1.965
)

SEQPROFILE_SCALE_DR_COIL <- c(
  A = 0.824, R = 0.893, N = 1.167, D = 1.197, C = 0.953,
  Q = 0.947, E = 0.761, G = 1.251, H = 1.068, I = 0.886,
  L = 0.810, K = 0.897, M = 0.810, F = 0.797, P = 1.540,
  S = 1.130, T = 1.148, W = 0.941, Y = 1.109, V = 0.772
)

SEQPROFILE_SCALE_DR_TURN <- c(
  A = 0.788, R = 0.912, N = 1.572, D = 1.197, C = 0.965,
  Q = 0.997, E = 1.149, G = 1.860, H = 0.970, I = 0.240,
  L = 0.670, K = 1.302, M = 0.436, F = 0.624, P = 1.415,
  S = 1.316, T = 0.739, W = 0.546, Y = 0.895, V = 0.490
)

# Kyte & Doolittle (1982) J Mol Biol 157:105-132 hydropathy scale.
SEQPROFILE_SCALE_KD <- c(
  A = 1.8, R = -4.5, N = -3.5, D = -3.5, C = 2.5,
  Q = -3.5, E = -3.5, G = -0.4, H = -3.2, I = 4.5,
  L = 3.8, K = -3.9, M = 1.9, F = 2.8, P = -1.6,
  S = -0.8, T = -0.7, W = -0.9, Y = -1.3, V = 4.2
)

# Campen et al. (2008) Protein Pept Lett 15(9):956-963 TOP-IDP disorder scale.
SEQPROFILE_SCALE_TOP_IDP <- c(
  W = -0.884, F = -0.697, Y = -0.510, I = -0.486, M = -0.397,
  L = -0.326, V = -0.121, N = 0.007, C = 0.020, T = 0.059,
  A = 0.060, G = 0.166, R = 0.180, D = 0.192, H = 0.303,
  Q = 0.318, S = 0.341, K = 0.586, E = 0.736, P = 0.987
)

# Conchillo-Sole et al. (2007) BMC Bioinformatics 8:65 AGGRESCAN a3v scale.
SEQPROFILE_SCALE_AGGRESCAN <- c(
  I = 1.822, F = 1.754, V = 1.594, L = 1.380, Y = 1.159,
  W = 1.037, M = 0.910, C = 0.604, A = -0.036, T = -0.159,
  S = -0.294, P = -0.334, G = -0.371, H = -0.485, K = -0.584,
  Q = -0.593, R = -0.608, D = -0.637, N = -0.642, E = -0.724
)

# Henderson-Hasselbalch pKa sets matching Peptides / primary literature.
SEQPROFILE_PK_SCALES <- list(
  Lehninger = list(
    nterm = 9.69, cterm = 2.34,
    acid = c(D = 3.65, E = 4.25, C = 8.18, Y = 10.07),
    base = c(H = 6.00, K = 10.53, R = 12.48)
  ),
  Bjellqvist = list(
    nterm = 7.50, cterm = 3.55,
    acid = c(D = 4.05, E = 4.45, C = 9.00, Y = 10.00),
    base = c(H = 5.98, K = 10.00, R = 12.00)
  ),
  EMBOSS = list(
    nterm = 8.60, cterm = 3.60,
    acid = c(D = 3.90, E = 4.10, C = 8.50, Y = 10.10),
    base = c(H = 6.50, K = 10.80, R = 12.50)
  ),
  Sillero = list(
    nterm = 8.20, cterm = 3.20,
    acid = c(D = 4.00, E = 4.50, C = 9.00, Y = 10.00),
    base = c(H = 6.40, K = 10.40, R = 12.00)
  )
)

# Lupas, Van Dyke & Stock (1991) Science 252:1162-1164 Table 1 / EMBOSS Epepcoil.dat
# heptad propensities across registers a..g.
SEQPROFILE_MATRIX_LUPAS_MTK <- rbind(
  L = c(3.167, 0.297, 0.398, 3.902, 0.585, 0.501, 0.483),
  I = c(2.597, 0.098, 0.345, 0.894, 0.514, 0.471, 0.431),
  V = c(1.665, 0.403, 0.386, 0.949, 0.211, 0.342, 0.360),
  M = c(2.240, 0.370, 0.480, 1.409, 0.541, 0.772, 0.663),
  F = c(0.531, 0.076, 0.403, 0.662, 0.189, 0.106, 0.013),
  Y = c(1.417, 0.090, 0.122, 1.659, 0.190, 0.130, 0.155),
  G = c(0.045, 0.275, 0.578, 0.216, 0.211, 0.426, 0.156),
  A = c(1.297, 1.551, 1.084, 2.612, 0.377, 1.248, 0.877),
  K = c(1.375, 2.639, 1.763, 0.191, 1.815, 1.961, 2.795),
  R = c(0.659, 1.163, 1.210, 0.031, 1.358, 1.937, 1.798),
  H = c(0.347, 0.275, 0.679, 0.395, 0.294, 0.579, 0.213),
  E = c(0.262, 3.496, 3.108, 0.998, 5.685, 2.494, 3.048),
  D = c(0.030, 2.352, 2.268, 0.237, 0.663, 1.620, 1.448),
  Q = c(0.179, 2.114, 1.778, 0.631, 2.550, 1.578, 2.526),
  N = c(0.835, 1.475, 1.534, 0.039, 1.722, 2.456, 2.280),
  S = c(0.382, 0.583, 1.052, 0.419, 0.525, 0.916, 0.628),
  T = c(0.169, 0.702, 0.955, 0.654, 0.791, 0.843, 0.647),
  C = c(0.824, 0.022, 0.308, 0.152, 0.180, 0.156, 0.044),
  W = c(0.240, 0.000, 0.000, 0.456, 0.019, 0.000, 0.000),
  P = c(0.000, 0.008, 0.000, 0.013, 0.000, 0.000, 0.000)
)
colnames(SEQPROFILE_MATRIX_LUPAS_MTK) <- c("a", "b", "c", "d", "e", "f", "g")

# von Heijne (1986) Nucleic Acids Res 14(11):4683-4690 / EMBOSS Esig.euk:
# counts across positions -13..-1, +1..+2 (15 columns, N = 161 eukaryotic signal
# sequences) plus expected background count in column 16.
SEQPROFILE_ESIG_EUK_RAW <- rbind(
  A = c(16, 13, 14, 15, 20, 18, 18, 17, 25, 15, 47,  6, 80, 18,  6, 14.5),
  C = c( 3,  6,  9,  7,  9, 14,  6,  8,  5,  6, 19,  3,  9,  8,  3,  4.5),
  D = c( 0,  0,  0,  0,  0,  0,  0,  0,  5,  3,  0,  5,  0, 10, 11,  8.9),
  E = c( 0,  0,  0,  1,  0,  0,  0,  0,  3,  7,  0,  7,  0, 13, 14, 10.0),
  F = c(13,  9, 11, 11,  6,  7, 18, 13,  4,  5,  0, 13,  0,  6,  4,  5.6),
  G = c( 4,  4,  3,  6,  3, 13,  3,  2, 19, 34,  5,  7, 39, 10,  7, 12.1),
  H = c( 0,  0,  0,  0,  0,  1,  1,  0,  5,  0,  0,  6,  0,  4,  2,  3.4),
  I = c(15, 15,  8,  6, 11,  5,  4,  8,  5,  1, 10,  5,  0,  8,  7,  7.4),
  K = c( 0,  0,  0,  1,  0,  0,  1,  0,  0,  4,  0,  2,  0, 11,  9, 11.3),
  L = c(71, 68, 72, 79, 78, 45, 64, 49, 10, 23,  8, 20,  1,  8,  4, 12.1),
  M = c( 0,  3,  7,  4,  1,  6,  2,  2,  0,  0,  0,  1,  0,  1,  2,  2.7),
  N = c( 0,  1,  0,  1,  1,  0,  0,  0,  3,  3,  0, 10,  0,  4,  7,  7.1),
  P = c( 2,  0,  2,  0,  0,  4,  1,  8, 20, 14,  0,  1,  3,  0, 22,  7.4),
  Q = c( 0,  0,  0,  1,  0,  6,  1,  0, 10,  8,  0, 18,  3, 19, 10,  6.3),
  R = c( 2,  0,  0,  0,  0,  1,  0,  0,  7,  4,  0, 15,  0, 12,  9,  7.6),
  S = c( 9,  3,  8,  6, 13, 10, 15, 16, 26, 11, 23, 17, 20, 15, 10, 11.4),
  T = c( 2, 10,  5,  4,  5, 13,  7,  7, 12,  6, 17,  8,  6,  3, 10,  9.7),
  V = c(20, 25, 15, 18, 13, 15, 11, 27,  0, 12, 32,  3,  0,  8, 17, 11.1),
  W = c( 4,  3,  3,  1,  1,  2,  6,  3,  1,  3,  0,  9,  0,  2,  0,  1.8),
  Y = c( 0,  1,  4,  0,  0,  1,  3,  1,  1,  2,  0,  5,  0,  1,  7,  5.6)
)

SEQPROFILE_PWM_SIGNAL_VH <- local({
  counts <- SEQPROFILE_ESIG_EUK_RAW[, 1:15]
  expect <- SEQPROFILE_ESIG_EUK_RAW[, 16]
  for (j in seq_len(15L)) {
    zeros <- counts[, j] == 0
    # von Heijne (1986) / EMBOSS sigcleave zero pseudocount rule:
    # critical (-3, -1) positions (cols 11, 13) set ratio to 1/161; others count = 1
    counts[zeros, j] <- if (j %in% c(11L, 13L)) expect[zeros] / 161 else 1.0
  }
  log(counts / expect)
})

# Calis et al. (2013) PLoS Comput Biol 9(10):e1003266 (Table 2 & IEDB Class I
# Immunogenicity). Logarithmic amino-acid enrichment scores and nonamer
# position weights (Kullback-Leibler divergence; P1, P2, P9 = 0).
SEQPROFILE_SCALE_CALIS <- c(
  A = 0.127,
  C = -0.175,
  D = 0.072,
  E = 0.325,
  F = 0.380,
  G = 0.110,
  H = 0.105,
  I = 0.432,
  K = -0.700,
  L = -0.036,
  M = -0.570,
  N = -0.021,
  P = -0.036,
  Q = -0.376,
  R = 0.168,
  S = -0.537,
  T = 0.126,
  V = 0.134,
  W = 0.719,
  Y = -0.012
)

SEQPROFILE_WEIGHTS_CALIS_9MER <- c(
  0.00,
  0.00,
  0.10,
  0.31,
  0.30,
  0.29,
  0.26,
  0.18,
  0.00
)

# ── Immunological Scoring Helpers ─────────────────────────────────────

#' Mean amino acid scale value per window (Kolaskar, Parker, Chou-Fasman).
seqprofile_scale_mean <- function(window_seq, scale) {
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  vapply(
    strsplit(toupper(window_seq), "", fixed = TRUE),
    function(aa) {
      if (length(aa) == 0L) {
        return(NA_real_)
      }
      vals <- unname(scale[aa])
      if (anyNA(vals)) NA_real_ else mean(vals)
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

#' Kolaskar & Tongaonkar (1990) antigenicity score per window.
score_kolaskar_tongaonkar <- function(window_seq) {
  seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_KOLASKAR)
}

#' Emini et al. (1985) surface accessibility score per window:
#' S_n = prod(d_i) * (0.37)^(-w)
score_emini_surface <- function(window_seq) {
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  vapply(
    strsplit(toupper(window_seq), "", fixed = TRUE),
    function(aa) {
      w <- length(aa)
      if (w == 0L) {
        return(NA_real_)
      }
      vals <- unname(SEQPROFILE_SCALE_EMINI[aa])
      if (anyNA(vals)) NA_real_ else prod(vals) * (0.37)^(-w)
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

#' Parker et al. (1986) HPLC hydrophilicity score per window.
score_parker_hydrophilicity <- function(window_seq) {
  seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_PARKER)
}

#' Chou & Fasman (1978) beta-turn score per window.
#'
#' `turn_mode = "propensity"` returns the window mean of single-residue P_t
#' (IEDB sliding-window convention). `turn_mode = "positional"` evaluates the
#' 4-residue Chou-Fasman positional bend product `p_t * 1e4 = f_i * f_{i+1} *
#' f_{i+2} * f_{i+3} * 1e4` on each tetrapeptide (or the centred tetrapeptide
#' of a longer window), where values > 0.75 exceed Chou & Fasman's bend cutoff.
score_chou_fasman_turn <- function(window_seq, turn_mode = "propensity") {
  turn_mode <- match.arg(turn_mode, c("propensity", "positional"))
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  if (identical(turn_mode, "propensity")) {
    return(seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_CHOU_FASMAN_TURN))
  }
  bend_mat <- SEQPROFILE_MATRIX_CHOU_FASMAN_BEND
  vapply(
    strsplit(toupper(window_seq), "", fixed = TRUE),
    function(aa) {
      w <- length(aa)
      if (w < 4L) {
        seqprofile_abort(
          "Positional Chou-Fasman beta-turn scoring requires a window of at least 4 residues.",
          "seqprofile_bad_param"
        )
      }
      off <- (w - 4L) %/% 2L
      sub4 <- aa[(1L + off):(4L + off)]
      r_idx <- match(sub4, rownames(bend_mat))
      if (anyNA(r_idx)) {
        return(NA_real_)
      }
      prod(bend_mat[cbind(r_idx, 1:4)]) * 1e4
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

#' Annotate positional Chou-Fasman beta-turn regions with conformational competition.
annotate_chou_fasman_regions <- function(regions, sequence, params) {
  if (nrow(regions) == 0L) {
    return(character(0))
  }
  if (!identical(params$turn_mode, "positional")) {
    return(rep("Predicted beta-turn region (mean Pt)", nrow(regions)))
  }
  n <- nchar(sequence)
  vapply(
    seq_len(nrow(regions)),
    function(i) {
      pk <- regions$peak_pos[i]
      s4 <- max(1L, min(pk - 1L, n - 3L))
      tetra <- substring(sequence, s4, min(n, s4 + 3L))
      aa <- strsplit(tetra, "", fixed = TRUE)[[1]]
      pt <- mean(SEQPROFILE_SCALE_CHOU_FASMAN_TURN[aa])
      pa <- mean(SEQPROFILE_SCALE_CHOU_FASMAN_ALPHA[aa])
      pb <- mean(SEQPROFILE_SCALE_CHOU_FASMAN_BETA[aa])
      if (isTRUE(pt > 1.0 && pt > pa && pt > pb)) {
        sprintf(
          "Confirmed Chou-Fasman beta-turn (%s, %d-%d; Pt=%.2f > Pa=%.2f, Pb=%.2f)",
          tetra, s4, s4 + length(aa) - 1L, pt, pa, pb
        )
      } else {
        sprintf(
          "Positional bend candidate (%s, %d-%d; Pt=%.2f, Pa=%.2f, Pb=%.2f)",
          tetra, s4, s4 + length(aa) - 1L, pt, pa, pb
        )
      }
    },
    character(1)
  )
}

#' Parse a comma/space-separated mask specification (1-based indices or "C" for
#' C-terminus) into integer positions for a peptide of length `pep_len`.
parse_calis_mask <- function(mask, pep_len) {
  if (is.null(mask) || length(mask) == 0L) {
    return(integer(0))
  }
  if (is.numeric(mask)) {
    idx <- as.integer(mask[!is.na(mask)])
  } else {
    raw <- trimws(paste(as.character(mask), collapse = ","))
    if (!nzchar(raw)) {
      return(integer(0))
    }
    tokens <- toupper(strsplit(raw, "[,;[:space:]]+")[[1]])
    tokens <- tokens[nzchar(tokens)]
    idx <- vapply(
      tokens,
      function(tok) {
        if (tok %in% c("C", "CTERM", "C-TERM")) {
          as.integer(pep_len)
        } else if (grepl("^[0-9]+$", tok)) {
          as.integer(tok)
        } else {
          seqprofile_abort(
            sprintf(
              "Invalid mask token '%s'. Use 1-based positions and/or 'C' (e.g. '1,2,C').",
              tok
            ),
            "seqprofile_bad_param"
          )
        }
      },
      integer(1),
      USE.NAMES = FALSE
    )
  }
  unique(idx[idx >= 1L & idx <= pep_len])
}

#' Calis et al. (2013) MHC-I T-cell immunogenicity score for peptides of length >= 9.
#'
#' Replicates IEDB Class I Immunogenicity (`predict_immunogenicity.py`):
#' nonamers use the published 9-position weights; longer peptides insert the
#' central P5 weight (0.30) for each extra internal residue beyond 9.
score_calis_immunogenicity <- function(window_seq, mask = "1,2,C") {
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  lens <- nchar(window_seq)
  if (any(lens < 9L, na.rm = TRUE)) {
    seqprofile_abort(
      "Calis MHC-I immunogenicity requires a window/peptide length of at least 9 residues.",
      "seqprofile_bad_param"
    )
  }
  # Pre-validate and cache weights per distinct peptide length
  uniq_lens <- unique(lens[!is.na(lens)])
  w9 <- SEQPROFILE_WEIGHTS_CALIS_9MER
  weight_map <- lapply(uniq_lens, function(L) {
    wt <- if (L == 9L) w9 else c(w9[1:5], rep(w9[5], L - 9L), w9[6:9])
    m_idx <- parse_calis_mask(mask, L)
    if (length(m_idx) > 0L) {
      wt[m_idx] <- 0
    }
    wt
  })
  names(weight_map) <- as.character(uniq_lens)

  vapply(
    strsplit(toupper(window_seq), "", fixed = TRUE),
    function(aa) {
      vals <- unname(SEQPROFILE_SCALE_CALIS[aa])
      if (anyNA(vals)) {
        return(NA_real_)
      }
      sum(vals * weight_map[[as.character(length(aa))]])
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

#' Annotate Calis MHC-I immunogenicity regions with full peak L-mer peptide bounds.
annotate_calis_regions <- function(regions, sequence, params) {
  if (nrow(regions) == 0L) {
    return(character(0))
  }
  n <- nchar(sequence)
  w <- as.integer(params$window)
  left <- (w - 1L) %/% 2L
  right <- w - 1L - left
  vapply(
    seq_len(nrow(regions)),
    function(i) {
      pk <- regions$peak_pos[i]
      p_start <- max(1L, pk - left)
      p_end <- min(n, pk + right)
      top_pep <- substring(sequence, p_start, p_end)
      span_s <- max(1L, regions$start[i] - left)
      span_e <- min(n, regions$end[i] + right)
      sprintf(
        "Top %d-mer: %s (%d-%d) | Span %d-%d",
        w, top_pep, p_start, p_end, span_s, span_e
      )
    },
    character(1)
  )
}

# ── Classic Biophysical, Secondary Structure & IDR Scales / Helpers ──────────

# Karplus & Schulz (1985) Naturwissenschaften 72:212-213.
# Full 3-table neighbor-conditioned flexibility scales from AAindex:
#   KARP850101: 0 rigid neighbors
#   KARP850102: 1 rigid neighbor
#   KARP850103: 2 rigid neighbors
# Rigid neighbors are the 10 residues with overall average Bnorm < 1.00:
# A, C, F, H, I, L, M, V, W, Y.
SEQPROFILE_KS_RIGID <- c("A", "C", "F", "H", "I", "L", "M", "V", "W", "Y")

SEQPROFILE_SCALE_KS_0 <- c(
  A = 1.041, R = 1.038, N = 1.117, D = 1.033, C = 0.960,
  Q = 1.140, E = 1.094, G = 1.165, H = 0.950, I = 1.002,
  L = 0.967, K = 1.093, M = 0.947, F = 0.930, P = 1.055,
  S = 1.169, T = 1.073, W = 0.925, Y = 0.961, V = 0.982
)

SEQPROFILE_SCALE_KS_1 <- c(
  A = 0.946, R = 1.028, N = 1.006, D = 1.089, C = 0.878,
  Q = 1.025, E = 1.036, G = 1.042, H = 0.952, I = 0.892,
  L = 0.961, K = 1.082, M = 0.862, F = 0.912, P = 1.085,
  S = 1.048, T = 1.051, W = 0.917, Y = 0.930, V = 0.927
)

SEQPROFILE_SCALE_KS_2 <- c(
  A = 0.892, R = 0.901, N = 0.930, D = 0.932, C = 0.925,
  Q = 0.885, E = 0.933, G = 0.923, H = 0.894, I = 0.872,
  L = 0.921, K = 1.057, M = 0.804, F = 0.914, P = 0.932,
  S = 0.923, T = 0.934, W = 0.803, Y = 0.837, V = 0.913
)

# Backwards-compatible alias for KARP850102
SEQPROFILE_SCALE_KS_FLEX <- SEQPROFILE_SCALE_KS_1

#' Per-residue Karplus-Schulz Bnorm using 0-, 1-, or 2-rigid-neighbor tables.
seqprofile_ks_residue_bnorm <- function(sequence) {
  aa <- strsplit(toupper(as.character(sequence)[1]), "", fixed = TRUE)[[1]]
  n <- length(aa)
  if (n == 0L) {
    return(numeric(0))
  }
  is_canon <- aa %in% SEQPROFILE_AA
  is_rig <- aa %in% SEQPROFILE_KS_RIGID
  left_rig <- c(FALSE, is_rig[-n])
  right_rig <- c(is_rig[-1L], FALSE)
  n_rig <- as.integer(left_rig) + as.integer(right_rig)

  out <- rep(NA_real_, n)
  idx0 <- is_canon & n_rig == 0L
  idx1 <- is_canon & n_rig == 1L
  idx2 <- is_canon & n_rig == 2L
  out[idx0] <- unname(SEQPROFILE_SCALE_KS_0[aa[idx0]])
  out[idx1] <- unname(SEQPROFILE_SCALE_KS_1[aa[idx1]])
  out[idx2] <- unname(SEQPROFILE_SCALE_KS_2[aa[idx2]])
  out
}

#' Triangular smoothing weights for Karplus-Schulz flexibility.
#' For the default 7-residue window this gives c(0.25, 0.5, 0.75, 1, 0.75, 0.5, 0.25) / 4.
ks_triangular_weights <- function(w) {
  mid <- (w + 1) / 2
  dist <- abs(seq_len(w) - mid)
  raw <- 1 - dist / (mid)
  raw / sum(raw)
}

#' Karplus & Schulz (1985) 3-table neighbor-conditioned backbone flexibility score.
#'
#' When `sequence` and `starts` are supplied (sliding-window run), rigid-neighbor
#' counts at window edges use their true flanking residues in `sequence`.
score_karplus_schulz <- function(window_seq, sequence = NULL, starts = NULL) {
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  if (!is.null(sequence) && !is.null(starts)) {
    bnorm <- seqprofile_ks_residue_bnorm(sequence)
    lens <- nchar(window_seq)
    return(vapply(
      seq_along(window_seq),
      function(k) {
        w <- lens[k]
        if (is.na(w) || w == 0L) {
          return(NA_real_)
        }
        vals <- bnorm[starts[k]:(starts[k] + w - 1L)]
        if (anyNA(vals)) NA_real_ else sum(vals * ks_triangular_weights(w))
      },
      numeric(1),
      USE.NAMES = FALSE
    ))
  }
  vapply(
    toupper(window_seq),
    function(s) {
      w <- nchar(s)
      if (is.na(w) || w == 0L) {
        return(NA_real_)
      }
      vals <- seqprofile_ks_residue_bnorm(s)
      if (anyNA(vals)) NA_real_ else sum(vals * ks_triangular_weights(w))
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

#' Per-residue Henderson-Hasselbalch charge along an intact polypeptide chain.
#'
#' Side-chain ionizable groups are evaluated at every residue; when
#' `include_termini = TRUE`, the alpha-amino group is placed only at residue 1
#' and the alpha-carboxyl group only at residue `nchar(sequence)`, avoiding
#' artificial free-peptide termini on internal sliding windows.
seqprofile_residue_charges <- function(
  sequence,
  pH = 7.4,
  pKscale = "Lehninger",
  include_termini = TRUE
) {
  pk <- SEQPROFILE_PK_SCALES[[pKscale]]
  if (is.null(pk)) {
    seqprofile_abort(
      sprintf(
        "Unknown pKa scale '%s'. Choose one of: %s.",
        pKscale,
        paste(names(SEQPROFILE_PK_SCALES), collapse = ", ")
      ),
      "seqprofile_bad_param"
    )
  }
  aa <- strsplit(toupper(as.character(sequence)[1]), "", fixed = TRUE)[[1]]
  n <- length(aa)
  if (n == 0L) {
    return(numeric(0))
  }
  sc_map <- stats::setNames(numeric(length(SEQPROFILE_AA)), SEQPROFILE_AA)
  for (nm in names(pk$base)) {
    sc_map[[nm]] <- 1 / (1 + 10^(pH - pk$base[[nm]]))
  }
  for (nm in names(pk$acid)) {
    sc_map[[nm]] <- -1 / (1 + 10^(pk$acid[[nm]] - pH))
  }
  q <- unname(sc_map[aa])
  if (isTRUE(include_termini)) {
    if (!is.na(q[1L])) {
      q[1L] <- q[1L] + 1 / (1 + 10^(pH - pk$nterm))
    }
    if (!is.na(q[n])) {
      q[n] <- q[n] - 1 / (1 + 10^(pk$cterm - pH))
    }
  }
  q
}

#' Polypeptide sliding-window charge density (net charge per residue).
#'
#' Internal windows of `sequence` carry side-chain charges only, while the first
#' and last windows of `sequence` include the protein's true alpha-NH3+ and
#' alpha-COO- termini (unless `free_peptides = TRUE`, which treats every window
#' as an isolated cleaved oligopeptide).
score_charge_density <- function(
  window_seq,
  pH = 7.4,
  pKscale = "Lehninger",
  sequence = NULL,
  starts = NULL,
  free_peptides = FALSE
) {
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  if (!isTRUE(free_peptides) && !is.null(sequence) && !is.null(starts)) {
    res_q <- seqprofile_residue_charges(
      sequence,
      pH = pH,
      pKscale = pKscale,
      include_termini = TRUE
    )
    cs <- c(0, cumsum(ifelse(is.na(res_q), 0, res_q)))
    na_cs <- c(0L, cumsum(as.integer(is.na(res_q))))
    lens <- nchar(window_seq)
    ends <- starts + lens - 1L
    has_na <- (na_cs[ends + 1L] - na_cs[starts]) > 0L
    out <- (cs[ends + 1L] - cs[starts]) / lens
    out[has_na | lens == 0L] <- NA_real_
    return(out)
  }
  vapply(
    toupper(window_seq),
    function(s) {
      if (is.na(s) || !nzchar(s)) {
        return(NA_real_)
      }
      q <- seqprofile_residue_charges(
        s,
        pH = pH,
        pKscale = pKscale,
        include_termini = isTRUE(free_peptides)
      )
      if (anyNA(q)) NA_real_ else mean(q)
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

#' Das & Pappu (2013) PNAS 110:13392-13397 charge patterning profiles:
#' FCR (f+ + f-), NCPR (f+ - f-), or charge asymmetry ((f+ - f-)^2 / (f+ + f-)).
score_charge_pattern <- function(window_seq, charge_metric = "fcr") {
  charge_metric <- match.arg(charge_metric, c("fcr", "ncpr", "asymmetry"))
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  vapply(
    strsplit(toupper(window_seq), "", fixed = TRUE),
    function(aa) {
      w <- length(aa)
      if (w == 0L || any(!aa %in% SEQPROFILE_AA)) {
        return(NA_real_)
      }
      f_pos <- sum(aa %in% c("K", "R")) / w
      f_neg <- sum(aa %in% c("D", "E")) / w
      fcr <- f_pos + f_neg
      ncpr <- f_pos - f_neg
      if (charge_metric == "fcr") {
        fcr
      } else if (charge_metric == "ncpr") {
        ncpr
      } else {
        if (fcr == 0) 0 else (ncpr^2) / fcr
      }
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

#' Annotate Das-Pappu charge-patterning regions with Diagram-of-States class.
annotate_charge_pattern_regions <- function(regions, sequence, params) {
  if (nrow(regions) == 0L) {
    return(character(0))
  }
  n <- nchar(sequence)
  half_w <- (params$window - 1L) %/% 2L
  right_w <- params$window - 1L - half_w
  vapply(
    seq_len(nrow(regions)),
    function(i) {
      s <- max(1L, regions$start[i] - half_w)
      e <- min(n, regions$end[i] + right_w)
      aa <- strsplit(substring(sequence, s, e), "", fixed = TRUE)[[1]]
      f_pos <- mean(aa %in% c("K", "R"))
      f_neg <- mean(aa %in% c("D", "E"))
      fcr <- f_pos + f_neg
      ncpr <- f_pos - f_neg
      state <- if (fcr < 0.25) {
        "R1: Weak polyampholyte / globule"
      } else if (fcr <= 0.35 && abs(ncpr) <= 0.35) {
        "R2: Janus boundary / context-dependent"
      } else if (abs(ncpr) <= 0.35) {
        "R3: Strong polyampholyte (coil / hairpin)"
      } else if (ncpr > 0.35) {
        "R5: Basic polyelectrolyte (swollen coil)"
      } else {
        "R4: Acidic polyelectrolyte (swollen coil)"
      }
      sprintf("%s (FCR=%.2f, NCPR=%+.2f)", state, fcr, ncpr)
    },
    character(1)
  )
}

#' Trapezoidal weights for von Heijne (1992) TopPred.
#' For window = 21: 5-residue flanks ramping linearly + 11-residue flat core.
toppred_trapezoid_weights <- function(w) {
  if (w == 21L) {
    flank <- 5L
    core <- 11L
  } else {
    flank <- max(1L, as.integer(floor(w / 4)))
    core <- max(1L, w - 2L * flank)
  }
  ramp <- seq_len(flank) / (flank + 1)
  raw <- c(ramp, rep(1, core), rev(ramp))
  raw / sum(raw)
}

#' von Heijne (1992) TopPred transmembrane hydrophobicity profile using a
#' trapezoidal window over GES ("Engelman") or Wimley-White membrane scales.
score_von_heijne_tm <- function(window_seq, tm_scale = "Engelman") {
  valid_scales <- c("Engelman", "octanolScale_pH8", "interfaceScale_pH8")
  if (!tm_scale %in% valid_scales) {
    seqprofile_abort(
      sprintf(
        "Unknown transmembrane scale '%s'. Choose one of: %s.",
        tm_scale,
        paste(valid_scales, collapse = ", ")
      ),
      "seqprofile_bad_param"
    )
  }
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  # Ensure positive = hydrophobic / membrane-favorable (TopPred convention)
  scale_vals <- vapply(
    SEQPROFILE_AA,
    function(a) as.numeric(Peptides::hydrophobicity(a, scale = tm_scale)),
    numeric(1)
  )
  if (scale_vals[["I"]] < 0) {
    scale_vals <- -scale_vals
  }

  vapply(
    strsplit(toupper(window_seq), "", fixed = TRUE),
    function(aa) {
      w <- length(aa)
      if (w == 0L) {
        return(NA_real_)
      }
      vals <- unname(scale_vals[aa])
      if (anyNA(vals)) {
        return(NA_real_)
      }
      sum(vals * toppred_trapezoid_weights(w))
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

#' Split wide contiguous TopPred regions into distinct TM helices when greedy
#' non-overlapping peaks separated by at least `params$window` residues exist.
split_von_heijne_regions <- function(regions, profile, sequence, params) {
  if (nrow(regions) == 0L) {
    return(regions)
  }
  min_sep <- as.integer(params$window)
  rows <- list()
  for (i in seq_len(nrow(regions))) {
    reg <- regions[i, , drop = FALSE]
    idx <- which(
      profile$position >= reg$start &
        profile$position <= reg$end &
        !is.na(profile$score)
    )
    if (length(idx) <= min_sep) {
      rows[[length(rows) + 1L]] <- reg
      next
    }
    pos_sub <- profile$position[idx]
    sc_sub <- profile$score[idx]
    avail <- rep(TRUE, length(idx))
    peaks <- integer(0)
    while (any(avail)) {
      cand <- which(avail)
      best <- cand[which.max(sc_sub[cand])]
      if (sc_sub[best] < params$threshold) {
        break
      }
      peaks <- c(peaks, best)
      avail[abs(pos_sub - pos_sub[best]) < min_sep] <- FALSE
    }
    peaks <- sort(peaks)
    if (length(peaks) <= 1L) {
      rows[[length(rows) + 1L]] <- reg
      next
    }
    # Split at the minimum-score saddle valley between adjacent peaks
    cuts <- integer(length(peaks) - 1L)
    for (m in seq_len(length(peaks) - 1L)) {
      span <- peaks[m]:peaks[m + 1L]
      cuts[m] <- span[which.min(sc_sub[span])]
    }
    seg_starts <- c(1L, cuts + 1L)
    seg_ends <- c(cuts, length(idx))
    for (m in seq_along(seg_starts)) {
      sub_i <- idx[seg_starts[m]:seg_ends[m]]
      if (length(sub_i) == 0L) {
        next
      }
      pk <- sub_i[which.max(profile$score[sub_i])]
      rows[[length(rows) + 1L]] <- data.frame(
        region_id = 0L,
        start = profile$position[sub_i[1L]],
        end = profile$position[sub_i[length(sub_i)]],
        length = length(sub_i),
        sequence = paste(profile$residue[sub_i], collapse = ""),
        peak_pos = profile$position[pk],
        peak_score = profile$score[pk],
        mean_score = mean(profile$score[sub_i]),
        note = "",
        stringsAsFactors = FALSE
      )
    }
  }
  out <- do.call(rbind, rows)
  out$region_id <- seq_len(nrow(out))
  rownames(out) <- NULL
  out
}

#' Annotate von Heijne TopPred TM regions with certainty (putative >= 0.6,
#' certain >= 1.0) and positive-inside topology bias (K+R in 15-aa flanks),
#' anchoring the TM core on each region's hydropathy peak so juxtamembrane
#' positive-inside K/R clusters are not swallowed into the helix span.
annotate_von_heijne_regions <- function(regions, sequence, params) {
  if (nrow(regions) == 0L) {
    return(character(0))
  }
  n <- nchar(sequence)
  half_w <- (params$window - 1L) %/% 2L
  right_w <- params$window - 1L - half_w
  flank_len <- 15L

  count_kr <- function(s, e) {
    if (s > e || e < 1L || s > n) {
      return(0L)
    }
    subseq <- substring(sequence, max(1L, s), min(n, e))
    nchar(gsub("[^KR]", "", subseq))
  }

  vapply(
    seq_len(nrow(regions)),
    function(i) {
      cert <- if (regions$peak_score[i] >= 1.0) "Certain TM" else "Putative TM"
      center <- if (
        "peak_pos" %in% names(regions) && !is.na(regions$peak_pos[i])
      ) {
        as.integer(regions$peak_pos[i])
      } else {
        as.integer(round((regions$start[i] + regions$end[i]) / 2))
      }
      tm_start <- max(1L, center - half_w)
      tm_end <- min(n, center + right_w)
      kr_n <- count_kr(tm_start - flank_len, tm_start - 1L)
      kr_c <- count_kr(tm_end + 1L, tm_end + flank_len)
      orient <- if (kr_n > kr_c) {
        "N-in/C-out"
      } else if (kr_c > kr_n) {
        "N-out/C-in"
      } else {
        "Balanced flanks"
      }
      sprintf(
        "%s | Helix %d-%d | %s (N-flank K+R=%d, C-flank K+R=%d)",
        cert, tm_start, tm_end, orient, kr_n, kr_c
      )
    },
    character(1)
  )
}

#' Jameson & Wolf (1988) 5-component Antigenic Index per window.
#'
#' Combines discretized Hopp-Woods hydrophilicity (0.30), centred 6-residue
#' Emini surface probability (0.15), 3-table Karplus-Schulz flexibility (0.15),
#' Chou-Fasman positional/competitive beta-turn propensity (0.20), and
#' Deleage-Roux 4-state turn/coil classification (0.20), with optional
#' Jameson-Wolf +/-4-residue peak-broadening smoothing around peaks > 1.0.
score_jameson_wolf <- function(
  window_seq,
  broaden = FALSE,
  sequence = NULL,
  starts = NULL
) {
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  h_raw <- as.numeric(Peptides::hydrophobicity(window_seq, scale = "HoppWoods"))
  w_lens <- nchar(window_seq)

  # Centred 6-residue hexapeptide for Emini surface accessibility
  emini_sub <- if (!is.null(sequence) && !is.null(starts)) {
    n_seq <- nchar(sequence)
    centres <- starts + (w_lens - 1L) %/% 2L
    e_starts <- pmax(1L, pmin(centres - 2L, n_seq - 5L))
    substring(sequence, e_starts, pmin(n_seq, e_starts + 5L))
  } else {
    ifelse(
      w_lens > 6L,
      substring(window_seq, 1L + (w_lens - 6L) %/% 2L, 6L + (w_lens - 6L) %/% 2L),
      window_seq
    )
  }
  s_raw <- score_emini_surface(emini_sub)
  f_raw <- score_karplus_schulz(window_seq, sequence = sequence, starts = starts)

  # Chou-Fasman beta-turn term (0.20): requires P_turn > max(P_alpha, P_beta)
  pt_cf <- seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_CHOU_FASMAN_TURN)
  pa_cf <- seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_CHOU_FASMAN_ALPHA)
  pb_cf <- seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_CHOU_FASMAN_BETA)
  bend_cf <- ifelse(
    w_lens >= 4L,
    score_chou_fasman_turn(window_seq, turn_mode = "positional"),
    0
  )
  cf_turn_dom <- !is.na(pt_cf) & pt_cf > pa_cf & pt_cf > pb_cf
  cf_disc <- ifelse(
    is.na(pt_cf),
    NA_real_,
    ifelse(
      cf_turn_dom & (bend_cf >= 1.5 | (bend_cf >= 0.75 & pt_cf >= 1.2) | pt_cf >= 1.25),
      2,
      ifelse(cf_turn_dom & (bend_cf >= 0.75 | pt_cf >= 1.0), 1, 0)
    )
  )

  # Deleage-Roux 4-state secondary-structure term (0.20): turn = +2, coil = +1, helix/sheet = 0
  dr_h <- seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_DR_HELIX)
  dr_e <- seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_DR_SHEET)
  dr_t <- seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_DR_TURN)
  dr_c <- seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_DR_COIL)
  dr_disc <- ifelse(
    is.na(dr_t),
    NA_real_,
    ifelse(
      dr_t > 1.0 & dr_t >= pmax(dr_h, dr_e, dr_c),
      2,
      ifelse(dr_c > pmax(dr_h, dr_e), 1, 0)
    )
  )

  h_disc <- ifelse(
    h_raw > 0.5, 2,
    ifelse(h_raw > 0.0, 1, ifelse(h_raw > -0.4, -1, -2))
  )
  s_disc <- ifelse(s_raw >= 1.0, 1, 0)
  f_disc <- ifelse(f_raw >= 1.0, 1, 0)

  ai <- 0.30 * h_disc + 0.15 * s_disc + 0.15 * f_disc + 0.20 * cf_disc + 0.20 * dr_disc

  if (isTRUE(broaden) && length(ai) >= 3L) {
    smoothed <- ai
    n_ai <- length(ai)
    for (p in seq_len(n_ai)) {
      if (is.na(ai[p]) || ai[p] <= 1.0) {
        next
      }
      # Local peak check within immediate neighbors and no dominant helix/sheet
      left_ok <- p == 1L || is.na(ai[p - 1L]) || ai[p] >= ai[p - 1L]
      right_ok <- p == n_ai || is.na(ai[p + 1L]) || ai[p] >= ai[p + 1L]
      non_helix <- isTRUE(cf_disc[p] > 0 || dr_disc[p] > 0)
      if (left_ok && right_ok && non_helix) {
        for (off in c(-4L:-1L, 1L:4L)) {
          q <- p + off
          if (
            q >= 1L &&
              q <= n_ai &&
              !is.na(ai[q]) &&
              (is.null(starts) || abs(starts[q] - starts[p]) == abs(off))
          ) {
            cand <- ai[q] + 0.2 * (5 - abs(off)) * ai[p]
            smoothed[q] <- min(1.7, max(smoothed[q], cand))
          }
        }
      }
    }
    ai <- smoothed
  }
  ai
}

#' FoldIndex (Prilusky et al., 2005; Uversky et al., 2000) sliding-window IDR proxy.
#'
#' I_F = 2.785 * <H_scaled> - |<R>| - 1.151
#' where <H_scaled> is mean Kyte-Doolittle hydropathy rescaled to [0, 1]
#' via (KD + 4.5) / 9, and |<R>| is absolute mean polypeptide net charge per
#' residue (without artificial internal free termini).
score_foldindex <- function(
  window_seq,
  pH = 7.4,
  pKscale = "Lehninger",
  sequence = NULL,
  starts = NULL
) {
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  kd <- seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_KD)
  h_scaled <- (kd + 4.5) / 9.0
  abs_charge <- abs(score_charge_density(
    window_seq,
    pH = pH,
    pKscale = pKscale,
    sequence = sequence,
    starts = starts,
    free_peptides = FALSE
  ))
  2.785 * h_scaled - abs_charge - 1.151
}

#' Deleage & Roux (1987) secondary-structure conformational propensity per window.
score_deleage_roux <- function(window_seq, ss_state = "helix") {
  ss_state <- match.arg(ss_state, c("helix", "sheet", "turn", "coil"))
  scale <- switch(
    ss_state,
    helix = SEQPROFILE_SCALE_DR_HELIX,
    sheet = SEQPROFILE_SCALE_DR_SHEET,
    turn = SEQPROFILE_SCALE_DR_TURN,
    coil = SEQPROFILE_SCALE_DR_COIL
  )
  seqprofile_scale_mean(window_seq, scale)
}

#' Annotate Deleage-Roux secondary-structure regions with 4-state comparison.
annotate_deleage_roux_regions <- function(regions, sequence, params) {
  if (nrow(regions) == 0L) {
    return(character(0))
  }
  st <- if (is.null(params$ss_state)) "helix" else params$ss_state
  labels <- c(
    helix = "alpha-helix",
    sheet = "beta-sheet",
    turn = "beta-turn",
    coil = "random coil"
  )
  n <- nchar(sequence)
  half_w <- (params$window - 1L) %/% 2L
  right_w <- params$window - 1L - half_w
  vapply(
    seq_len(nrow(regions)),
    function(i) {
      s <- max(1L, regions$start[i] - half_w)
      e <- min(n, regions$end[i] + right_w)
      subseq <- substring(sequence, s, e)
      means <- c(
        helix = seqprofile_scale_mean(subseq, SEQPROFILE_SCALE_DR_HELIX),
        sheet = seqprofile_scale_mean(subseq, SEQPROFILE_SCALE_DR_SHEET),
        turn = seqprofile_scale_mean(subseq, SEQPROFILE_SCALE_DR_TURN),
        coil = seqprofile_scale_mean(subseq, SEQPROFILE_SCALE_DR_COIL)
      )
      best <- names(which.max(means))[1L]
      if (identical(best, st)) {
        sprintf("Dominant %s (mean %.2f)", labels[[st]], means[[st]])
      } else {
        sprintf(
          "Elevated %s (%.2f), competing %s (%.2f)",
          labels[[st]], means[[st]], labels[[best]], means[[best]]
        )
      }
    },
    character(1)
  )
}

#' Lupas, Van Dyke & Stock (1991) COILS / EMBOSS pepcoil coiled-coil probability.
#'
#' Evaluates the geometric-mean heptad propensity across all 7 register frames
#' using the MTK matrix (`Epepcoil.dat`) and converts the maximal frame score S
#' to coiled-coil probability via `G_cc(S) / (30 * G_g(S) + G_cc(S))` with
#' `G_cc ~ N(1.63, 0.24^2)` and `G_g ~ N(0.77, 0.20^2)`.
score_coiled_coil_lupas <- function(window_seq) {
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  mat <- SEQPROFILE_MATRIX_LUPAS_MTK
  vapply(
    strsplit(toupper(window_seq), "", fixed = TRUE),
    function(aa) {
      w <- length(aa)
      if (w == 0L) {
        return(NA_real_)
      }
      r_idx <- match(aa, rownames(mat))
      if (anyNA(r_idx)) {
        return(NA_real_)
      }
      best <- 0
      pos_idx <- seq_len(w) - 1L
      for (fr in 0:6) {
        cols <- ((pos_idx + fr) %% 7L) + 1L
        vals <- mat[cbind(r_idx, cols)]
        gmean <- if (any(vals <= 0)) 0 else exp(mean(log(vals)))
        if (gmean > best) {
          best <- gmean
        }
      }
      log_gcc <- stats::dnorm(best, mean = 1.63, sd = 0.24, log = TRUE)
      log_gg <- stats::dnorm(best, mean = 0.77, sd = 0.20, log = TRUE)
      stats::plogis(log_gcc - log_gg - log(30))
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

#' Annotate Lupas coiled-coil regions with dominant heptad register at the peak.
annotate_coiled_coil_regions <- function(regions, sequence, params) {
  if (nrow(regions) == 0L) {
    return(character(0))
  }
  mat <- SEQPROFILE_MATRIX_LUPAS_MTK
  reg_names <- colnames(mat)
  n <- nchar(sequence)
  w <- as.integer(params$window)
  left <- (w - 1L) %/% 2L
  vapply(
    seq_len(nrow(regions)),
    function(i) {
      pk <- regions$peak_pos[i]
      s <- max(1L, min(pk - left, n - w + 1L))
      aa <- strsplit(substring(sequence, s, s + w - 1L), "", fixed = TRUE)[[1]]
      r_idx <- match(aa, rownames(mat))
      best_g <- -1
      best_fr <- 0L
      pos_idx <- seq_along(aa) - 1L
      for (fr in 0:6) {
        cols <- ((pos_idx + fr) %% 7L) + 1L
        vals <- mat[cbind(r_idx, cols)]
        gm <- if (any(vals <= 0)) 0 else exp(mean(log(vals)))
        if (gm > best_g) {
          best_g <- gm
          best_fr <- fr
        }
      }
      pk_reg <- reg_names[((pk - s + best_fr) %% 7L) + 1L]
      sprintf(
        "Coiled-coil domain (span %d-%d; peak heptad score=%.2f, pos %d='%s')",
        max(1L, regions$start[i] - left),
        min(n, regions$end[i] + (w - 1L - left)),
        best_g,
        pk,
        pk_reg
      )
    },
    character(1)
  )
}

#' von Heijne (1986) / EMBOSS sigcleave eukaryotic signal-peptidase PWM score.
#'
#' Evaluates the 15-position (-13..-1, +1..+2) log-odds weight matrix on each
#' 15-residue window; cleavage occurs between residue 13 (-1) and residue 14 (+1).
score_signal_von_heijne <- function(window_seq) {
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  pwm <- SEQPROFILE_PWM_SIGNAL_VH
  vapply(
    strsplit(toupper(window_seq), "", fixed = TRUE),
    function(aa) {
      if (length(aa) != 15L) {
        seqprofile_abort(
          "von Heijne signal-peptide PWM requires an exact 15-residue (-13..+2) window.",
          "seqprofile_bad_param"
        )
      }
      r_idx <- match(aa, rownames(pwm))
      if (anyNA(r_idx)) {
        return(NA_real_)
      }
      sum(pwm[cbind(r_idx, 1:15)])
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

#' Annotate von Heijne signal-peptidase cleavage peaks with junction and N-term context.
annotate_signal_von_heijne_regions <- function(regions, sequence, params) {
  if (nrow(regions) == 0L) {
    return(character(0))
  }
  n <- nchar(sequence)
  max_sp <- if (is.null(params$max_sp_len) || is.na(params$max_sp_len)) {
    70L
  } else {
    as.integer(params$max_sp_len)
  }
  vapply(
    seq_len(nrow(regions)),
    function(i) {
      pk <- regions$peak_pos[i] # residue -1
      r_m3 <- if (pk >= 3L) substring(sequence, pk - 2L, pk - 2L) else "-"
      r_m1 <- substring(sequence, pk, pk)
      r_p1 <- if (pk < n) substring(sequence, pk + 1L, pk + 1L) else "-"
      if (pk >= 13L && pk <= max_sp) {
        sprintf(
          "Predicted signal peptidase cleavage: %s%d|%s%d ((-3,-1)=%s,%s; signal peptide 1-%d)",
          r_m1, pk, r_p1, pk + 1L, r_m3, r_m1, pk
        )
      } else {
        sprintf(
          "Internal cleavage-like motif at %s%d|%s%d (pos %d > %d aa N-terminal signal zone)",
          r_m1, pk, r_p1, pk + 1L, pk, max_sp
        )
      }
    },
    character(1)
  )
}

#' Campen et al. (2008) TOP-IDP compositional intrinsic disorder propensity.
score_top_idp <- function(window_seq) {
  seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_TOP_IDP)
}

#' Wootton & Federhen (1993) SEG local Shannon sequence complexity (in bits).
score_shannon_complexity <- function(window_seq) {
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  vapply(
    strsplit(toupper(window_seq), "", fixed = TRUE),
    function(aa) {
      w <- length(aa)
      if (w == 0L || any(!aa %in% SEQPROFILE_AA)) {
        return(NA_real_)
      }
      counts <- tabulate(match(aa, SEQPROFILE_AA), nbins = 20L)
      p <- counts[counts > 0L] / w
      -sum(p * log2(p))
    },
    numeric(1),
    USE.NAMES = FALSE
  )
}

#' Annotate low-complexity Shannon entropy regions with dominant residue composition.
annotate_shannon_regions <- function(regions, sequence, params) {
  if (nrow(regions) == 0L) {
    return(character(0))
  }
  n <- nchar(sequence)
  half_w <- (params$window - 1L) %/% 2L
  right_w <- params$window - 1L - half_w
  vapply(
    seq_len(nrow(regions)),
    function(i) {
      s <- max(1L, regions$start[i] - half_w)
      e <- min(n, regions$end[i] + right_w)
      aa <- strsplit(substring(sequence, s, e), "", fixed = TRUE)[[1]]
      tab <- sort(table(aa), decreasing = TRUE)
      top_n <- min(2L, length(tab))
      top_lbl <- paste(names(tab)[seq_len(top_n)], collapse = "/")
      pct <- round(100 * sum(tab[seq_len(top_n)]) / length(aa))
      sprintf("Low-complexity region (%s-rich, %d%%)", top_lbl, pct)
    },
    character(1)
  )
}

#' Conchillo-Sole et al. (2007) AGGRESCAN a4v sliding-window aggregation propensity.
score_aggrescan <- function(window_seq) {
  seqprofile_scale_mean(window_seq, SEQPROFILE_SCALE_AGGRESCAN)
}

#' Reversed-phase C18 HPLC peptide retention propensity via Peptides scales.
score_rplc_retention <- function(window_seq, rplc_scale = "Cowan3.4") {
  valid_scales <- c("Cowan3.4", "Cowan7.5", "Wilson", "BullBreese")
  if (!rplc_scale %in% valid_scales) {
    seqprofile_abort(
      sprintf(
        "Unknown RP-LC scale '%s'. Choose one of: %s.",
        rplc_scale,
        paste(valid_scales, collapse = ", ")
      ),
      "seqprofile_bad_param"
    )
  }
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  vals <- as.numeric(Peptides::hydrophobicity(window_seq, scale = rplc_scale))
  # BullBreese is surface-tension delta (negative for hydrophobic Ile/Leu); orient positive = stronger C18 retention
  if (identical(rplc_scale, "BullBreese")) {
    ile_ref <- as.numeric(Peptides::hydrophobicity("I", scale = "BullBreese"))
    if (ile_ref < 0) {
      vals <- -vals
    }
  }
  vals
}

#' Boman (2003) protein-binding potential sliding-window profile (kcal/mol).
score_boman_binding <- function(window_seq) {
  if (length(window_seq) == 0L) {
    return(numeric(0))
  }
  as.numeric(Peptides::boman(window_seq))
}

#' Registry of sequence-profiling algorithms.
#'
#' One entry per algorithm. `defaults` lists exactly the parameters the
#' algorithm takes (the module renders a control for each); `score_fn` receives
#' the window subsequences (canonical residues only), resolved parameters `p`,
#' and sequence context `ctx = list(sequence, starts)` and returns one score per
#' window.
seqprofile_registry <- function() {
  list(
    # ── Physicochemical ──────────────────────────────────────────────────────
    charge_lehninger = list(
      id = "charge_lehninger",
      name = "Charge Density (Henderson-Hasselbalch)",
      category = "Physicochemical",
      y_label = "Net charge per residue",
      defaults = list(
        window = 9L,
        pH = 7.4,
        pKscale = "Lehninger",
        threshold = 0
      ),
      direction = "above",
      inclusive = FALSE,
      baseline = 0,
      needs_peptides = FALSE,
      region_note = "Net positive segment",
      validate_fn = function(p) {
        if (!p$pKscale %in% names(SEQPROFILE_PK_SCALES)) {
          seqprofile_abort(
            sprintf(
              "Unknown pKa scale '%s'. Choose one of: %s.",
              p$pKscale,
              paste(names(SEQPROFILE_PK_SCALES), collapse = ", ")
            ),
            "seqprofile_bad_param"
          )
        }
      },
      score_fn = function(window_seq, p, ctx = NULL) {
        score_charge_density(
          window_seq,
          pH = p$pH,
          pKscale = p$pKscale,
          sequence = ctx$sequence,
          starts = ctx$starts,
          free_peptides = FALSE
        )
      },
      interpretation = list(
        summary = "Polypeptide sliding-window net charge per residue at the chosen pH and pKa scale (Lehninger, Bjellqvist, EMBOSS, or Sillero), placing free alpha-NH3+ and alpha-COO- groups only at the true N- and C-termini of the sequence.",
        reading = "Positive values (> 0) mark basic (Lys/Arg/His-rich) stretches, negative values (< 0) acidic (Asp/Glu-rich) stretches, and 0 marks strictly uncharged or charge-balanced segments.",
        thresholds = "Default window is 9 residues at pH 7.4 with a strict > 0 threshold so uncharged neutral cores (0.0) are not misclassified as net positive.",
        caveats = "Internal windows are evaluated as peptide-bonded backbone segments without artificial cleaved termini. Ionization uses intrinsic pKa constants and ignores tertiary electrostatic shifts.",
        reference = "Moore DS (1985) Biochem Educ 13:10-11; Nelson DL, Cox MM, Lehninger Principles of Biochemistry; Bjellqvist B et al. (1993) Electrophoresis 14:1023-1031."
      )
    ),
    charge_pattern_ncpr = list(
      id = "charge_pattern_ncpr",
      name = "Charge Patterning & FCR (Das-Pappu)",
      category = "Physicochemical",
      y_label = "Fraction of charged residues (FCR)",
      y_label_fn = function(p) {
        switch(
          p$charge_metric,
          ncpr = "Net charge per residue (NCPR = f+ - f-)",
          asymmetry = "Charge asymmetry ((f+ - f-)^2 / FCR)",
          "Fraction of charged residues (FCR = f+ + f-)"
        )
      },
      defaults = list(
        window = 15L,
        charge_metric = "fcr",
        threshold = 0.30
      ),
      min_window = 5L,
      direction = "above",
      inclusive_fn = function(p) !identical(p$charge_metric, "ncpr") || !identical(p$threshold, 0),
      baseline = 0.25,
      baseline_fn = function(p) {
        switch(p$charge_metric, ncpr = 0.0, asymmetry = 0.10, 0.25)
      },
      needs_peptides = FALSE,
      region_note = "Charged polyampholyte / polyelectrolyte segment",
      region_note_fn = annotate_charge_pattern_regions,
      validate_fn = function(p) {
        if (!p$charge_metric %in% c("fcr", "ncpr", "asymmetry")) {
          seqprofile_abort(
            "Unknown charge metric. Choose 'fcr', 'ncpr', or 'asymmetry'.",
            "seqprofile_bad_param"
          )
        }
      },
      score_fn = function(window_seq, p, ctx = NULL) {
        score_charge_pattern(window_seq, charge_metric = p$charge_metric)
      },
      interpretation = list(
        summary = "Sliding-window Das-Pappu conformational charge descriptors based on strong physiological electrolytes (f+ = K+R, f- = D+E): Fraction of Charged Residues (FCR), Net Charge Per Residue (NCPR), or Charge Asymmetry.",
        reading = "High FCR (>= 0.30) marks polyampholyte or polyelectrolyte segments prone to extended coils, hairpins, or biomolecular condensate phase separation; each called region is annotated with its Das-Pappu Diagram-of-States class (R1-R5).",
        thresholds = "Das & Pappu (2013) place the globule-to-janus/coil FCR transitions at 0.25 (baseline) and 0.30-0.35 (default threshold 0.30 over a 15-residue window). Switch metric to NCPR or Charge Asymmetry to inspect charge imbalance.",
        caveats = "Counts integer K/R (+) and D/E (-) fractions at neutral pH; use Henderson-Hasselbalch Charge Density to model extreme pH titration or His/Cys protonation.",
        reference = "Das RK, Pappu RV (2013) Proc Natl Acad Sci USA 110(33):13392-13397."
      )
    ),
    hydropathy_kd = list(
      id = "hydropathy_kd",
      name = "Hydropathy (Kyte-Doolittle)",
      category = "Physicochemical",
      y_label = "Mean hydropathy (Kyte-Doolittle)",
      defaults = list(window = 9L, threshold = 0),
      direction = "above",
      baseline = 0,
      region_note = "Hydrophobic segment",
      score_fn = function(window_seq, p, ctx = NULL) {
        Peptides::hydrophobicity(window_seq, scale = "KyteDoolittle")
      },
      interpretation = list(
        summary = "Mean Kyte-Doolittle hydropathy of the residues in each window.",
        reading = "Positive = hydrophobic (likely buried or membrane-embedded), negative = hydrophilic (likely solvent-exposed). Note the sign is opposite to Hopp-Woods.",
        thresholds = "A window of 9 suits surface / interior patterns of globular proteins (threshold 0). To look for membrane-spanning segments use a window of 19 and a threshold of 1.6, as proposed by Kyte and Doolittle.",
        caveats = "A hydropathy peak is suggestive, not proof, of a transmembrane helix; signal peptides also score high.",
        reference = "Kyte J, Doolittle RF (1982) J Mol Biol 157:105-132. Computed with Peptides::hydrophobicity(scale = \"KyteDoolittle\")."
      )
    ),
    hydrophilicity_hw = list(
      id = "hydrophilicity_hw",
      name = "Hydrophilicity (Hopp-Woods)",
      category = "Physicochemical",
      y_label = "Mean hydrophilicity (Hopp-Woods)",
      defaults = list(window = 6L, threshold = 0),
      direction = "above",
      baseline = 0,
      region_note = "Hydrophilic segment",
      score_fn = function(window_seq, p, ctx = NULL) {
        Peptides::hydrophobicity(window_seq, scale = "HoppWoods")
      },
      interpretation = list(
        summary = "Mean Hopp-Woods hydrophilicity of the residues in each window.",
        reading = "Positive = hydrophilic, likely surface-exposed; negative = hydrophobic. Note the sign is opposite to Kyte-Doolittle.",
        thresholds = "Hopp and Woods used a 6-residue window and looked for the highest peaks as candidate antigenic determinants; the 0 line separates net hydrophilic from net hydrophobic windows.",
        caveats = "With an even window the score is reported at the residue just left of the window midpoint. Hydrophilicity alone is a weak predictor of epitopes.",
        reference = "Hopp TP, Woods KR (1981) Proc Natl Acad Sci USA 78:3824-3828. Computed with Peptides::hydrophobicity(scale = \"HoppWoods\")."
      )
    ),
    hydrophilicity_parker = list(
      id = "hydrophilicity_parker",
      name = "Hydrophilicity (Parker HPLC)",
      category = "Physicochemical",
      y_label = "Mean hydrophilicity (Parker)",
      defaults = list(window = 7L, threshold = 0),
      direction = "above",
      baseline = 0,
      needs_peptides = FALSE,
      region_note = "Hydrophilic / surface loop",
      score_fn = function(window_seq, p, ctx = NULL) {
        score_parker_hydrophilicity(window_seq)
      },
      interpretation = list(
        summary = "Mean hydrophilicity per window based on reversed-phase HPLC peptide retention times (scale ranges from -10.0 for Trp to +10.0 for Asp).",
        reading = "Positive peaks mark hydrophilic, solvent-exposed stretches often associated with linear B-cell epitopes; negative valleys correspond to hydrophobic segments.",
        thresholds = "Parker et al. used a 7-residue window with the score assigned to the central (4th) residue. The 0 line separates net hydrophilic from net hydrophobic windows; you can raise the threshold to the sequence mean to isolate top peaks.",
        caveats = "Hydrophilicity correlates with solvent accessibility rather than antibody binding directly; combine with beta-turn and surface accessibility profiles.",
        reference = "Parker JMR, Guo D, Hodges RS (1986) Biochemistry 25(19):5425-5432; scale values from IEDB B-Cell Analysis Resource."
      )
    ),
    rplc_retention = list(
      id = "rplc_retention",
      name = "Reversed-Phase C18 Retention (LC-MS)",
      category = "Physicochemical",
      y_label = "RP-HPLC C18 retention propensity",
      y_label_fn = function(p) {
        sprintf("RP-LC C18 retention index (%s)", p$rplc_scale)
      },
      defaults = list(
        window = 9L,
        rplc_scale = "Cowan3.4",
        threshold = 0.0
      ),
      min_window = 3L,
      direction = "above",
      baseline = 0.0,
      region_note = "Strongly retained hydrophobic LC segment",
      validate_fn = function(p) {
        if (!p$rplc_scale %in% c("Cowan3.4", "Cowan7.5", "Wilson", "BullBreese")) {
          seqprofile_abort(
            "Unknown RP-LC scale. Choose 'Cowan3.4', 'Cowan7.5', 'Wilson', or 'BullBreese'.",
            "seqprofile_bad_param"
          )
        }
      },
      score_fn = function(window_seq, p, ctx = NULL) {
        score_rplc_retention(window_seq, rplc_scale = p$rplc_scale)
      },
      interpretation = list(
        summary = "Reversed-phase C18 liquid-chromatography retention propensity per window, defaulting to Cowan & Whittaker's acidic mobile-phase scale (pH 3.4, matching 0.1% formic acid / TFA LC-MS/MS gradients).",
        reading = "High positive stretches retain strongly on C18 stationary phases (capturing strong aromatic Trp/Phe retention missed by Kyte-Doolittle); deeply negative stretches risk poor C18 trapping or void-volume wash-through.",
        thresholds = "Default 9-residue window with 0.0 baseline on Cowan pH 3.4; switch to Cowan pH 7.5 (high-pH RP fractionation), Wilson C18, or Bull-Breese surface tension as needed.",
        caveats = "Models local sequence composition retention propensity rather than peptide-length-corrected SSRCalc elution times.",
        reference = "Cowan R, Whittaker RG (1990) Pept Res 3(2):75-80; Wilson KJ et al. (1981) Biochem J 199:31-41. Computed via Peptides::hydrophobicity()."
      )
    ),

    # ── Structural / Membrane ────────────────────────────────────────────────
    flexibility_ks = list(
      id = "flexibility_ks",
      name = "Backbone Flexibility (Karplus-Schulz)",
      category = "Structural / Membrane",
      y_label = "Flexibility index (Bnorm)",
      defaults = list(window = 7L, threshold = 1.0),
      min_window = 3L,
      direction = "above",
      baseline = 1.0,
      needs_peptides = FALSE,
      region_note = "Flexible loop / segment",
      score_fn = function(window_seq, p, ctx = NULL) {
        score_karplus_schulz(
          window_seq,
          sequence = ctx$sequence,
          starts = ctx$starts
        )
      },
      interpretation = list(
        summary = "Full 3-table neighbor-conditioned Karplus & Schulz backbone flexibility derived from normalized crystallographic alpha-carbon B-factors (AAindex KARP850101, KARP850102, KARP850103).",
        reading = "Each residue is scored from the 0-, 1-, or 2-rigid-neighbor table according to its flanking residues (rigid set: A, C, F, H, I, L, M, V, W, Y) and smoothed with triangular weights. Values >= 1.0 mark flexible loops/linkers.",
        thresholds = "The default 7-residue window uses Karplus-Schulz triangular weights (0.25, 0.50, 0.75, 1.00, 0.75, 0.50, 0.25) / 4 with a 1.0 baseline.",
        caveats = "Sequence-terminal residues have at most one flanking neighbor. High segmental flexibility correlates with surface exposure, protease accessibility, and linear B-cell epitopes.",
        reference = "Karplus PA, Schulz GE (1985) Naturwissenschaften 72:212-213; AAindex KARP850101-KARP850103."
      )
    ),
    secstruct_deleroux = list(
      id = "secstruct_deleroux",
      name = "Secondary Structure Propensity (Deleage-Roux)",
      category = "Structural / Membrane",
      y_label = "Conformational propensity",
      y_label_fn = function(p) {
        lbl <- switch(
          p$ss_state,
          sheet = "Beta-sheet propensity (Pb)",
          turn = "Beta-turn propensity (Pt)",
          coil = "Random-coil propensity (Pc)",
          "Alpha-helix propensity (Pa)"
        )
        paste(lbl, "[Deleage-Roux]")
      },
      defaults = list(
        window = 7L,
        ss_state = "helix",
        threshold = 1.0
      ),
      min_window = 3L,
      direction = "above",
      baseline = 1.0,
      needs_peptides = FALSE,
      region_note = "Predicted secondary-structure element",
      region_note_fn = annotate_deleage_roux_regions,
      validate_fn = function(p) {
        if (!p$ss_state %in% c("helix", "sheet", "turn", "coil")) {
          seqprofile_abort(
            "Unknown secondary-structure state. Choose 'helix', 'sheet', 'turn', or 'coil'.",
            "seqprofile_bad_param"
          )
        }
      },
      score_fn = function(window_seq, p, ctx = NULL) {
        score_deleage_roux(window_seq, ss_state = p$ss_state)
      },
      interpretation = list(
        summary = "Sliding-window conformational propensity across all four Kabsch-Sander DSSP structural states (alpha-helix, beta-sheet, beta-turn, random coil) from Deleage & Roux (1987).",
        reading = "Values above 1.0 indicate above-average propensity for the chosen state. The regions table compares all four states across each hit and flags whether the chosen state is dominant or competing.",
        thresholds = "Default 7-residue window and 1.0 random-expectation baseline. Stack alpha-helix and beta-sheet tracks together to inspect structural domain architecture.",
        caveats = "Single-residue conformational propensities ignore long-range beta-sheet hydrogen-bonding partners and evolutionary MSA context.",
        reference = "Deleage G, Roux B (1987) Protein Eng 1(4):289-294 (AAindex DELR870101-DELR870104)."
      )
    ),
    betaturn_chou_fasman = list(
      id = "betaturn_chou_fasman",
      name = "Beta-Turn Propensity (Chou-Fasman)",
      category = "Structural / Membrane",
      y_label = "Positional bend probability (pt x 10^4)",
      y_label_fn = function(p) {
        if (identical(p$turn_mode, "positional")) {
          "Positional bend probability (pt x 10^4)"
        } else {
          "Mean beta-turn propensity (Pt)"
        }
      },
      defaults = list(
        window = 4L,
        turn_mode = "positional",
        threshold = 0.75
      ),
      min_window = 4L,
      direction = "above",
      baseline = 0.75,
      baseline_fn = function(p) {
        if (identical(p$turn_mode, "positional")) 0.75 else 1.0
      },
      needs_peptides = FALSE,
      region_note = "Predicted beta-turn region",
      region_note_fn = annotate_chou_fasman_regions,
      validate_fn = function(p) {
        if (!p$turn_mode %in% c("positional", "propensity")) {
          seqprofile_abort(
            "Unknown Chou-Fasman mode. Choose 'positional' or 'propensity'.",
            "seqprofile_bad_param"
          )
        }
      },
      score_fn = function(window_seq, p, ctx = NULL) {
        score_chou_fasman_turn(window_seq, turn_mode = p$turn_mode)
      },
      interpretation = list(
        summary = "Chou & Fasman (1978) 4-position tetrapeptide beta-turn bend probability (pt = f_i * f_{i+1} * f_{i+2} * f_{i+3} x 10^4) with conformational competition annotation (Pt > 1.00 and Pa < Pt > Pb), or IEDB 1D Pt window averaging.",
        reading = "In positional mode, peaks > 0.75 (x 10^-4) identify sequence tetrapeptides matching the stereochemical i..i+3 turn profile (e.g. Pro strongly favored at i+1 but disfavored at i+2); notes confirm whether Pt dominates Pa and Pb.",
        thresholds = "Positional mode defaults to a 4-residue tetrapeptide window with Chou & Fasman's 0.75 (x 10^-4) cutoff. If switching to 1D 'propensity' mode (IEDB convention), set window = 7 and threshold = 1.0.",
        caveats = "Positional bend probabilities span a wider dynamic range than 1D propensities because four site frequencies are multiplied.",
        reference = "Chou PY, Fasman GD (1978) Adv Enzymol Relat Areas Mol Biol 47:45-148; AAindex CHOP780201-CHOP780203."
      )
    ),
    coiled_coil_lupas = list(
      id = "coiled_coil_lupas",
      name = "Coiled-Coil Probability (Lupas COILS)",
      category = "Structural / Membrane",
      y_label = "Coiled-coil probability",
      defaults = list(window = 28L, threshold = 0.50),
      min_window = 14L,
      direction = "above",
      baseline = 0.50,
      needs_peptides = FALSE,
      region_note = "Predicted coiled-coil domain",
      region_note_fn = annotate_coiled_coil_regions,
      score_fn = function(window_seq, p, ctx = NULL) {
        score_coiled_coil_lupas(window_seq)
      },
      interpretation = list(
        summary = "Lupas, Van Dyke & Stock (1991) COILS / EMBOSS pepcoil coiled-coil probability, evaluating geometric-mean heptad (a-b-c-d-e-f-g) propensities across all 7 register frames and mapping the maximal score via coiled-coil vs. globular Gaussians (1:30 prior).",
        reading = "Probabilities range from 0 to 1. Values >= 0.50 (and especially >= 0.80-0.99) indicate canonical alpha-helical coiled-coil oligomerization domains (e.g. leucine zippers). Clicking a region opens a 102.85-degree heptad helical wheel.",
        thresholds = "Lupas et al. recommend a 28-residue (4-heptad) window for de novo coiled-coil discovery and 21 or 14 residues to resolve domain boundaries or short heptad repeats; default probability cutoff is 0.50.",
        caveats = "Highly charged alpha-helices without true hydrophobic a/d packing can occasionally produce moderate scores at shorter (14-aa) windows; confirm core packing on the heptad wheel.",
        reference = "Lupas A, Van Dyke M, Stock J (1991) Science 252(5009):1162-1164; EMBOSS pepcoil (Epepcoil.dat)."
      )
    ),
    hmoment_eisenberg = list(
      id = "hmoment_eisenberg",
      name = "Amphiphilicity (Eisenberg hydrophobic moment)",
      category = "Structural / Membrane",
      y_label = "Hydrophobic moment (uH)",
      defaults = list(window = 11L, angle = 100, threshold = NA_real_),
      direction = "above",
      baseline = NA_real_,
      region_note = "Amphiphilic segment",
      score_fn = function(window_seq, p, ctx = NULL) {
        Peptides::hmoment(window_seq, angle = p$angle, window = p$window)
      },
      interpretation = list(
        summary = "Hydrophobic moment of each window: how strongly hydrophobic residues cluster on one face of a periodic structure with the chosen rotation angle per residue.",
        reading = "Higher values = more amphiphilic (one hydrophobic and one polar face). Values are never negative. Low values mean hydrophobicity is spread evenly around the axis.",
        thresholds = "Default window is 11 residues. Angles: 100 deg (alpha-helix), 102.85 deg (coiled-coil 3.5 res/turn), 120 deg (3_10/PPII helix), 160 deg (twisted beta-strand), 180 deg (flat beta-strand). Enter e.g. 0.35-0.50 to call amphiphilic helices and open the helical wheel.",
        caveats = "The result is only meaningful if the segment really adopts the assumed periodicity; a high moment at 100 degrees does not prove that the segment is helical.",
        reference = "Eisenberg D, Weiss RM, Terwilliger TC (1984) Proc Natl Acad Sci USA 81:140-144. Computed with Peptides::hmoment()."
      )
    ),
    tm_von_heijne = list(
      id = "tm_von_heijne",
      name = "Transmembrane Helices (von Heijne TopPred)",
      category = "Structural / Membrane",
      y_label = "Trapezoidal GES hydropathy (kcal/mol)",
      y_label_fn = function(p) {
        switch(
          p$tm_scale,
          octanolScale_pH8 = "Trapezoidal Wimley-White octanol (-dG, kcal/mol)",
          interfaceScale_pH8 = "Trapezoidal Wimley-White interface (-dG, kcal/mol)",
          "Trapezoidal GES hydropathy (kcal/mol)"
        )
      },
      defaults = list(
        window = 21L,
        tm_scale = "Engelman",
        threshold = 0.6
      ),
      min_window = 11L,
      direction = "above",
      baseline = 1.0,
      region_note = "Predicted TM helix",
      split_regions_fn = split_von_heijne_regions,
      region_note_fn = annotate_von_heijne_regions,
      validate_fn = function(p) {
        if (!p$tm_scale %in% c("Engelman", "octanolScale_pH8", "interfaceScale_pH8")) {
          seqprofile_abort(
            "Unknown transmembrane scale. Choose 'Engelman', 'octanolScale_pH8', or 'interfaceScale_pH8'.",
            "seqprofile_bad_param"
          )
        }
      },
      score_fn = function(window_seq, p, ctx = NULL) {
        score_von_heijne_tm(window_seq, tm_scale = p$tm_scale)
      },
      interpretation = list(
        summary = "TopPred sliding trapezoidal window (11-residue core + 5-residue flanking wedges = 21 aa) over the GES (Engelman) or Wimley-White membrane transfer scales, with peak-anchored positive-inside K+R topology and multi-helix hairpin splitting.",
        reading = "High positive peaks indicate nonpolar transbilayer alpha-helices. Closely spaced TM hairpins are split at saddle valleys, and 15-aa flanks are measured outside each peak's 21-aa helix core so juxtamembrane K/R stop-transfer anchors are preserved.",
        thresholds = "On the default GES scale, TopPred defines 0.6 as the putative TM cutoff (dashed red line) and 1.0 as the certain TM cutoff (solid grey line) over a 21-residue trapezoidal window.",
        caveats = "N-terminal hydrophobic signal peptides frequently exceed the 1.0 cutoff; stack with the von Heijne Signal Peptide Cleavage predictor to distinguish cleavable signal peptides from TM1.",
        reference = "von Heijne G (1992) J Mol Biol 225:487-494; Engelman DM et al. (1986) Annu Rev Biophys Biophys Chem 15:321-353; Wimley WC, White SH (1996) Nat Struct Biol 3:842-848."
      )
    ),
    signal_peptide_vh = list(
      id = "signal_peptide_vh",
      name = "Signal Peptide Cleavage (von Heijne PWM)",
      category = "Structural / Membrane",
      y_label = "Cleavage log-odds weight score",
      defaults = list(window = 15L, threshold = 3.5),
      min_window = 15L,
      max_window = 15L,
      anchor_offset = 12L,
      direction = "above",
      baseline = 3.5,
      needs_peptides = FALSE,
      region_note = "Predicted signal-peptidase cleavage site",
      region_note_fn = annotate_signal_von_heijne_regions,
      score_fn = function(window_seq, p, ctx = NULL) {
        score_signal_von_heijne(window_seq)
      },
      interpretation = list(
        summary = "von Heijne (1986) / EMBOSS sigcleave 15-position (-13..-1, +1..+2) eukaryotic signal-peptidase I position-weight matrix derived from 161 aligned secretory signal sequences (Esig.euk), reported at the -1 residue immediately preceding the scissile bond.",
        reading = "Sharp peaks >= 3.5 within the N-terminal ~15-70 residues pinpoint signal peptidase cleavage junctions (-1|+1) obeying the (-3, -1) small-neutral residue rule (Ala, Gly, Ser, Cys) downstream of a Leu/Val-rich hydrophobic core.",
        thresholds = "Window is fixed at 15 residues (positions -13 to +2, anchored at residue -1) with the standard EMBOSS sigcleave cutoff of 3.5. Stack with TopPred to separate N-terminal signal peptides from true transmembrane helices.",
        caveats = "Internal hydrophobic stretches (> 70 aa from the N-terminus) can occasionally mimic cleavage motifs; the regions table explicitly flags hits outside the canonical 1-70 aa N-terminal signal zone.",
        reference = "von Heijne G (1986) Nucleic Acids Res 14(11):4683-4690 (PMC311474; EMBOSS sigcleave Esig.euk)."
      )
    ),
    surface_emini = list(
      id = "surface_emini",
      name = "Surface Accessibility (Emini)",
      category = "Structural / Membrane",
      y_label = "Surface probability (Sn)",
      defaults = list(window = 6L, threshold = 1.0),
      direction = "above",
      baseline = 1.0,
      needs_peptides = FALSE,
      region_note = "Surface-exposed segment",
      score_fn = function(window_seq, p, ctx = NULL) {
        score_emini_surface(window_seq)
      },
      interpretation = list(
        summary = "Multiplicative surface probability Sn = prod(d_i) * (0.37)^(-w) of each window, estimating the likelihood that a stretch is exposed on the protein surface.",
        reading = "Scores above 1.0 indicate an increased probability of surface exposure relative to an average hexapeptide. Because the formula is multiplicative, a single strongly buried residue sharply suppresses the window score.",
        thresholds = "Emini et al. defined a 6-residue window with a threshold of 1.0. With an even window, the score is assigned to the residue just left of the midpoint (position 3 of residues 1-6).",
        caveats = "Scores can span several orders of magnitude in highly charged loops, especially if the window is enlarged beyond 6-9 residues. Surface exposure is necessary for antibody binding but does not guarantee immunogenicity.",
        reference = "Emini EA, Hughes JV, Perlow DS, Boger J (1985) J Virol 55(3):836-839; scale values from IEDB B-Cell Analysis Resource."
      )
    ),

    # ── Disorder / Aggregation ───────────────────────────────────────────────
    idr_foldindex = list(
      id = "idr_foldindex",
      name = "Intrinsically Disordered Regions (FoldIndex / Uversky CH)",
      category = "Disorder / Aggregation",
      y_label = "FoldIndex (IF; < 0 = disordered)",
      defaults = list(
        window = 51L,
        pH = 7.4,
        pKscale = "Lehninger",
        threshold = 0.0
      ),
      min_window = 11L,
      direction = "below",
      baseline = 0.0,
      needs_peptides = FALSE,
      region_note = "Predicted intrinsically disordered region (IDR)",
      validate_fn = function(p) {
        if (!p$pKscale %in% names(SEQPROFILE_PK_SCALES)) {
          seqprofile_abort(
            sprintf(
              "Unknown pKa scale '%s'. Choose one of: %s.",
              p$pKscale,
              paste(names(SEQPROFILE_PK_SCALES), collapse = ", ")
            ),
            "seqprofile_bad_param"
          )
        }
      },
      score_fn = function(window_seq, p, ctx = NULL) {
        score_foldindex(
          window_seq,
          pH = p$pH,
          pKscale = p$pKscale,
          sequence = ctx$sequence,
          starts = ctx$starts
        )
      },
      interpretation = list(
        summary = "Sliding-window FoldIndex (IF = 2.785 * <H_scaled> - |<R>| - 1.151) derived from the Uversky charge-hydropathy boundary, combining rescaled Kyte-Doolittle hydropathy and terminal-free polypeptide net charge per residue.",
        reading = "Negative values (<= 0, shaded) predict intrinsically disordered / unfolded regions characterized by low mean hydrophobicity and high net charge; positive values (> 0) predict ordered, folded domains.",
        thresholds = "Prilusky et al. (2005) recommend a 51-residue window and a 0.0 fold-boundary cutoff. For short peptides (< 51 aa), reduce the window size (e.g. 15-21 aa).",
        caveats = "Neutral polar IDRs (e.g. Q/N/S/G-rich domains) with low net charge can score near or above 0; stack with Campen TOP-IDP or SEG Shannon Complexity to capture uncharged polar disorder.",
        reference = "Prilusky J et al. (2005) Bioinformatics 21(16):3435-3438; Uversky VN, Gillespie JR, Fink AL (2000) Proteins 41(3):415-427."
      )
    ),
    idr_topidp = list(
      id = "idr_topidp",
      name = "Compositional Disorder Propensity (Campen TOP-IDP)",
      category = "Disorder / Aggregation",
      y_label = "Mean TOP-IDP disorder propensity",
      defaults = list(window = 21L, threshold = 0.0),
      min_window = 5L,
      direction = "above",
      baseline = 0.0,
      needs_peptides = FALSE,
      region_note = "Disorder-promoting segment (TOP-IDP)",
      score_fn = function(window_seq, p, ctx = NULL) {
        score_top_idp(window_seq)
      },
      interpretation = list(
        summary = "Sliding-window intrinsic disorder propensity using the optimized Campen et al. (2008) TOP-IDP amino-acid scale (ranging from -0.884 for order-promoting Trp to +0.987 for disorder-promoting Pro).",
        reading = "Positive values (> 0) indicate segments enriched in disorder-promoting residues (Pro, Glu, Lys, Ser, Gln, His, Asp, Arg, Gly); negative valleys mark aromatic/aliphatic folded cores.",
        thresholds = "Default 21-residue window with a 0.0 order/disorder boundary. Unlike FoldIndex, TOP-IDP detects uncharged polar and Pro/Ser/Gln-rich disordered linkers.",
        caveats = "Composition-based disorder propensity does not model coupled folding-upon-binding (MoRFs) or disulfide stabilization.",
        reference = "Campen A et al. (2008) Protein Pept Lett 15(9):956-963."
      )
    ),
    complexity_shannon = list(
      id = "complexity_shannon",
      name = "Low-Complexity Regions (SEG Shannon Entropy)",
      category = "Disorder / Aggregation",
      y_label = "Sequence entropy (bits; low = LCR)",
      defaults = list(window = 12L, threshold = 2.2),
      min_window = 5L,
      direction = "below",
      baseline = 2.2,
      needs_peptides = FALSE,
      region_note = "Low-complexity region (LCR)",
      region_note_fn = annotate_shannon_regions,
      score_fn = function(window_seq, p, ctx = NULL) {
        score_shannon_complexity(window_seq)
      },
      interpretation = list(
        summary = "Local Shannon amino-acid compositional entropy H = -sum(p_a * log2(p_a)) in bits per residue, following Wootton & Federhen's NCBI SEG trigger-window formulation.",
        reading = "Lower values (<= 2.2 bits, shaded) identify low-complexity regions (LCRs), homorepeats, prion-like Q/N tracts, or Pro/Gly/Ser repeats; high values (~3.0-4.3 bits) indicate diverse globular sequence composition.",
        thresholds = "Matches the classic SEG trigger window of 12 residues and K1 = 2.2 bits low-complexity cutoff. The regions table reports the dominant enriched residues of each LCR.",
        caveats = "In shotgun proteomics, low-complexity stretches frequently yield shared, non-proteotypic, or poorly fragmenting peptides.",
        reference = "Wootton JC, Federhen S (1993) Comput Chem 17(2):149-163."
      )
    ),
    aggregation_aggrescan = list(
      id = "aggregation_aggrescan",
      name = "Aggregation Hotspots (AGGRESCAN a4v)",
      category = "Disorder / Aggregation",
      y_label = "Aggregation propensity (a4v)",
      defaults = list(window = 7L, min_region_len = 5L, threshold = -0.02),
      min_window = 5L,
      direction = "above",
      baseline = -0.02,
      needs_peptides = FALSE,
      region_note = "Aggregation hot spot area (HSA)",
      score_fn = function(window_seq, p, ctx = NULL) {
        score_aggrescan(window_seq)
      },
      interpretation = list(
        summary = "Sliding-window beta-aggregation propensity (a4v) computed from Conchillo-Sole et al.'s experimentally calibrated in vivo amyloid-beta mutational aggregation scale (a3v).",
        reading = "Peaks above the -0.02 Hot Spot Threshold (HST) spanning at least 5 consecutive positions define Aggregation Hot Spot Areas (HSAs) prone to beta-sheet self-assembly, inclusion bodies, or poor aqueous solubility.",
        thresholds = "Default 7-residue window (AGGRESCAN uses 5-11 aa), -0.02 published HST cutoff, and 5-position minimum region length.",
        caveats = "In native folded proteins, high-a4v hydrophobic cores are often protected from aggregation unless exposed by thermal/chemical denaturation or proteolytic cleavage.",
        reference = "Conchillo-Sole O et al. (2007) BMC Bioinformatics 8:65."
      )
    ),
    binding_boman = list(
      id = "binding_boman",
      name = "Protein-Binding Potential (Boman Index)",
      category = "Disorder / Aggregation",
      y_label = "Boman index (kcal/mol)",
      defaults = list(window = 11L, threshold = 2.48),
      min_window = 5L,
      direction = "above",
      baseline = 2.48,
      region_note = "High protein-binding potential segment",
      score_fn = function(window_seq, p, ctx = NULL) {
        score_boman_binding(window_seq)
      },
      interpretation = list(
        summary = "Sliding-window Boman potential protein-interaction index (-mean cyclohexane-to-water side-chain transfer free energy in kcal/mol, from Radzicka & Wolfenden 1988).",
        reading = "Segments scoring >= 2.48 kcal/mol exhibit high polar/charged protein-receptor binding potential; low or negative segments (< 1.0 kcal/mol) favor lipid-membrane partitioning typical of antimicrobial or lytic peptides.",
        thresholds = "Default 11-residue window with Boman's published 2.48 kcal/mol high-binding cutoff.",
        caveats = "Reflects local polar solubility and hydrogen-bonding/salt-bridge capacity rather than structural shape complementarity.",
        reference = "Boman HG (2003) J Intern Med 254(3):197-215; Radzicka A, Wolfenden R (1988) Biochemistry 27:1664-1670. Computed via Peptides::boman()."
      )
    ),

    # ── Immunogenicity / Epitopes ────────────────────────────────────────────
    antigenicity_jw = list(
      id = "antigenicity_jw",
      name = "Antigenic Index (Jameson-Wolf)",
      category = "Immunogenicity / Epitopes",
      y_label = "Antigenic Index (AI)",
      defaults = list(window = 7L, broaden = TRUE, threshold = 0.5),
      min_window = 6L,
      direction = "above",
      baseline = 0.0,
      region_note = "Predicted antigenic peak",
      score_fn = function(window_seq, p, ctx = NULL) {
        score_jameson_wolf(
          window_seq,
          broaden = isTRUE(p$broaden),
          sequence = ctx$sequence,
          starts = ctx$starts
        )
      },
      interpretation = list(
        summary = "Full 5-component Jameson & Wolf linear epitope index combining discretized Hopp-Woods hydrophilicity (0.30), centred 6-aa Emini surface probability (0.15), 3-table Karplus-Schulz flexibility (0.15), positional/competitive Chou-Fasman beta-turn (0.20), and Deleage-Roux turn/coil class (0.20).",
        reading = "Scores span [-0.60, +1.70]. Strong positive peaks (>= 0.5-1.0) highlight hydrophilic, flexible, surface-exposed turns and coils; buried helices and beta-strands are suppressed.",
        thresholds = "Default 7-residue window, +/-4-residue peak broadening enabled around local non-helical peaks > 1.0, and a 0.5 threshold (0.0 baseline). Uncheck peak broadening to inspect unsmoothed discretized scores.",
        caveats = "Uses Deleage-Roux 4-state conformational dominance for the second 0.20 turn/coil weight alongside Chou-Fasman positional bend rules.",
        reference = "Jameson BA, Wolf H (1988) Comput Appl Biosci 4(1):181-186; Wolf H et al. (1988) Comput Appl Biosci 4(1):187-191."
      )
    ),
    antigenicity_kolaskar = list(
      id = "antigenicity_kolaskar",
      name = "Antigenicity (Kolaskar-Tongaonkar)",
      category = "Immunogenicity / Epitopes",
      y_label = "Antigenic propensity",
      defaults = list(
        window = 7L,
        auto_threshold = TRUE,
        min_region_len = 6L,
        threshold = 1.0
      ),
      direction = "above",
      baseline = 1.0,
      needs_peptides = FALSE,
      region_note = "Predicted antigenic determinant",
      score_fn = function(window_seq, p, ctx = NULL) {
        score_kolaskar_tongaonkar(window_seq)
      },
      interpretation = list(
        summary = "Semi-empirical B-cell antigenic propensity averaged over heptapeptide windows, applying Kolaskar & Tongaonkar's adaptive whole-protein average cutoff rule and 6-residue minimum determinant length.",
        reading = "Values above the threshold indicate segments enriched in experimentally observed linear B-cell epitope residues (Cys, Val, Leu, Tyr, Ile).",
        thresholds = "Follows the published Kolaskar-Tongaonkar (1990) rule by default: threshold = 1.0 when protein mean >= 1.0, or threshold = protein mean when < 1.0, requiring >= 6 contiguous positions. Disable adaptive threshold to set a custom manual cutoff.",
        caveats = "Hydrophobic residues carry high propensities when surface-exposed, so buried hydrophobic cores can also cross 1.0; cross-check with Emini surface accessibility or Jameson-Wolf.",
        reference = "Kolaskar AS, Tongaonkar PC (1990) FEBS Lett 276(1-2):172-174; EMBOSS antigenic / IEDB B-Cell Analysis Resource."
      )
    ),
    immunogenicity_calis = list(
      id = "immunogenicity_calis",
      name = "MHC-I T-Cell Immunogenicity (Calis)",
      category = "Immunogenicity / Epitopes",
      y_label = "Immunogenicity score",
      defaults = list(window = 9L, mask = "1,2,C", threshold = 0),
      min_window = 9L,
      direction = "above",
      baseline = 0,
      needs_peptides = FALSE,
      region_note = "Predicted immunogenic MHC-I peptide",
      region_note_fn = annotate_calis_regions,
      validate_fn = function(p) {
        parse_calis_mask(p$mask, p$window)
      },
      score_fn = function(window_seq, p, ctx = NULL) {
        score_calis_immunogenicity(window_seq, mask = p$mask)
      },
      interpretation = list(
        summary = "Position-weighted sum of amino acid log-enrichment scores across each candidate MHC class I peptide (9-mer or longer), emphasizing TCR-facing residues (positions 4-6) enriched in large/aromatic amino acids (Trp, Ile, Phe, Glu).",
        reading = "Higher positive scores indicate greater likelihood of CD8+ T-cell recognition once presented on MHC-I. The regions table explicitly reports the highest-scoring full L-mer peptide sequence and its exact start-end coordinates.",
        thresholds = "Default window is 9 residues with anchor mask '1,2,C' and threshold 0. Note that P1, P2, and C-term already carry 0 KL weight in Calis Table 2; use allele anchor presets (e.g. '1,2,3,5,C' for HLA-B*08:01) to mask auxiliary internal anchors.",
        caveats = "Models TCR recognition of pMHC-I complexes rather than HLA binding affinity or proteasomal cleavage.",
        reference = "Calis JJA et al. (2013) PLoS Comput Biol 9(10):e1003266 (IEDB Class I Immunogenicity)."
      )
    )
  )
}

# Display order of the algorithm groups in the selectInput().
SEQPROFILE_CATEGORIES <- c(
  "Physicochemical",
  "Structural / Membrane",
  "Disorder / Aggregation",
  "Immunogenicity / Epitopes"
)

# Choices for a grouped selectInput(): list(category = list(name = id, ...)).
# Groups follow SEQPROFILE_CATEGORIES (any other category is appended);
# algorithms keep their registry order within a group.
seqprofile_choices <- function() {
  reg <- seqprofile_registry()
  cats <- vapply(reg, function(x) x$category, character(1))
  lvls <- union(SEQPROFILE_CATEGORIES, cats)
  lapply(split(reg, factor(cats, levels = lvls), drop = TRUE), function(group) {
    as.list(stats::setNames(
      vapply(group, function(x) x$id, character(1)),
      vapply(group, function(x) x$name, character(1))
    ))
  })
}

#' Run one profiling algorithm on a cleaned sequence.
#'
#' Windows containing a residue outside the 20 canonical amino acids get an
#' `NA` score (Peptides only warns and still returns a number for them).
#'
#' @param sequence Cleaned sequence, e.g. `clean_protein_sequence()$sequence`.
#' @param algorithm_id A name of `seqprofile_registry()`.
#' @param params Named list overriding the algorithm's defaults; unknown names
#'   and NULL entries are ignored.
#' @return Named list: algorithm_id, algorithm_name, sequence, params, profile,
#'   regions, global_stats, interpretation, plus y_label, direction, baseline
#'   and masked_residues.
run_seq_profile <- function(sequence, algorithm_id, params = list()) {
  spec <- seqprofile_registry()[[algorithm_id]]
  if (is.null(spec)) {
    seqprofile_abort(
      paste0("Unknown algorithm: ", algorithm_id),
      "seqprofile_bad_param"
    )
  }
  if (
    !identical(spec$needs_peptides, FALSE) &&
      !requireNamespace("Peptides", quietly = TRUE)
  ) {
    seqprofile_abort(
      "The 'Peptides' package is not installed. Start proteOmni through run.R so it is installed from proteOmni.lock.",
      "seqprofile_missing_package"
    )
  }
  sequence <- toupper(as.character(sequence)[1])
  if (is.na(sequence) || !nzchar(sequence)) {
    seqprofile_abort("The sequence is empty.", "seqprofile_empty")
  }

  p <- spec$defaults
  for (nm in intersect(names(params), names(p))) {
    value <- params[[nm]]
    if (length(value) == 1) p[[nm]] <- value
  }
  # Explicit caller threshold overrides disable auto_threshold unless explicitly requested
  if (
    !is.null(p$auto_threshold) &&
      "threshold" %in% names(params) &&
      length(params$threshold) == 1L &&
      !("auto_threshold" %in% names(params) && isTRUE(params$auto_threshold))
  ) {
    p$auto_threshold <- FALSE
  }

  min_w <- if (!is.null(spec$min_window)) as.integer(spec$min_window) else 2L
  max_w <- if (!is.null(spec$max_window)) as.integer(spec$max_window) else Inf
  if (is.na(p$window) || p$window < min_w || p$window != round(p$window)) {
    seqprofile_abort(
      sprintf("Window size must be a whole number of at least %d.", min_w),
      "seqprofile_bad_param"
    )
  }
  if (is.finite(max_w) && p$window > max_w) {
    seqprofile_abort(
      if (min_w == max_w) {
        sprintf("Window size for %s is fixed at %d residues.", spec$name, min_w)
      } else {
        sprintf("Window size must be between %d and %d.", min_w, max_w)
      },
      "seqprofile_bad_param"
    )
  }
  p$window <- as.integer(p$window)
  if (!is.null(p$pH) && (is.na(p$pH) || p$pH < 0 || p$pH > 14)) {
    seqprofile_abort("pH must be between 0 and 14.", "seqprofile_bad_param")
  }
  if (!is.null(p$angle) && is.na(p$angle)) {
    seqprofile_abort("Rotation angle is missing.", "seqprofile_bad_param")
  }
  if (!is.null(p$min_region_len)) {
    if (
      is.na(p$min_region_len) ||
        p$min_region_len < 1 ||
        p$min_region_len != round(p$min_region_len)
    ) {
      seqprofile_abort(
        "Minimum region length must be a whole number of at least 1.",
        "seqprofile_bad_param"
      )
    }
    p$min_region_len <- as.integer(p$min_region_len)
  }
  if (!is.null(spec$validate_fn)) {
    spec$validate_fn(p)
  }
  p$threshold <- as.numeric(p$threshold)

  profile <- seqprofile_windows(
    sequence,
    p$window,
    anchor_offset = spec$anchor_offset
  )
  all_starts <- seq_len(nchar(sequence) - p$window + 1L)
  scorable <- !grepl("[^ACDEFGHIKLMNPQRSTVWY]", profile$window_seq)
  profile$score <- NA_real_
  if (any(scorable)) {
    ctx <- list(sequence = sequence, starts = all_starts[scorable])
    profile$score[scorable] <- as.numeric(
      spec$score_fn(profile$window_seq[scorable], p, ctx)
    )
  }

  # Adaptive whole-protein mean threshold (Kolaskar & Tongaonkar 1990 rule)
  if (isTRUE(p$auto_threshold) && any(scorable)) {
    mean_sc <- mean(profile$score, na.rm = TRUE)
    p$threshold <- if (is.finite(mean_sc) && mean_sc < 1.0) mean_sc else 1.0
  }

  inclusive <- if (!is.null(spec$inclusive_fn)) {
    isTRUE(spec$inclusive_fn(p))
  } else if (!is.null(spec$inclusive)) {
    isTRUE(spec$inclusive)
  } else {
    TRUE
  }

  profile$above_thr <- if (is.na(p$threshold)) {
    NA
  } else if (spec$direction == "above") {
    if (inclusive) profile$score >= p$threshold else profile$score > p$threshold
  } else {
    if (inclusive) profile$score <= p$threshold else profile$score < p$threshold
  }

  regions <- extract_profile_regions(
    profile,
    p$threshold,
    spec$direction,
    inclusive = inclusive
  )
  if (!is.null(spec$split_regions_fn) && nrow(regions) > 0L) {
    regions <- spec$split_regions_fn(regions, profile, sequence, p)
  }
  if (!is.null(p$min_region_len) && p$min_region_len > 1L && nrow(regions) > 0L) {
    regions <- regions[regions$length >= p$min_region_len, , drop = FALSE]
    regions$region_id <- seq_len(nrow(regions))
    rownames(regions) <- NULL
  }
  regions$note <- if (!is.null(spec$region_note_fn) && nrow(regions) > 0L) {
    spec$region_note_fn(regions, sequence, p)
  } else {
    rep(spec$region_note, nrow(regions))
  }

  y_lbl <- if (!is.null(spec$y_label_fn)) spec$y_label_fn(p) else spec$y_label
  base_val <- if (!is.null(spec$baseline_fn)) {
    spec$baseline_fn(p)
  } else {
    spec$baseline
  }

  has_score <- any(scorable)
  i_min <- if (has_score) which.min(profile$score) else NA_integer_
  i_max <- if (has_score) which.max(profile$score) else NA_integer_
  global_stats <- list(
    seq_length = nchar(sequence),
    mean_score = if (has_score) mean(profile$score, na.rm = TRUE) else NA_real_,
    sd_score = if (has_score) {
      stats::sd(profile$score, na.rm = TRUE)
    } else {
      NA_real_
    },
    min_score = if (has_score) profile$score[i_min] else NA_real_,
    max_score = if (has_score) profile$score[i_max] else NA_real_,
    n_regions = nrow(regions),
    # Share of scored windows, not of all residues
    pct_above = if (has_score && !is.na(p$threshold)) {
      100 * mean(profile$above_thr, na.rm = TRUE)
    } else {
      NA_real_
    },
    min_pos = if (has_score) profile$position[i_min] else NA_integer_,
    max_pos = if (has_score) profile$position[i_max] else NA_integer_,
    n_windows = nrow(profile),
    n_masked = sum(!scorable)
  )

  list(
    algorithm_id = spec$id,
    algorithm_name = spec$name,
    sequence = sequence,
    params = p,
    profile = profile,
    regions = regions,
    global_stats = global_stats,
    interpretation = spec$interpretation,
    y_label = y_lbl,
    direction = spec$direction,
    baseline = base_val,
    masked_residues = sort(setdiff(
      unique(strsplit(sequence, "")[[1]]),
      SEQPROFILE_AA
    ))
  )
}

#' Whole-sequence descriptors from Peptides.
#'
#' @return Named list (mw, pI, gravy, boman, aliphatic_index,
#'   instability_index); all `NA` when the sequence holds a non-canonical
#'   residue, because Peptides does not score those reliably.
seqprofile_global_descriptors <- function(sequence) {
  nms <- c(
    "mw",
    "pI",
    "gravy",
    "boman",
    "aliphatic_index",
    "instability_index"
  )
  sequence <- toupper(as.character(sequence)[1])
  if (
    is.na(sequence) ||
      !nzchar(sequence) ||
      grepl("[^ACDEFGHIKLMNPQRSTVWY]", sequence) ||
      !requireNamespace("Peptides", quietly = TRUE)
  ) {
    return(stats::setNames(as.list(rep(NA_real_, length(nms))), nms))
  }
  list(
    mw = Peptides::mw(sequence),
    pI = Peptides::pI(sequence, pKscale = "Lehninger"),
    gravy = Peptides::hydrophobicity(sequence, scale = "KyteDoolittle"),
    boman = Peptides::boman(sequence),
    aliphatic_index = Peptides::aIndex(sequence),
    instability_index = Peptides::instaIndex(sequence)
  )
}

#' Profile plot for a `run_seq_profile()` result.
#'
#' Line of score vs. window-centre position, a dashed threshold line, a solid
#' baseline where the algorithm has one, and shaded bands over the predicted
#' regions. The points carry a `text` aesthetic for plotly hover.
#'
#' @param consensus Optional `seqprofile_consensus_regions()` output; its
#'   intervals are shaded in orange on top of the algorithm's own regions, so
#'   the same bands line up across stacked tracks.
plot_seq_profile <- function(result, consensus = NULL) {
  prof <- result$profile
  if (all(is.na(prof$score))) {
    return(
      ggplot2::ggplot() +
        ggplot2::annotate(
          "text",
          x = 0.5,
          y = 0.5,
          label = "No window could be scored (non-canonical residues in every window)"
        ) +
        ggplot2::theme_void()
    )
  }
  thr <- result$params$threshold
  base <- result$baseline
  prof$hover <- sprintf(
    "Position: %d<br>Residue: %s<br>Window: %s<br>Score: %.3f",
    prof$position,
    prof$residue,
    prof$window_seq,
    prof$score
  )
  # Finite band limits: plotly does not draw rectangles with infinite bounds
  y_rng <- range(c(prof$score, thr, base), na.rm = TRUE)
  pad <- diff(y_rng) * 0.05
  if (pad == 0) {
    pad <- 0.5
  }
  y_rng <- y_rng + c(-pad, pad)

  p <- ggplot2::ggplot(prof, ggplot2::aes(x = position, y = score))
  if (nrow(result$regions) > 0) {
    bands <- data.frame(
      xmin = result$regions$start - 0.5,
      xmax = result$regions$end + 0.5,
      ymin = y_rng[1],
      ymax = y_rng[2]
    )
    p <- p +
      ggplot2::geom_rect(
        data = bands,
        ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
        inherit.aes = FALSE,
        fill = "#5FA8D3",
        alpha = 0.25
      )
  }
  if (!is.null(consensus) && nrow(consensus) > 0) {
    consensus_bands <- data.frame(
      xmin = consensus$start - 0.5,
      xmax = consensus$end + 0.5,
      ymin = y_rng[1],
      ymax = y_rng[2]
    )
    p <- p +
      ggplot2::geom_rect(
        data = consensus_bands,
        ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
        inherit.aes = FALSE,
        fill = "#E8A33D",
        alpha = 0.45
      )
  }
  if (!is.na(base)) {
    p <- p + ggplot2::geom_hline(yintercept = base, colour = "grey60")
  }
  if (!is.na(thr)) {
    p <- p +
      ggplot2::geom_hline(
        yintercept = thr,
        linetype = "dashed",
        colour = "#c0392b"
      )
  }
  p +
    ggplot2::geom_line(colour = "#1B4965", na.rm = TRUE) +
    # `text` is not a ggplot2 aesthetic; it is read by plotly::ggplotly()
    suppressWarnings(ggplot2::geom_point(
      ggplot2::aes(text = hover),
      colour = "#1B4965",
      size = 0.7,
      na.rm = TRUE
    )) +
    ggplot2::scale_x_continuous(
      limits = c(1L, max(1L, nchar(result$sequence)))
    ) +
    ggplot2::labs(
      title = result$algorithm_name,
      x = "Residue position (window anchor / centre)",
      y = result$y_label
    )
}

# ── UniProt retrieval ────────────────────────────────────────────────────────

# UniProtKB accession format (uniprot.org/help/accession_numbers), with an
# optional isoform suffix such as P05067-2.
SEQPROFILE_UNIPROT_ACCESSION <- "^([OPQ][0-9][A-Z0-9]{3}[0-9]|[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2})(-[0-9]+)?$"

# Trims and upper-cases an accession; aborts when it is not a UniProtKB one, so
# nothing typed by the user reaches the request URL unchecked.
seqprofile_clean_accession <- function(accession) {
  acc <- toupper(trimws(paste(as.character(accession), collapse = "")))
  if (!grepl(SEQPROFILE_UNIPROT_ACCESSION, acc)) {
    seqprofile_abort(
      "Enter a UniProtKB accession such as Q07730 or P05067-2.",
      "seqprofile_bad_accession"
    )
  }
  acc
}

#' Split the text of a single-entry UniProt FASTA file.
#'
#' @return list(fasta, header, protein_name, sequence). `protein_name` is the
#'   header text between the identifier and the first OS= / OX= / GN= / PE= /
#'   SV= field.
parse_uniprot_fasta <- function(text) {
  text <- trimws(paste(as.character(text), collapse = "\n"))
  cs <- clean_protein_sequence(text)
  if (!startsWith(text, ">") || !nzchar(cs$sequence)) {
    seqprofile_abort(
      "UniProt returned no FASTA sequence for this accession (the entry may be obsolete).",
      "seqprofile_fetch_failed"
    )
  }
  description <- sub("^\\S+\\s*", "", cs$header)
  list(
    fasta = gsub("\r\n|\r", "\n", text),
    header = cs$header,
    protein_name = trimws(sub("\\s+(OS|OX|GN|PE|SV)=.*$", "", description)),
    sequence = cs$sequence
  )
}

#' Download one entry from the UniProt REST API as FASTA.
#'
#' Requests rest.uniprot.org/uniprotkb/{accession}.fasta, which returns the
#' canonical sequence (or the named isoform when the accession has a suffix).
#'
#' @return `parse_uniprot_fasta()` output plus `accession`.
fetch_uniprot_fasta <- function(accession, timeout = 15) {
  acc <- seqprofile_clean_accession(accession)
  if (!requireNamespace("httr", quietly = TRUE)) {
    seqprofile_abort(
      "The 'httr' package is not installed. Start proteOmni through run.R so it is installed from proteOmni.lock.",
      "seqprofile_missing_package"
    )
  }
  url <- sprintf("https://rest.uniprot.org/uniprotkb/%s.fasta", acc)
  resp <- tryCatch(
    httr::GET(url, httr::timeout(timeout)),
    error = function(e) e
  )
  if (inherits(resp, "error")) {
    seqprofile_abort(
      paste0("Could not reach UniProt: ", conditionMessage(resp)),
      "seqprofile_fetch_failed"
    )
  }
  status <- httr::status_code(resp)
  if (status %in% c(400L, 404L)) {
    seqprofile_abort(
      sprintf("UniProt has no entry for accession %s.", acc),
      "seqprofile_fetch_failed"
    )
  }
  if (status != 200L) {
    seqprofile_abort(
      sprintf("The UniProt request failed (HTTP %d).", status),
      "seqprofile_fetch_failed"
    )
  }
  out <- parse_uniprot_fasta(
    httr::content(resp, as = "text", encoding = "UTF-8")
  )
  out$accession <- acc
  out
}

# ── Consensus regions across several profiles ────────────────────────────────

#' Intervals where every profile crosses its own threshold.
#'
#' A position counts when it is the window centre of a window that passes the
#' threshold in every result. Positions that one algorithm does not score (the
#' sequence ends, where its window does not fit, or masked windows) never count.
#'
#' @param results List of `run_seq_profile()` results for the same sequence.
#' @param min_length Shortest stretch (in positions) reported as a region;
#'   regions are numbered after this filter.
#' @return data.frame(region_id, start, end, length, sequence, mean_<id>...),
#'   with one mean-score column per algorithm.
seqprofile_consensus_regions <- function(results, min_length = 1L) {
  if (length(results) < 2) {
    seqprofile_abort(
      "Consensus regions need at least two algorithms.",
      "seqprofile_bad_param"
    )
  }
  if (
    length(min_length) != 1 ||
      is.na(min_length) ||
      min_length < 1 ||
      min_length != round(min_length)
  ) {
    seqprofile_abort(
      "The minimum consensus length must be a whole number of at least 1.",
      "seqprofile_bad_param"
    )
  }
  no_thr <- vapply(results, function(r) is.na(r$params$threshold), logical(1))
  if (any(no_thr)) {
    seqprofile_abort(
      sprintf(
        "Consensus regions need a threshold for every algorithm. None is set for: %s.",
        paste(
          vapply(results[no_thr], function(r) r$algorithm_name, character(1)),
          collapse = ", "
        )
      ),
      "seqprofile_bad_param"
    )
  }
  sequence <- results[[1]]$sequence
  same_seq <- vapply(
    results,
    function(r) identical(r$sequence, sequence),
    logical(1)
  )
  if (!all(same_seq)) {
    seqprofile_abort(
      "Consensus regions need profiles of the same sequence.",
      "seqprofile_bad_param"
    )
  }

  n <- nchar(sequence)
  k <- length(results)
  hit <- matrix(FALSE, nrow = n, ncol = k)
  score <- matrix(NA_real_, nrow = n, ncol = k)
  for (j in seq_len(k)) {
    prof <- results[[j]]$profile
    hit[prof$position, j] <- prof$above_thr %in% TRUE
    score[prof$position, j] <- prof$score
  }
  runs <- rle(rowSums(hit) == k)
  ends <- cumsum(runs$lengths)
  starts <- ends - runs$lengths + 1L
  keep <- which(runs$values & runs$lengths >= min_length)

  out <- data.frame(
    region_id = seq_along(keep),
    start = starts[keep],
    end = ends[keep],
    length = runs$lengths[keep],
    # substring() rejects zero-length positions when no region is found
    sequence = if (length(keep) > 0) {
      substring(sequence, starts[keep], ends[keep])
    } else {
      character(0)
    },
    stringsAsFactors = FALSE
  )
  for (j in seq_len(k)) {
    out[[paste0("mean_", results[[j]]$algorithm_id)]] <- vapply(
      keep,
      function(r) mean(score[starts[r]:ends[r], j]),
      numeric(1)
    )
  }
  out
}

# ── Helical wheel (Schiffer-Edmundson projection) ────────────────────────────

#' Residues to draw for one predicted region of a profile.
#'
#' A region lists window centres, so the stretch that produced it also includes
#' the flanks of its first and last window. Stretches longer than `max_len` are
#' cut to `wheel_len` residues around the region's peak position.
#'
#' @param region Row number in `result$regions`.
#' @return list(start, end, sequence, truncated).
seqprofile_wheel_segment <- function(
  result,
  region,
  max_len = 36L,
  wheel_len = 18L
) {
  regions <- result$regions
  if (
    length(region) != 1 || is.na(region) || region < 1 || region > nrow(regions)
  ) {
    seqprofile_abort("Unknown region.", "seqprofile_bad_param")
  }
  n_seq <- nchar(result$sequence)
  window <- result$params$window
  left <- (window - 1L) %/% 2L
  lo <- max(1L, regions$start[region] - left)
  hi <- min(n_seq, regions$end[region] + (window - 1L - left))
  truncated <- (hi - lo + 1L) > max_len
  if (truncated) {
    centred <- regions$peak_pos[region] - (wheel_len - 1L) %/% 2L
    lo <- max(lo, min(centred, hi - wheel_len + 1L))
    hi <- lo + wheel_len - 1L
  }
  list(
    start = as.integer(lo),
    end = as.integer(hi),
    sequence = substring(result$sequence, lo, hi),
    truncated = truncated
  )
}

#' Helical wheel coordinates of a segment.
#'
#' Residue i is placed `angle` degrees clockwise from residue i - 1, starting at
#' the top. At 100 degrees residue 19 falls on residue 1, so every `per_ring`
#' residues move one ring outwards. Hydrophobicity is the Eisenberg consensus
#' scale read from Peptides, the scale Peptides::hmoment() uses.
#'
#' @param start Sequence position of the first residue of `segment`.
#' @return data.frame(position, residue, angle_deg, x, y, hydrophobicity) with
#'   attribute `moment` = list(x, y, uH): the mean hydrophobicity vector of the
#'   whole segment and its length (the hydrophobic moment).
seqprofile_helical_wheel <- function(
  segment,
  start = 1L,
  angle = 100,
  per_ring = 18L
) {
  segment <- toupper(as.character(segment)[1])
  if (
    is.na(segment) ||
      nchar(segment) < 3 ||
      grepl("[^ACDEFGHIKLMNPQRSTVWY]", segment)
  ) {
    seqprofile_abort(
      "A helical wheel needs at least 3 canonical residues.",
      "seqprofile_bad_param"
    )
  }
  if (!requireNamespace("Peptides", quietly = TRUE)) {
    seqprofile_abort(
      "The 'Peptides' package is not installed. Start proteOmni through run.R so it is installed from proteOmni.lock.",
      "seqprofile_missing_package"
    )
  }
  aa <- strsplit(segment, "")[[1]]
  i <- seq_along(aa) - 1L
  theta <- i * angle * pi / 180
  h <- as.numeric(Peptides::hydrophobicity(aa, scale = "Eisenberg"))
  radius <- 1 + 0.3 * (i %/% per_ring)
  wheel <- data.frame(
    position = as.integer(start) + i,
    residue = aa,
    angle_deg = (i * angle) %% 360,
    x = radius * sin(theta),
    y = radius * cos(theta),
    hydrophobicity = h,
    stringsAsFactors = FALSE
  )
  mx <- mean(h * sin(theta))
  my <- mean(h * cos(theta))
  attr(wheel, "moment") <- list(x = mx, y = my, uH = sqrt(mx^2 + my^2))
  wheel
}

#' Helical wheel plot for a `seqprofile_helical_wheel()` result.
#'
#' Residues are filled by Eisenberg hydrophobicity and joined in sequence
#' order; the arrow is the hydrophobic moment vector (length = uH), pointing at
#' the hydrophobic face.
plot_helical_wheel <- function(wheel, title = NULL, subtitle = NULL) {
  moment <- attr(wheel, "moment")
  lim <- max(abs(c(wheel$x, wheel$y))) + 0.25
  ggplot2::ggplot(wheel, ggplot2::aes(x = x, y = y)) +
    ggplot2::geom_path(colour = "grey75", linewidth = 0.4) +
    ggplot2::geom_point(
      ggplot2::aes(fill = hydrophobicity),
      shape = 21,
      size = 10,
      colour = "grey30"
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = paste0(residue, "\n", position)),
      size = 3,
      lineheight = 0.85
    ) +
    ggplot2::annotate(
      "segment",
      x = 0,
      y = 0,
      xend = moment$x,
      yend = moment$y,
      colour = "#c0392b",
      linewidth = 1,
      arrow = grid::arrow(length = grid::unit(0.12, "inches"))
    ) +
    ggplot2::scale_fill_gradient2(
      low = "#5FA8D3",
      mid = "white",
      high = "#E8A33D",
      midpoint = 0,
      name = "Eisenberg\nhydrophobicity"
    ) +
    ggplot2::coord_fixed(xlim = c(-lim, lim), ylim = c(-lim, lim)) +
    ggplot2::labs(title = title, subtitle = subtitle) +
    ggplot2::theme_void() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(face = "bold"),
      plot.margin = ggplot2::margin(8, 8, 8, 8)
    )
}

# ── In silico digestion of one sequence (Digestion tab of mod_SeqProfile.r) ──

# Monoisotopic residue masses in Da (amino acid minus water), unmodified.
SEQPROFILE_MONO_MASS <- c(
  G = 57.021464,
  A = 71.037114,
  S = 87.032028,
  P = 97.052764,
  V = 99.068414,
  T = 101.047679,
  C = 103.009185,
  L = 113.084064,
  I = 113.084064,
  N = 114.042927,
  D = 115.026943,
  Q = 128.058578,
  K = 128.094963,
  E = 129.042593,
  M = 131.040485,
  H = 137.058912,
  F = 147.068414,
  R = 156.101111,
  Y = 163.063329,
  W = 186.079313
)
SEQPROFILE_WATER_MONO <- 18.010565
SEQPROFILE_PROTON_MONO <- 1.007276467
# Carbamidomethylation of Cys (iodoacetamide alkylation), C2H3NO
SEQPROFILE_CARBAMIDOMETHYL_MONO <- 57.021464
# Oxidation of Met, +O
SEQPROFILE_OXIDATION_MONO <- 15.994915
# Heavy SIS isotope labels: [13C6, 15N2]-Lys and [13C6, 15N4]-Arg
SEQPROFILE_HEAVY_LYS_MONO <- 8.014199
SEQPROFILE_HEAVY_ARG_MONO <- 10.008269

# Preset cleavage rules. `terminus` is the side of `residues` that is cut;
# `blocked_by` holds residues that prevent cleavage when they sit on the other
# side of the bond (e.g. trypsin does not cut K|P).
SEQPROFILE_ENZYMES <- list(
  trypsin = list(
    name = "Trypsin",
    residues = "KR",
    terminus = "C",
    blocked_by = "P"
  ),
  lysc = list(
    name = "LysC",
    residues = "K",
    terminus = "C",
    blocked_by = ""
  ),
  argc = list(
    name = "ArgC",
    residues = "R",
    terminus = "C",
    blocked_by = "P"
  ),
  gluc = list(
    name = "GluC (bicarbonate, E)",
    residues = "E",
    terminus = "C",
    blocked_by = "P"
  ),
  gluc_phos = list(
    name = "GluC (phosphate, D/E)",
    residues = "DE",
    terminus = "C",
    blocked_by = "P"
  ),
  lysn = list(name = "LysN", residues = "K", terminus = "N", blocked_by = ""),
  aspn = list(name = "AspN", residues = "D", terminus = "N", blocked_by = ""),
  chymotrypsin = list(
    name = "Chymotrypsin",
    residues = "FWYL",
    terminus = "C",
    blocked_by = "P"
  ),
  chymotrypsin_high = list(
    name = "Chymotrypsin (high spec., F/W/Y)",
    residues = "FWY",
    terminus = "C",
    blocked_by = "P"
  ),
  elastase = list(
    name = "Elastase",
    residues = "AGILV",
    terminus = "C",
    blocked_by = "P"
  )
)

# Choices for the enzyme selectInput(); "custom" is handled by the module.
seqprofile_enzyme_choices <- function() {
  c(
    stats::setNames(
      names(SEQPROFILE_ENZYMES),
      vapply(SEQPROFILE_ENZYMES, function(x) x$name, character(1))
    ),
    "Custom rule" = "custom"
  )
}

# "KR", "k, r" or c("K", "R") -> c("K", "R"); aborts on anything but letters.
seqprofile_parse_residues <- function(x, what = "Cleavage residues") {
  if (is.null(x) || all(is.na(x))) {
    x <- ""
  }
  x <- toupper(gsub("[[:space:],;/|]", "", paste(x, collapse = "")))
  if (!grepl("^[A-Z]*$", x)) {
    seqprofile_abort(
      paste0(what, " must be one-letter amino acid codes, e.g. KR."),
      "seqprofile_bad_param"
    )
  }
  unique(strsplit(x, "")[[1]])
}

# Plain-language description of a cleavage rule.
seqprofile_enzyme_rule <- function(residues, terminus, blocked_by = "") {
  residues <- seqprofile_parse_residues(residues)
  blocked_by <- seqprofile_parse_residues(blocked_by)
  rule <- sprintf(
    "Cleaves %s-terminal to %s",
    terminus,
    paste(residues, collapse = "/")
  )
  if (length(blocked_by) > 0) {
    rule <- sprintf(
      "%s, except when %s by %s",
      rule,
      if (terminus == "C") "followed" else "preceded",
      paste(blocked_by, collapse = "/")
    )
  }
  rule
}

# Residue masses with the chosen modifications applied to every Cys / Met.
seqprofile_residue_masses <- function(
  carbamidomethyl = FALSE,
  oxidation = FALSE
) {
  masses <- SEQPROFILE_MONO_MASS
  if (isTRUE(carbamidomethyl)) {
    masses[["C"]] <- masses[["C"]] + SEQPROFILE_CARBAMIDOMETHYL_MONO
  }
  if (isTRUE(oxidation)) {
    masses[["M"]] <- masses[["M"]] + SEQPROFILE_OXIDATION_MONO
  }
  masses
}

#' Monoisotopic mass of peptides (neutral, [M]).
#'
#' @param masses Residue masses; the default is unmodified, see
#'   `seqprofile_residue_masses()` for modified Cys / Met.
#' @return Numeric vector; `NA` for a peptide with a non-canonical residue.
seqprofile_mono_mass <- function(peptides, masses = SEQPROFILE_MONO_MASS) {
  vapply(
    strsplit(as.character(peptides), ""),
    function(aa) {
      if (length(aa) == 0) {
        return(NA_real_)
      }
      sum(masses[aa]) + SEQPROFILE_WATER_MONO
    },
    numeric(1)
  )
}

#' Theoretical b and y fragment ions of one peptide.
#'
#' b(i) holds the first i residues, y(i) the last i residues plus water; both
#' carry `charge` protons. Ions run from 1 to length - 1.
#'
#' @return data.frame(ion, type, number, fragment, mz, intensity), with
#'   `intensity` fixed at 1.
seqprofile_fragment_ions <- function(
  peptide,
  carbamidomethyl = FALSE,
  oxidation = FALSE,
  charge = 1L
) {
  peptide <- toupper(as.character(peptide)[1])
  aa <- strsplit(peptide, "")[[1]]
  n <- length(aa)
  if (n < 2) {
    seqprofile_abort(
      "A peptide needs at least 2 residues to have b/y fragment ions.",
      "seqprofile_short_sequence"
    )
  }
  res_mass <- seqprofile_residue_masses(carbamidomethyl, oxidation)[aa]
  if (anyNA(res_mass)) {
    seqprofile_abort(
      "Fragment ions cannot be computed for a peptide with non-canonical residues.",
      "seqprofile_bad_param"
    )
  }
  if (length(charge) != 1 || is.na(charge) || charge < 1) {
    seqprofile_abort(
      "Fragment charge must be 1 or more.",
      "seqprofile_bad_param"
    )
  }
  i <- seq_len(n - 1L)
  b <- cumsum(res_mass)[i]
  y <- cumsum(rev(res_mass))[i] + SEQPROFILE_WATER_MONO
  suffix <- if (charge > 1) paste0(" ", charge, "+") else ""
  data.frame(
    ion = paste0(rep(c("b", "y"), each = n - 1L), c(i, i), suffix),
    type = rep(c("b", "y"), each = n - 1L),
    number = c(i, i),
    fragment = c(substring(peptide, 1L, i), substring(peptide, n - i + 1L, n)),
    mz = (unname(c(b, y)) + charge * SEQPROFILE_PROTON_MONO) / charge,
    intensity = 1,
    stringsAsFactors = FALSE
  )
}

#' Stick spectrum for a `seqprofile_fragment_ions()` result.
#'
#' The points carry a `text` aesthetic for plotly hover.
plot_fragment_spectrum <- function(ions, title = NULL) {
  ions$hover <- sprintf(
    "%s (%s)<br>m/z: %.4f",
    ions$ion,
    ions$fragment,
    ions$mz
  )
  # b and y labels at different heights so near-isobaric pairs stay readable
  ions$label_y <- ions$intensity + ifelse(ions$type == "b", 0.04, 0.09)
  ggplot2::ggplot(ions, ggplot2::aes(x = mz, colour = type)) +
    ggplot2::geom_segment(ggplot2::aes(xend = mz, y = 0, yend = intensity)) +
    # `text` is not a ggplot2 aesthetic; it is read by plotly::ggplotly()
    suppressWarnings(ggplot2::geom_point(
      ggplot2::aes(y = intensity, text = hover),
      size = 0.8
    )) +
    ggplot2::geom_text(
      ggplot2::aes(y = label_y, label = ion),
      size = 3,
      show.legend = FALSE
    ) +
    ggplot2::scale_colour_manual(
      values = c(b = "#1B4965", y = "#c0392b"),
      name = "Ion series"
    ) +
    ggplot2::labs(title = title, x = "m/z", y = "Relative intensity")
}

#' Cleave one sequence with a residue-specific rule.
#'
#' @param residues,blocked_by Character vectors of one-letter codes.
#' @param terminus "C" cuts after `residues`, "N" cuts before them.
#' @param max_missed Peptides spanning up to this many uncut sites are added.
#' @return data.frame(start, end, length, sequence, missed_cleavages,
#'   mono_mass), ordered by start then end.
digest_single_sequence <- function(
  sequence,
  residues,
  terminus = "C",
  blocked_by = character(0),
  max_missed = 0L
) {
  aa <- strsplit(sequence, "")[[1]]
  n <- length(aa)
  # Bond i joins residues i and i + 1
  i <- seq_len(max(n - 1L, 0L))
  cut <- if (terminus == "C") {
    aa[i] %in% residues & !(aa[i + 1L] %in% blocked_by)
  } else {
    aa[i + 1L] %in% residues & !(aa[i] %in% blocked_by)
  }
  bonds <- i[cut]
  starts <- c(1L, bonds + 1L)
  ends <- c(bonds, n)
  k <- length(starts)

  pep <- do.call(
    rbind,
    lapply(0:min(max_missed, k - 1L), function(m) {
      idx <- seq_len(k - m)
      data.frame(
        start = starts[idx],
        end = ends[idx + m],
        missed_cleavages = rep(as.integer(m), length(idx))
      )
    })
  )
  pep <- pep[order(pep$start, pep$end), ]
  rownames(pep) <- NULL
  pep$length <- pep$end - pep$start + 1L
  pep$sequence <- substring(sequence, pep$start, pep$end)
  pep$mono_mass <- seqprofile_mono_mass(pep$sequence)
  pep[c("start", "end", "length", "sequence", "missed_cleavages", "mono_mass")]
}

#' Theoretical digestion of a cleaned sequence and its sequence coverage.
#'
#' Coverage counts the residues that lie in at least one peptide whose length
#' is within `min_len`..`max_len` (a complete digest always covers 100 % of
#' the sequence, so only the peptides in a detectable size range are counted).
#' When `mz_min` and `mz_max` are given, a peptide must also have its 2+ or
#' 3+ ion inside that m/z range.
#'
#' @param sequence Cleaned sequence, e.g. `clean_protein_sequence()$sequence`.
#' @param enzyme_id A name of `SEQPROFILE_ENZYMES`, or "custom".
#' @param params Named list: `max_missed`, `min_len`, `max_len`, `mz_min`,
#'   `mz_max` (both `NA` or absent for no m/z filter), `carbamidomethyl` (TRUE
#'   adds 57.021464 Da per Cys), `oxidation` (TRUE adds 15.994915 Da per Met),
#'   and for the custom rule `residues`, `terminus` ("C" / "N") and
#'   `blocked_by`.
#' @return Named list: enzyme_id, enzyme_name, rule, sequence, params,
#'   peptides (with `mz_1`, `mz_2`, `mz_3` for [M+zH]z+ and an `in_range`
#'   column), covered (one logical per residue) and stats.
run_seq_digest <- function(sequence, enzyme_id = "trypsin", params = list()) {
  sequence <- toupper(as.character(sequence)[1])
  if (is.na(sequence) || !nzchar(sequence)) {
    seqprofile_abort("The sequence is empty.", "seqprofile_empty")
  }

  if (identical(enzyme_id, "custom")) {
    spec <- list(
      name = "Custom rule",
      residues = params$residues,
      terminus = toupper(as.character(params$terminus)[1]),
      blocked_by = params$blocked_by
    )
  } else {
    spec <- SEQPROFILE_ENZYMES[[enzyme_id]]
    if (is.null(spec)) {
      seqprofile_abort(
        paste0("Unknown enzyme: ", enzyme_id),
        "seqprofile_bad_param"
      )
    }
  }
  residues <- seqprofile_parse_residues(spec$residues)
  blocked_by <- seqprofile_parse_residues(spec$blocked_by, "Blocking residues")
  if (length(residues) == 0) {
    seqprofile_abort(
      "Enter at least one cleavage residue for the custom rule.",
      "seqprofile_bad_param"
    )
  }
  if (is.na(spec$terminus) || !spec$terminus %in% c("C", "N")) {
    seqprofile_abort(
      "The cleavage side must be 'C' or 'N'.",
      "seqprofile_bad_param"
    )
  }

  p <- list(max_missed = 0L, min_len = 6L, max_len = 30L)
  for (nm in intersect(names(params), names(p))) {
    value <- params[[nm]]
    if (length(value) == 1) p[[nm]] <- value
  }
  whole <- function(x, min) !is.na(x) && x >= min && x == round(x)
  if (!whole(p$max_missed, 0)) {
    seqprofile_abort(
      "Missed cleavages must be a whole number of 0 or more.",
      "seqprofile_bad_param"
    )
  }
  if (!whole(p$min_len, 1) || !whole(p$max_len, 1) || p$min_len > p$max_len) {
    seqprofile_abort(
      "Peptide length limits must be whole numbers with minimum <= maximum.",
      "seqprofile_bad_param"
    )
  }
  p <- lapply(p, as.integer)
  p$carbamidomethyl <- isTRUE(params$carbamidomethyl)
  p$oxidation <- isTRUE(params$oxidation)
  p$residues <- paste(residues, collapse = "")
  p$terminus <- spec$terminus
  p$blocked_by <- paste(blocked_by, collapse = "")
  one_number <- function(x) {
    if (length(x) == 1) suppressWarnings(as.numeric(x)) else NA_real_
  }
  p$mz_min <- one_number(params$mz_min)
  p$mz_max <- one_number(params$mz_max)
  use_mz <- !is.na(p$mz_min) || !is.na(p$mz_max)
  if (
    use_mz &&
      (is.na(p$mz_min) ||
        is.na(p$mz_max) ||
        p$mz_min < 0 ||
        p$mz_min >= p$mz_max)
  ) {
    seqprofile_abort(
      "Enter both m/z limits, with minimum < maximum, or switch the m/z filter off.",
      "seqprofile_bad_param"
    )
  }

  peptides <- digest_single_sequence(
    sequence,
    residues,
    spec$terminus,
    blocked_by,
    p$max_missed
  )
  peptides$mono_mass <- seqprofile_mono_mass(
    peptides$sequence,
    seqprofile_residue_masses(p$carbamidomethyl, p$oxidation)
  )
  for (z in 1:3) {
    peptides[[paste0("mz_", z)]] <- (peptides$mono_mass +
      z * SEQPROFILE_PROTON_MONO) /
      z
  }
  in_mz <- function(mz) !is.na(mz) & mz >= p$mz_min & mz <= p$mz_max
  peptides$in_range <- peptides$length >= p$min_len &
    peptides$length <= p$max_len &
    (!use_mz | in_mz(peptides$mz_2) | in_mz(peptides$mz_3))

  n <- nchar(sequence)
  kept <- peptides[peptides$in_range, ]
  depth <- cumsum(
    tabulate(kept$start, n + 1L) - tabulate(kept$end + 1L, n + 1L)
  )
  covered <- depth[seq_len(n)] > 0

  list(
    enzyme_id = enzyme_id,
    enzyme_name = spec$name,
    rule = seqprofile_enzyme_rule(residues, spec$terminus, blocked_by),
    sequence = sequence,
    params = p,
    peptides = peptides,
    covered = covered,
    stats = list(
      seq_length = n,
      n_sites = sum(peptides$missed_cleavages == 0) - 1L,
      n_peptides = nrow(peptides),
      n_in_range = sum(peptides$in_range),
      covered_residues = sum(covered),
      coverage_pct = 100 * mean(covered)
    )
  )
}

# ── Shared Plot Aesthetics Helpers ───────────────────────────────────────────

get_da_theme <- function(theme_name = "bw", base_size = 16) {
  if (is.null(theme_name) || !nzchar(theme_name)) {
    theme_name <- "bw"
  }
  switch(
    theme_name,
    classic = ggplot2::theme_classic(base_size = base_size),
    minimal = ggplot2::theme_minimal(base_size = base_size),
    light = ggplot2::theme_light(base_size = base_size),
    linedraw = ggplot2::theme_linedraw(base_size = base_size),
    grey = ggplot2::theme_grey(base_size = base_size),
    ggplot2::theme_bw(base_size = base_size)
  )
}

# ═══════════════════════════════════════════════════════════════════════════════
# TARGETED PROTEOMICS ASSAY DESIGN (SRM / MRM / PRM)
# ═══════════════════════════════════════════════════════════════════════════════
# Surrogate peptide evaluation and product-ion transition selection following
# CPTAC / Hoofnagle et al., Clin. Chem. 2016;62(1):48-69 (PMC4830481).

#' Enzyme-aware in silico digestion of a FASTA proteome for proteotypicity checks.
#'
#' @param fasta_seqs Named character vector of protein sequences (e.g. from
#'   `read_fasta_custom()`).
#' @param residues,blocked_by Cleavage and blocking residue strings/vectors.
#' @param terminus `"C"` (cleave after `residues`) or `"N"` (cleave before).
#' @param max_missed Maximum missed cleavages generated per protein.
#' @param min_len,max_len Peptide length bounds retained in the lookup table.
#' @return `data.frame(protein, peptide)` with distinct `(protein, peptide)` rows.
digest_proteome_fasta <- function(
  fasta_seqs,
  residues = "KR",
  terminus = "C",
  blocked_by = "P",
  max_missed = 1L,
  min_len = 5L,
  max_len = 50L
) {
  empty <- data.frame(
    protein = character(0),
    peptide = character(0),
    stringsAsFactors = FALSE
  )
  if (is.null(fasta_seqs) || length(fasta_seqs) == 0) {
    return(empty)
  }
  seqs <- toupper(gsub("[^A-Z*]", "", as.character(fasta_seqs)))
  prot_ids <- names(fasta_seqs)
  if (is.null(prot_ids)) {
    prot_ids <- paste0("prot_", seq_along(seqs))
  }
  max_missed <- max(0L, as.integer(max_missed)[1])
  min_len <- max(1L, as.integer(min_len)[1])
  max_len <- max(min_len, as.integer(max_len)[1])

  rx <- protease_regex_from_rule(
    cut = paste(residues, collapse = ""),
    nocut = paste(blocked_by, collapse = ""),
    sense = terminus
  )
  frags_list <- if (is.null(rx)) {
    as.list(seqs)
  } else {
    strsplit(seqs, rx, perl = TRUE)
  }

  pep_list <- lapply(frags_list, function(fr) {
    fr <- fr[!is.na(fr) & nzchar(fr)]
    k <- length(fr)
    if (k == 0L) {
      return(character(0))
    }
    out <- fr
    if (max_missed > 0L && k > 1L) {
      for (m in seq_len(min(max_missed, k - 1L))) {
        idx <- seq_len(k - m)
        joined <- vapply(
          idx,
          function(i) paste0(fr[i:(i + m)], collapse = ""),
          character(1)
        )
        out <- c(out, joined)
      }
    }
    len <- nchar(out)
    unique(out[len >= min_len & len <= max_len])
  })

  lens <- lengths(pep_list)
  if (sum(lens) == 0L) {
    return(empty)
  }
  data.frame(
    protein = rep(prot_ids, lens),
    peptide = unlist(pep_list, use.names = FALSE),
    stringsAsFactors = FALSE
  )
}

#' Classify candidate peptides for proteotypicity against a digested FASTA.
#'
#' When `digest_df` is `NULL`, only intra-sequence multiplicity within
#' `peptides` is checked. When `equate_il = TRUE`, Ile (`I`) and Leu (`L`) are
#' treated as indistinguishable (isobaric in standard SRM/MRM/PRM).
#'
#' @return `data.frame(peptide, key, proteotypicity, n_proteins, mapped_proteins)`
#'   aligned 1:1 with `peptides`.
classify_targeted_proteotypicity <- function(
  peptides,
  digest_df = NULL,
  equate_il = TRUE
) {
  peptides <- toupper(as.character(peptides))
  norm_il <- function(x) if (isTRUE(equate_il)) chartr("I", "L", x) else x
  pep_key <- norm_il(peptides)

  if (is.null(digest_df)) {
    counts <- table(pep_key)
    n_occ <- as.integer(counts[pep_key])
    return(data.frame(
      peptide = peptides,
      proteotypicity = ifelse(
        n_occ <= 1L,
        "Unique (in sequence)",
        "Repeated in sequence"
      ),
      n_proteins = n_occ,
      mapped_proteins = NA_character_,
      stringsAsFactors = FALSE
    ))
  }

  if (nrow(digest_df) == 0L) {
    return(data.frame(
      peptide = peptides,
      proteotypicity = rep("Not in FASTA", length(peptides)),
      n_proteins = rep(0L, length(peptides)),
      mapped_proteins = rep(NA_character_, length(peptides)),
      stringsAsFactors = FALSE
    ))
  }

  db_key <- norm_il(toupper(as.character(digest_df$peptide)))
  keep <- db_key %in% unique(pep_key)
  if (!any(keep)) {
    return(data.frame(
      peptide = peptides,
      proteotypicity = rep("Not in FASTA", length(peptides)),
      n_proteins = rep(0L, length(peptides)),
      mapped_proteins = rep(NA_character_, length(peptides)),
      stringsAsFactors = FALSE
    ))
  }

  sub_df <- unique(data.frame(
    key = db_key[keep],
    protein = as.character(digest_df$protein[keep]),
    stringsAsFactors = FALSE
  ))
  by_key <- split(sub_df$protein, sub_df$key)
  grouped <- data.frame(
    key = names(by_key),
    n_proteins = vapply(by_key, function(p) length(unique(p)), integer(1)),
    mapped_proteins = vapply(
      by_key,
      function(p) paste(unique(p), collapse = "; "),
      character(1)
    ),
    stringsAsFactors = FALSE
  )

  idx <- match(pep_key, grouped$key)
  n_prot <- ifelse(is.na(idx), 0L, grouped$n_proteins[idx])
  mapped <- ifelse(is.na(idx), NA_character_, grouped$mapped_proteins[idx])
  status <- ifelse(
    n_prot == 0L,
    "Not in FASTA",
    ifelse(n_prot == 1L, "Proteotypic", "Shared")
  )

  data.frame(
    peptide = peptides,
    proteotypicity = status,
    n_proteins = as.integer(n_prot),
    mapped_proteins = mapped,
    stringsAsFactors = FALSE
  )
}

#' Candidate product-ion transitions for one peptide in SRM / MRM / PRM.
#'
#' Filters product `y`-ions (`y3`..`y_{n-1}`) against the active precursor `m/z`
#' (`mz_2` for `2+` precursors, `mz_3` for `3+` precursors, up to
#' `product_mz_max`) to minimise chemical noise and preserve C-terminal heavy
#' SIS isotope labels. Ranks valid `y3+` transitions by proline-N-side cleavage
#' (`X-P`, `y`-fragment starting with `P`) first, `1+` ahead of `2+` on ties,
#' then descending `m/z` without duplicating the same `y_k` cleavage ordinal.
#' Attaches an explicit `attr(ions, "warning")` when `2+` fragments are
#' inspected on an active `2+` precursor (`product m/z < precursor m/z`).
#'
#' @return `seqprofile_fragment_ions()` data frame with added columns
#'   `product_charge`, `above_precursor`, `above_precursor_2`,
#'   `proline_enhanced`, `recommended`, and `transition_rank`.
select_targeted_transitions <- function(
  peptide,
  carbamidomethyl = TRUE,
  oxidation = FALSE,
  charge = NULL,
  precursor_charge = 2L,
  max_transitions = 5L,
  product_mz_max = 1500
) {
  masses <- seqprofile_residue_masses(carbamidomethyl, oxidation)
  mono <- seqprofile_mono_mass(peptide, masses)
  mz_2 <- (mono + 2 * SEQPROFILE_PROTON_MONO) / 2
  mz_3 <- (mono + 3 * SEQPROFILE_PROTON_MONO) / 3

  active_z <- if (
    !is.null(precursor_charge) &&
      length(precursor_charge) >= 1L &&
      !is.na(precursor_charge[1]) &&
      as.integer(precursor_charge[1]) == 3L
  ) {
    3L
  } else {
    2L
  }
  active_mz <- if (active_z == 3L) mz_3 else mz_2

  charges <- if (is.null(charge)) {
    if (active_z == 3L) c(1L, 2L) else 1L
  } else {
    z_vec <- as.integer(charge)
    if (length(z_vec) == 0L || anyNA(z_vec) || any(z_vec < 1L)) {
      seqprofile_abort(
        "Fragment charge must be 1 or more.",
        "seqprofile_bad_param"
      )
    }
    sort(unique(z_vec))
  }

  warning_msg <- if (active_z == 2L && 2L %in% charges) {
    paste0(
      "Doubly charged (2+) y-ions of a 2+ precursor always have product m/z < ",
      "precursor m/z ([M+2H]2+) and experience elevated chemical noise; 1+ y-ions ",
      "above [M+2H]2+ are recommended."
    )
  } else {
    NULL
  }

  ions_list <- lapply(charges, function(z) {
    df <- seqprofile_fragment_ions(
      peptide,
      carbamidomethyl = carbamidomethyl,
      oxidation = oxidation,
      charge = z
    )
    df$product_charge <- as.integer(z)
    df
  })
  ions <- do.call(rbind, ions_list)
  rownames(ions) <- NULL

  ions$above_precursor <- ions$type == "y" &
    ions$number >= 3L &
    ions$mz > active_mz &
    ions$mz <= product_mz_max
  ions$above_precursor_2 <- ions$type == "y" &
    ions$number >= 3L &
    ions$mz > mz_2 &
    ions$mz <= product_mz_max
  ions$proline_enhanced <- ions$type == "y" & startsWith(ions$fragment, "P")
  ions$recommended <- FALSE
  ions$transition_rank <- NA_integer_

  cand_idx <- which(ions$above_precursor)
  if (length(cand_idx) > 0L && max_transitions > 0L) {
    # Prefer proline-enhanced y3+ ions first, 1+ over 2+ on ties, then higher m/z
    ord <- cand_idx[order(
      !ions$proline_enhanced[cand_idx],
      ions$product_charge[cand_idx],
      -ions$mz[cand_idx]
    )]
    ord <- ord[!duplicated(ions$number[ord])]
    pick <- head(ord, as.integer(max_transitions))
    ions$recommended[pick] <- TRUE
    ions$transition_rank[pick] <- seq_along(pick)
  }

  attr(ions, "mz_2") <- mz_2
  attr(ions, "mz_3") <- mz_3
  attr(ions, "active_precursor_charge") <- active_z
  attr(ions, "active_precursor_mz") <- active_mz
  attr(ions, "warning") <- warning_msg
  ions
}

#' Stick spectrum highlighting recommended SRM / MRM / PRM transitions.
plot_targeted_spectrum <- function(
  ions,
  precursor_mz = attr(ions, "active_precursor_mz"),
  mz_2 = NULL,
  title = NULL
) {
  vline_mz <- if (!is.null(mz_2)) {
    mz_2
  } else if (!is.null(precursor_mz)) {
    precursor_mz
  } else {
    attr(ions, "mz_2")
  }
  ions$series <- ifelse(
    isTRUE(ions$recommended) | ions$recommended,
    "Recommended y-transition",
    ifelse(ions$type == "y", "Other y-ion", "b-ion")
  )
  ions$series <- factor(
    ions$series,
    levels = c("Recommended y-transition", "Other y-ion", "b-ion")
  )
  ions$hover <- sprintf(
    "%s (%s)<br>m/z: %.4f%s",
    ions$ion,
    ions$fragment,
    ions$mz,
    ifelse(
      ions$recommended,
      sprintf("<br><b>Transition #%d</b>", ions$transition_rank),
      ""
    )
  )
  ions$label_y <- ions$intensity + ifelse(ions$type == "b", 0.04, 0.09)

  p <- ggplot2::ggplot(ions, ggplot2::aes(x = mz, colour = series)) +
    ggplot2::geom_segment(
      ggplot2::aes(
        xend = mz,
        y = 0,
        yend = intensity,
        linewidth = ifelse(recommended, 1.15, 0.55)
      )
    ) +
    ggplot2::scale_linewidth_identity() +
    suppressWarnings(ggplot2::geom_point(
      ggplot2::aes(y = intensity, text = hover),
      size = 1.4
    )) +
    ggplot2::geom_text(
      ggplot2::aes(y = label_y, label = ion),
      size = 3,
      show.legend = FALSE
    ) +
    ggplot2::scale_colour_manual(
      values = c(
        "Recommended y-transition" = "#2D6A4F",
        "Other y-ion" = "#E76F51",
        "b-ion" = "#5FA8D3"
      ),
      name = "Ion class",
      drop = FALSE
    ) +
    ggplot2::labs(title = title, x = "Product m/z", y = "Relative intensity")

  if (!is.null(vline_mz) && length(vline_mz) == 1L && is.finite(vline_mz)) {
    p <- p +
      ggplot2::geom_vline(
        xintercept = vline_mz,
        linetype = "dashed",
        colour = "#1B4965",
        linewidth = 0.6
      )
  }
  p
}

#' Evaluate and rank in silico digested peptides for SRM / MRM / PRM assays.
#'
#' Applies sequence, cleavage-context, chemical-stability, chromatographic,
#' proteotypicity, and transition-count criteria from Hoofnagle et al. (2016,
#' PMC4830481) and CPTAC targeted proteomics guidelines.
#'
#' @param digest_res Output list from `run_seq_digest()`.
#' @param digest_df Optional `data.frame(protein, peptide)` from
#'   `digest_proteome_fasta()`. `NULL` falls back to intra-sequence uniqueness.
#' @param opts Optional named list overriding rule thresholds/toggles:
#'   `opt_min_len` (8), `opt_max_len` (22), `hard_min_len` (7),
#'   `hard_max_len` (25), `mz_min` (350), `mz_max` (1250),
#'   `min_transitions` (3), `max_transitions` (5), `allow_alkylated_cys` (TRUE),
#'   `penalize_met` (TRUE), `penalize_trp` (TRUE), `gravy_min` (-2.0),
#'   `gravy_max` (1.0), `equate_il` (TRUE).
#' @return `data.frame` of evaluated peptides ordered from best to worst, with
#'   `attr(out, "tier_residue_state")` giving per-residue coverage tier
#'   (`"Recommended"`, `"Conditional"`, or `"None"`).
evaluate_targeted_candidates <- function(
  digest_res,
  digest_df = NULL,
  opts = list()
) {
  defaults <- list(
    opt_min_len = 8L,
    opt_max_len = 22L,
    hard_min_len = 7L,
    hard_max_len = 25L,
    mz_min = 350,
    mz_max = 1250,
    min_transitions = 3L,
    max_transitions = 5L,
    allow_alkylated_cys = TRUE,
    penalize_met = TRUE,
    penalize_trp = TRUE,
    gravy_min = -2.0,
    gravy_max = 1.0,
    equate_il = TRUE
  )
  for (nm in intersect(names(opts), names(defaults))) {
    val <- opts[[nm]]
    if (!is.null(val) && length(val) == 1L && !is.na(val)) {
      defaults[[nm]] <- val
    }
  }
  cfg <- defaults

  pep <- digest_res$peptides
  full_seq <- digest_res$sequence
  seq_len <- nchar(full_seq)
  aa_full <- strsplit(full_seq, "")[[1]]
  carbamidomethyl <- isTRUE(digest_res$params$carbamidomethyl)
  oxidation <- isTRUE(digest_res$params$oxidation)

  # Identify the cleavage residues used in the digest for ragged-end checks
  spec <- if (identical(digest_res$enzyme_id, "custom")) {
    list(
      residues = digest_res$params$residues,
      terminus = digest_res$params$terminus
    )
  } else {
    SEQPROFILE_ENZYMES[[digest_res$enzyme_id]]
  }
  cut_res <- if (!is.null(spec) && !is.null(spec$residues)) {
    seqprofile_parse_residues(spec$residues)
  } else {
    c("K", "R")
  }

  prot_info <- classify_targeted_proteotypicity(
    pep$sequence,
    digest_df = digest_df,
    equate_il = cfg$equate_il
  )

  n_pep <- nrow(pep)
  flanked <- character(n_pep)
  gravy_vec <- rep(NA_real_, n_pep)
  active_prec_vec <- rep(2L, n_pep)
  n_y_above <- integer(n_pep)
  top_trans <- character(n_pep)
  scores <- numeric(n_pep)
  tiers <- character(n_pep)
  flags_out <- character(n_pep)

  for (idx in seq_len(n_pep)) {
    s <- pep$start[idx]
    e <- pep$end[idx]
    sq <- pep$sequence[idx]
    ln <- pep$length[idx]
    mc <- pep$missed_cleavages[idx]
    mz2 <- pep$mz_2[idx]
    mz3 <- pep$mz_3[idx]
    aa_pep <- strsplit(sq, "")[[1]]

    prev_aa <- if (s > 1L) aa_full[s - 1L] else "-"
    next_aa <- if (e < seq_len) aa_full[e + 1L] else "-"
    flanked[idx] <- paste0(prev_aa, ".", sq, ".", next_aa)

    score <- 100
    critical <- character(0)
    major <- character(0)
    minor <- character(0)

    bad_aa <- unique(setdiff(aa_pep, SEQPROFILE_AA))
    if (length(bad_aa) > 0L) {
      critical <- c(
        critical,
        sprintf("Non-canonical residue (%s)", paste(bad_aa, collapse = ","))
      )
      score <- score - 100
    } else {
      gravy_val <- GRAVY(sq)
      gravy_vec[idx] <- gravy_val

      # 1. Proteotypicity
      p_stat <- prot_info$proteotypicity[idx]
      if (identical(p_stat, "Shared")) {
        critical <- c(
          critical,
          sprintf("Shared (%d proteins)", prot_info$n_proteins[idx])
        )
        score <- score - 60
      } else if (identical(p_stat, "Repeated in sequence")) {
        critical <- c(critical, "Repeated within protein")
        score <- score - 60
      } else if (identical(p_stat, "Not in FASTA")) {
        major <- c(major, "Not found in FASTA digest")
        score <- score - 15
      }

      # 2. Length & precursor m/z
      if (ln < cfg$hard_min_len || ln > cfg$hard_max_len) {
        critical <- c(
          critical,
          sprintf(
            "Length %d aa (outside %d-%d)",
            ln,
            cfg$hard_min_len,
            cfg$hard_max_len
          )
        )
        score <- score - 40
      } else if (ln < cfg$opt_min_len || ln > cfg$opt_max_len) {
        minor <- c(
          minor,
          sprintf(
            "Suboptimal length (%d aa; ideal %d-%d)",
            ln,
            cfg$opt_min_len,
            cfg$opt_max_len
          )
        )
        score <- score - 8
      }

      in_mz2 <- !is.na(mz2) && mz2 >= cfg$mz_min && mz2 <= cfg$mz_max
      in_mz3 <- !is.na(mz3) && mz3 >= cfg$mz_min && mz3 <= cfg$mz_max
      active_prec_z <- if (in_mz2 || !in_mz3) 2L else 3L
      active_prec_vec[idx] <- active_prec_z
      if (!in_mz2 && !in_mz3) {
        critical <- c(
          critical,
          sprintf("2+/3+ m/z outside %g-%g", cfg$mz_min, cfg$mz_max)
        )
        score <- score - 35
      }

      # 3. Missed cleavages, ragged ends, and cleavage context
      if (mc > 0L) {
        critical <- c(critical, sprintf("Missed cleavages (%d)", mc))
        score <- score - 45 * mc
      }

      ragged_n <- (s > 2L &&
        aa_full[s - 2L] %in% cut_res &&
        aa_full[s - 1L] %in% cut_res) ||
        (s > 1L && aa_full[s - 1L] %in% cut_res && aa_pep[1L] %in% cut_res)
      ragged_c <- (e < seq_len &&
        aa_pep[ln] %in% cut_res &&
        aa_full[e + 1L] %in% cut_res) ||
        (ln >= 2L &&
          e < seq_len &&
          aa_pep[ln - 1L] %in% cut_res &&
          aa_pep[ln] %in% cut_res)

      if (ragged_n) {
        critical <- c(critical, "Ragged N-end (dibasic)")
        score <- score - 30
      }
      if (ragged_c) {
        critical <- c(critical, "Ragged C-end (dibasic)")
        score <- score - 30
      }

      if (grepl("[KR]P", sq)) {
        major <- c(major, "Internal KP/RP (slow cleavage)")
        score <- score - 20
      }

      if (s <= 2L) {
        major <- c(major, "Protein N-terminus (Met clip / N-acetyl risk)")
        score <- score - 20
      }

      acidic_flank <- (s > 1L && aa_pep[1L] %in% c("D", "E")) ||
        (ln >= 2L && aa_pep[ln - 1L] %in% c("D", "E")) ||
        (e < seq_len && aa_full[e + 1L] %in% c("D", "E"))
      if (acidic_flank) {
        minor <- c(minor, "Acidic residue near cleavage site")
        score <- score - 5
      }

      # 4. Chemical / PTM stability (Hoofnagle et al., PMC4830481)
      if (grepl("^[QE]", sq)) {
        critical <- c(critical, "N-term Q/E (pyroglutamate)")
        score <- score - 35
      }
      if (startsWith(sq, "C")) {
        critical <- c(critical, "N-term Cys (cyclization)")
        score <- score - 35
      } else if (grepl("C", sq)) {
        if (carbamidomethyl && isTRUE(cfg$allow_alkylated_cys)) {
          major <- c(major, "Contains Cys (alkylated)")
          score <- score - 12
        } else {
          critical <- c(critical, "Unalkylated Cys")
          score <- score - 30
        }
      }

      if (isTRUE(cfg$penalize_met) && grepl("M", sq)) {
        major <- c(major, "Contains Met (oxidation)")
        score <- score - 22
      }
      if (isTRUE(cfg$penalize_trp) && grepl("W", sq)) {
        major <- c(major, "Contains Trp (oxidation)")
        score <- score - 18
      }

      if (grepl("DP", sq)) {
        critical <- c(critical, "DP motif (acid cleavage)")
        score <- score - 30
      }
      if (grepl("NG|QG", sq)) {
        critical <- c(critical, "NG/QG motif (fast deamidation)")
        score <- score - 25
      } else if (grepl("NS|DG", sq)) {
        minor <- c(minor, "NS/DG motif (slow deamidation/isomerization)")
        score <- score - 8
      }

      ext_sq <- substring(full_seq, s, min(seq_len, e + 2L))
      if (grepl("N[^P][ST]", ext_sq)) {
        major <- c(major, "N-X-S/T sequon (glycosylation)")
        score <- score - 20
      }

      # 5. LC retention / solubility (GRAVY)
      if (!is.na(gravy_val)) {
        if (gravy_val < cfg$gravy_min) {
          critical <- c(
            critical,
            sprintf("Too hydrophilic (GRAVY %.2f)", gravy_val)
          )
          score <- score - 25
        } else if (gravy_val > cfg$gravy_max) {
          critical <- c(
            critical,
            sprintf("Too hydrophobic (GRAVY %.2f)", gravy_val)
          )
          score <- score - 25
        } else if (gravy_val < -1.5 || gravy_val > 0.8) {
          minor <- c(minor, sprintf("Borderline GRAVY (%.2f)", gravy_val))
          score <- score - 5
        }
      }

      # 6. Heavy SIS standard compatibility & product transitions
      if (!grepl("[KR]$", sq)) {
        minor <- c(minor, "No C-term K/R for standard SIS label")
        score <- score - 8
      }

      if (ln >= 2L) {
        ions <- select_targeted_transitions(
          sq,
          carbamidomethyl = carbamidomethyl,
          oxidation = oxidation,
          charge = NULL,
          precursor_charge = active_prec_z,
          max_transitions = cfg$max_transitions
        )
        n_y <- length(unique(ions$number[ions$above_precursor]))
        n_y_above[idx] <- n_y
        rec <- ions[ions$recommended, ]
        if (nrow(rec) > 0L) {
          rec <- rec[order(rec$transition_rank), ]
          top_trans[idx] <- paste(
            sprintf("%s (%.2f)", rec$ion, rec$mz),
            collapse = ", "
          )
        }
        if (n_y < cfg$min_transitions) {
          critical <- c(
            critical,
            sprintf("Only %d y-ion(s) > m/z(%d+)", n_y, active_prec_z)
          )
          score <- score - 30
        }
      }

      n_internal_pro <- if (ln > 2L) sum(aa_pep[2:(ln - 1L)] == "P") else 0L
      if (n_internal_pro >= 2L) {
        minor <- c(minor, "Multiple internal Pro (fragmentation bias)")
        score <- score - 6
      }
    }

    score <- max(0, min(100, round(score)))
    scores[idx] <- score

    all_flags <- c(critical, major, minor)
    flags_out[idx] <- if (length(all_flags) == 0L) {
      "Optimal candidate"
    } else {
      paste(all_flags, collapse = "; ")
    }

    tiers[idx] <- if (
      length(critical) == 0L && length(major) == 0L && score >= 85
    ) {
      "Recommended"
    } else if (length(critical) == 0L && score >= 55) {
      "Conditional"
    } else {
      "Avoid"
    }
  }

  out <- data.frame(
    peptide_index = seq_len(n_pep),
    tier = tiers,
    score = as.integer(scores),
    sequence = pep$sequence,
    flanked_sequence = flanked,
    start = pep$start,
    end = pep$end,
    length = pep$length,
    missed_cleavages = pep$missed_cleavages,
    mono_mass = pep$mono_mass,
    mz_2 = pep$mz_2,
    mz_3 = pep$mz_3,
    active_precursor_charge = active_prec_vec,
    gravy = gravy_vec,
    proteotypicity = prot_info$proteotypicity,
    n_proteins = prot_info$n_proteins,
    mapped_proteins = prot_info$mapped_proteins,
    n_y_above_precursor = n_y_above,
    n_y_above_mz2 = n_y_above,
    top_transitions = top_trans,
    flags = flags_out,
    stringsAsFactors = FALSE
  )

  tier_order <- match(out$tier, c("Recommended", "Conditional", "Avoid"))
  out <- out[order(tier_order, -out$score, out$start, out$end), ]
  out$rank <- seq_len(nrow(out))
  rownames(out) <- NULL

  # Per-residue best candidate tier across the protein sequence
  res_state <- rep("None", seq_len)
  cond_rows <- out[out$tier == "Conditional", ]
  for (i in seq_len(nrow(cond_rows))) {
    res_state[cond_rows$start[i]:cond_rows$end[i]] <- "Conditional"
  }
  rec_rows <- out[out$tier == "Recommended", ]
  for (i in seq_len(nrow(rec_rows))) {
    res_state[rec_rows$start[i]:rec_rows$end[i]] <- "Recommended"
  }
  attr(out, "tier_residue_state") <- res_state
  out
}

#' Build a Skyline-compatible SRM / MRM / PRM transition list table.
#'
#' Exports recommended transitions (`Recommended` and `Conditional` tiers by
#' default) filtered against the active precursor (`2+`, or `3+` when `mz_2` is
#' outside `[mz_min, mz_max]` and `mz_3` is inside), with optional paired Heavy
#' SIS isotope standards (`+8.014199 Da` `[13C6, 15N2]-Lys` / `+10.008269 Da`
#' `[13C6, 15N4]-Arg`).
build_targeted_transition_list <- function(
  candidates_df,
  protein_name = "TargetProtein",
  carbamidomethyl = TRUE,
  oxidation = FALSE,
  tiers_keep = c("Recommended", "Conditional"),
  max_transitions = 5L,
  mz_min = 350,
  mz_max = 1250,
  include_heavy_sis = FALSE
) {
  empty <- data.frame(
    ProteinName = character(0),
    PeptideSequence = character(0),
    ModifiedSequence = character(0),
    IsotopeLabelType = character(0),
    Start = integer(0),
    End = integer(0),
    Tier = character(0),
    CandidateRank = integer(0),
    CandidateScore = integer(0),
    Proteotypicity = character(0),
    PrecursorCharge = integer(0),
    PrecursorMz = numeric(0),
    FragmentIon = character(0),
    FragmentSequence = character(0),
    ProductCharge = integer(0),
    ProductMz = numeric(0),
    TransitionRank = integer(0),
    stringsAsFactors = FALSE
  )
  if (is.null(candidates_df) || nrow(candidates_df) == 0L) {
    return(empty)
  }
  sub_df <- candidates_df[candidates_df$tier %in% tiers_keep, , drop = FALSE]
  if (nrow(sub_df) == 0L) {
    return(empty)
  }
  if (is.null(protein_name) || is.na(protein_name) || !nzchar(protein_name)) {
    protein_name <- "TargetProtein"
  }

  format_mod_seq <- function(sq, heavy = FALSE) {
    out <- sq
    if (isTRUE(carbamidomethyl)) {
      out <- gsub("C", "C[+57.0215]", out, fixed = TRUE)
    }
    if (isTRUE(oxidation)) {
      out <- gsub("M", "M[+15.9949]", out, fixed = TRUE)
    }
    delta <- 0
    if (isTRUE(heavy)) {
      if (endsWith(sq, "K")) {
        out <- paste0(out, "[+8.0142]")
        delta <- SEQPROFILE_HEAVY_LYS_MONO
      } else if (endsWith(sq, "R")) {
        out <- paste0(out, "[+10.0083]")
        delta <- SEQPROFILE_HEAVY_ARG_MONO
      }
    }
    list(modified = out, delta = delta)
  }

  rows <- lapply(seq_len(nrow(sub_df)), function(i) {
    r <- sub_df[i, ]
    if (r$length < 2L || is.na(r$mono_mass)) {
      return(NULL)
    }
    prec_z <- if (
      "active_precursor_charge" %in% names(r) &&
        !is.na(r$active_precursor_charge) &&
        as.integer(r$active_precursor_charge) == 3L
    ) {
      3L
    } else {
      in_mz2 <- !is.na(r$mz_2) && r$mz_2 >= mz_min && r$mz_2 <= mz_max
      in_mz3 <- !is.na(r$mz_3) && r$mz_3 >= mz_min && r$mz_3 <= mz_max
      if (in_mz2 || !in_mz3) 2L else 3L
    }

    ions <- tryCatch(
      select_targeted_transitions(
        r$sequence,
        carbamidomethyl = carbamidomethyl,
        oxidation = oxidation,
        charge = NULL,
        precursor_charge = prec_z,
        max_transitions = max_transitions
      ),
      error = function(e) NULL
    )
    if (is.null(ions)) {
      return(NULL)
    }
    rec <- ions[ions$recommended, , drop = FALSE]
    if (nrow(rec) == 0L) {
      return(NULL)
    }
    rec <- rec[order(rec$transition_rank), , drop = FALSE]

    base_prec_mz <- if (prec_z == 2L) r$mz_2 else r$mz_3
    frag_ion_lbl <- paste0(rec$type, rec$number)

    label_modes <- if (isTRUE(include_heavy_sis) && grepl("[KR]$", r$sequence)) {
      c("light", "heavy")
    } else {
      "light"
    }

    pep_dfs <- lapply(label_modes, function(lbl) {
      is_heavy <- identical(lbl, "heavy")
      ms <- format_mod_seq(r$sequence, heavy = is_heavy)
      prec_mz <- base_prec_mz + ms$delta / prec_z
      prod_shift <- ifelse(rec$type == "y", ms$delta / rec$product_charge, 0)

      data.frame(
        ProteinName = rep(protein_name, nrow(rec)),
        PeptideSequence = rep(r$sequence, nrow(rec)),
        ModifiedSequence = rep(ms$modified, nrow(rec)),
        IsotopeLabelType = rep(lbl, nrow(rec)),
        Start = rep(r$start, nrow(rec)),
        End = rep(r$end, nrow(rec)),
        Tier = rep(r$tier, nrow(rec)),
        CandidateRank = rep(r$rank, nrow(rec)),
        CandidateScore = rep(r$score, nrow(rec)),
        Proteotypicity = rep(r$proteotypicity, nrow(rec)),
        PrecursorCharge = rep(prec_z, nrow(rec)),
        PrecursorMz = rep(round(prec_mz, 4), nrow(rec)),
        FragmentIon = frag_ion_lbl,
        FragmentSequence = rec$fragment,
        ProductCharge = as.integer(rec$product_charge),
        ProductMz = round(rec$mz + prod_shift, 4),
        TransitionRank = rec$transition_rank,
        stringsAsFactors = FALSE
      )
    })
    do.call(rbind, pep_dfs)
  })

  rows <- Filter(Negate(is.null), rows)
  if (length(rows) == 0L) {
    return(empty)
  }
  out_df <- do.call(rbind, rows)
  rownames(out_df) <- NULL
  out_df
}
