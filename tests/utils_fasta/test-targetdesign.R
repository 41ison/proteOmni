# Targeted proteomics assay design (SRM / MRM / PRM) — utils_fasta.r & mod_TargetDesign.r

test_that("digest_proteome_fasta digests FASTA entries with any protease rule", {
  seqs <- c(
    P1 = "MKAAAVVVKAEPTIDER",
    P2 = "MRLPEIVARGGGGGGR"
  )
  dig0 <- digest_proteome_fasta(seqs, max_missed = 0L, min_len = 6L, max_len = 30L)
  expect_true(all(c("AAAVVVK", "AEPTIDER", "LPEIVAR", "GGGGGGR") %in% dig0$peptide))
  expect_false("MK" %in% dig0$peptide)

  dig1 <- digest_proteome_fasta(seqs, max_missed = 1L, min_len = 6L, max_len = 30L)
  expect_true("AAAVVVKAEPTIDER" %in% dig1$peptide)

  expect_equal(nrow(digest_proteome_fasta(character(0))), 0L)
})

test_that("classify_targeted_proteotypicity checks intra-sequence and FASTA specificity with I=L", {
  intra <- classify_targeted_proteotypicity(
    c("LPEIVAR", "PEPTIDER", "LPELVAR"),
    digest_df = NULL,
    equate_il = TRUE
  )
  expect_equal(
    intra$proteotypicity,
    c("Repeated in sequence", "Unique (in sequence)", "Repeated in sequence")
  )

  intra_strict <- classify_targeted_proteotypicity(
    c("LPEIVAR", "LPELVAR"),
    digest_df = NULL,
    equate_il = FALSE
  )
  expect_equal(
    intra_strict$proteotypicity,
    c("Unique (in sequence)", "Unique (in sequence)")
  )

  db <- data.frame(
    protein = c("P02647", "P02647", "P99999"),
    peptide = c("THLAPYSDELR", "LPEIVAR", "LPELVAR"),
    stringsAsFactors = FALSE
  )
  cls <- classify_targeted_proteotypicity(
    c("THLAPYSDELR", "LPEIVAR", "ABSENTPEPK"),
    digest_df = db,
    equate_il = TRUE
  )
  expect_equal(cls$proteotypicity, c("Proteotypic", "Shared", "Not in FASTA"))
  expect_equal(cls$n_proteins, c(1L, 2L, 0L))
  expect_match(cls$mapped_proteins[2], "P02647")
  expect_match(cls$mapped_proteins[2], "P99999")
})

test_that("select_targeted_transitions prioritizes proline-enhanced y-ions above mz_2", {
  # THLAPYSDELR: 11 aa, [M+2H]2+ ~ 651.83, internal Pro at pos 5 -> y7 starts with P
  ions <- select_targeted_transitions("THLAPYSDELR", max_transitions = 4L)
  rec <- ions[ions$recommended, ]
  expect_equal(nrow(rec), 4L)
  expect_true(all(rec$type == "y" & rec$number >= 3L))
  expect_true(all(rec$mz > attr(ions, "mz_2")))
  # y7 ("PYSDELR") starts with Proline and should be ranked #1
  expect_equal(rec$ion[rec$transition_rank == 1L], "y7")

  skip_if_not_installed("ggplot2")
  expect_no_error(ggplot2::ggplot_build(plot_targeted_spectrum(ions)))
})

test_that("evaluate_targeted_candidates applies PMC4830481 rules and ranks tiers", {
  # Construct a multi-peptide protein covering Tier 1, Tier 2, and Tier 3 rules:
  #   1. MK                         (too short, protein N-term) -> Avoid
  #   2. THLAPYSDELR                (11 aa, clean internal tryptic) -> Recommended
  #   3. AVALCDEFGHK                (11 aa, internal alkylated Cys) -> Conditional
  #   4. QGAVALDEFGR                (11 aa, N-term Q + QG deamidation) -> Avoid
  #   5. AVALMDEFGHK                (11 aa, internal Met) -> Conditional
  #   6. AVALDPFGHIK                (11 aa, DP acid cleavage + ragged C-end) -> Avoid
  #   7. KRAVALDEFGHK               (dibasic KR ragged N-end) -> Avoid
  #   8. AVALXDEFGHK                (non-canonical X) -> Avoid
  prot <- paste0(
    "MK",
    "THLAPYSDELR",
    "AVALCDEFGHK",
    "QGAVALDEFGR",
    "AVALMDEFGHK",
    "AVALDPFGHIK",
    "KR",
    "AVALDEFGHK",
    "AVALXDEFGHK"
  )
  dig <- run_seq_digest(
    prot,
    "trypsin",
    list(max_missed = 0L, min_len = 8L, max_len = 22L, carbamidomethyl = TRUE)
  )
  cands <- evaluate_targeted_candidates(dig)
  by_seq <- split(cands, cands$sequence)

  expect_equal(by_seq[["THLAPYSDELR"]]$tier, "Recommended")
  expect_equal(by_seq[["THLAPYSDELR"]]$rank, 1L)

  expect_equal(by_seq[["AVALCDEFGHK"]]$tier, "Conditional")
  expect_match(by_seq[["AVALCDEFGHK"]]$flags, "Cys")

  expect_equal(by_seq[["AVALMDEFGHK"]]$tier, "Conditional")
  expect_match(by_seq[["AVALMDEFGHK"]]$flags, "Met")

  expect_equal(by_seq[["QGAVALDEFGR"]]$tier, "Avoid")
  expect_match(by_seq[["QGAVALDEFGR"]]$flags, "pyroglutamate")

  expect_equal(by_seq[["AVALDPFGHIK"]]$tier, "Avoid")
  expect_match(by_seq[["AVALDPFGHIK"]]$flags, "DP motif")

  expect_equal(by_seq[["AVALDEFGHK"]]$tier, "Avoid")
  expect_match(by_seq[["AVALDEFGHK"]]$flags, "Ragged N-end")

  expect_equal(by_seq[["AVALXDEFGHK"]]$tier, "Avoid")
  expect_match(by_seq[["AVALXDEFGHK"]]$flags, "Non-canonical")

  # Skyline transition export includes Recommended & Conditional candidates
  tr <- build_targeted_transition_list(
    cands,
    protein_name = "TEST_PROT",
    carbamidomethyl = TRUE
  )
  expect_true(all(tr$Tier %in% c("Recommended", "Conditional")))
  expect_true("THLAPYSDELR" %in% tr$PeptideSequence)
  expect_true(any(grepl("C\\[\\+57\\.0215\\]", tr$ModifiedSequence)))
})

test_that("TargetDesign_server sanitizes sequence, warns on B/Z/X/U/O/*, and checks FASTA proteotypicity", {
  skip_if_not_installed("shiny")
  skip_if_not_installed("plotly")
  skip_if_not_installed("DT")
  suppressPackageStartupMessages(library(shiny))
  source(
    file.path(fa_app_dir, "modules", "mod_TargetDesign.r"),
    local = environment()
  )

  tmp_fa <- tempfile(fileext = ".fasta")
  on.exit(unlink(tmp_fa), add = TRUE)
  writeLines(
    c(
      ">sp|P02647|APOA1_HUMAN",
      "MKTHLAPYSDELRSHADEDPEPTIDEK",
      ">sp|P02652|APOA2_HUMAN",
      "MKSHADEDPEPTIDEK"
    ),
    tmp_fa
  )

  shiny::testServer(TargetDesign_server, {
    session$setInputs(
      sequence = ">test\nmk thlapy sdelr 123 shadedpeptidek*",
      enzyme = "trypsin",
      max_missed = 0,
      opt_min_len = 8,
      opt_max_len = 22,
      mz_min = 350,
      mz_max = 1250,
      min_transitions = 3,
      max_transitions = 5,
      carbamidomethyl = TRUE,
      allow_alkylated_cys = TRUE,
      penalize_met = TRUE,
      penalize_trp = TRUE,
      oxidation = FALSE,
      equate_il = TRUE,
      tier_filter = "all",
      fragment_charge = "1"
    )
    info_html <- output$seq_info$html
    expect_match(info_html, "Length: 28 aa", fixed = TRUE)
    expect_match(info_html, "Non-canonical residues detected (*)", fixed = TRUE)

    # Upload background proteome FASTA and evaluate
    session$setInputs(
      proteome_fasta = data.frame(
        name = "bg.fasta",
        size = file.info(tmp_fa)$size,
        type = "text/plain",
        datapath = tmp_fa,
        stringsAsFactors = FALSE
      ),
      evaluate = 1L
    )
    res <- design_result()
    expect_true(res$has_fasta)
    expect_equal(res$n_fasta_proteins, 2L)
    by_seq <- split(res$candidates, res$candidates$sequence)
    expect_equal(by_seq[["THLAPYSDELR"]]$proteotypicity, "Proteotypic")
    expect_equal(by_seq[["THLAPYSDELR"]]$tier, "Recommended")
    expect_equal(by_seq[["SHADEDPEPTIDEK"]]$proteotypicity, "Shared")
    expect_equal(by_seq[["SHADEDPEPTIDEK"]]$tier, "Avoid")

    # No chemical noise badge for 1+ fragments on active 2+ precursor
    banner_1p <- output$selected_peptide_banner$html
    expect_false(grepl("Chemical Noise Badge", banner_1p, fixed = TRUE))

    # Explicit chemical noise badge appears when inspecting 2+ fragments on 2+ precursor
    session$setInputs(fragment_charge = "2", include_heavy_sis = TRUE)
    banner_2p <- output$selected_peptide_banner$html
    expect_match(
      banner_2p,
      "Chemical Noise Badge (2+ fragments on 2+ precursor)",
      fixed = TRUE
    )
    expect_match(banner_2p, "elevated chemical noise", fixed = TRUE)
    expect_match(banner_2p, "Heavy SIS [M+2H]2+", fixed = TRUE)

    dl_path <- output$download_transitions
    expect_true(file.exists(dl_path))
    dl_df <- utils::read.delim(dl_path, stringsAsFactors = FALSE)
    expect_setequal(unique(dl_df$IsotopeLabelType), c("light", "heavy"))
  })
})

test_that("active 3+ precursor filters y3+ against mz_3, ranks proline-effect + m/z, and warns on 2+-on-2+", {
  # 22-aa tryptic peptide with [M+2H]2+ > 1250 m/z and [M+3H]3+ inside [350, 1250],
  # plus internal Pro at position 14 -> y9 ("PQFLVSDLR") starts with P
  pep_3p <- "SYFEFQELYTALGPQFLVSDLR"
  ions_3p <- select_targeted_transitions(
    pep_3p,
    charge = NULL,
    precursor_charge = 3L,
    max_transitions = 5L
  )
  expect_equal(attr(ions_3p, "active_precursor_charge"), 3L)
  expect_gt(attr(ions_3p, "mz_2"), 1250)
  expect_lt(attr(ions_3p, "mz_3"), 1250)
  expect_null(attr(ions_3p, "warning"))

  rec_3p <- ions_3p[ions_3p$recommended, ]
  expect_equal(nrow(rec_3p), 5L)
  expect_true(all(rec_3p$type == "y" & rec_3p$number >= 3L))
  expect_true(all(rec_3p$mz > attr(ions_3p, "mz_3") & rec_3p$mz <= 1500))
  expect_equal(anyDuplicated(rec_3p$number), 0L)
  # Proline-enhanced y9 ("PQFLVSDLR") sits above mz_3 (~1074.59 > ~875.78) and ranks #1
  expect_equal(rec_3p$ion[rec_3p$transition_rank == 1L], "y9")

  # End-to-end candidate evaluation retains 3+ peptide as Recommended without false <mz_2 penalty
  dig_3p <- run_seq_digest(
    paste0("MK", pep_3p),
    "trypsin",
    list(max_missed = 0L, min_len = 8L, max_len = 25L, mz_min = 350, mz_max = 1250)
  )
  cands_3p <- evaluate_targeted_candidates(dig_3p)
  row_3p <- cands_3p[cands_3p$sequence == pep_3p, ]
  expect_equal(row_3p$active_precursor_charge, 3L)
  expect_gte(row_3p$n_y_above_precursor, 5L)
  expect_equal(row_3p$tier, "Recommended")

  # Inspecting 2+ fragments on a 2+ precursor attaches explicit chemical-noise warning
  ions_2on2 <- select_targeted_transitions(
    "THLAPYSDELR",
    charge = 2L,
    precursor_charge = 2L
  )
  expect_type(attr(ions_2on2, "warning"), "character")
  expect_match(attr(ions_2on2, "warning"), "elevated chemical noise", fixed = TRUE)
  expect_false(any(ions_2on2$above_precursor))
})

test_that("build_targeted_transition_list exports paired Light and Heavy SIS (+8.014199 K / +10.008269 R)", {
  prot <- paste0(
    "MK",
    "THLAPYSDELR",            # 2+ Arg peptide
    "AVALCDEFGHK",            # 2+ Lys peptide (alkylated Cys)
    "SYFEFQELYTALGPQFLVSDLR"  # 3+ Arg peptide
  )
  dig <- run_seq_digest(
    prot,
    "trypsin",
    list(
      max_missed = 0L,
      min_len = 8L,
      max_len = 25L,
      mz_min = 350,
      mz_max = 1250,
      carbamidomethyl = TRUE
    )
  )
  cands <- evaluate_targeted_candidates(dig)

  tr_light <- build_targeted_transition_list(
    cands,
    protein_name = "SIS_TEST",
    carbamidomethyl = TRUE,
    include_heavy_sis = FALSE
  )
  expect_equal(unique(tr_light$IsotopeLabelType), "light")

  tr_sis <- build_targeted_transition_list(
    cands,
    protein_name = "SIS_TEST",
    carbamidomethyl = TRUE,
    include_heavy_sis = TRUE
  )
  expect_setequal(unique(tr_sis$IsotopeLabelType), c("light", "heavy"))

  # Verify Lys (+8.014199 Da) 2+ precursor and 1+ y-ion shifts
  lys_l <- tr_sis[tr_sis$PeptideSequence == "AVALCDEFGHK" & tr_sis$IsotopeLabelType == "light", ]
  lys_h <- tr_sis[tr_sis$PeptideSequence == "AVALCDEFGHK" & tr_sis$IsotopeLabelType == "heavy", ]
  expect_equal(nrow(lys_l), nrow(lys_h))
  expect_equal(unique(lys_h$ModifiedSequence), "AVALC[+57.0215]DEFGHK[+8.0142]")
  expect_equal(lys_h$PrecursorMz - lys_l$PrecursorMz, rep(8.014199 / 2, nrow(lys_l)), tolerance = 2e-4)
  expect_equal(
    lys_h$ProductMz - lys_l$ProductMz,
    8.014199 / lys_l$ProductCharge,
    tolerance = 2e-4
  )

  # Verify Arg (+10.008269 Da) 2+ precursor and 3+ precursor shifts
  arg2_l <- tr_sis[tr_sis$PeptideSequence == "THLAPYSDELR" & tr_sis$IsotopeLabelType == "light", ]
  arg2_h <- tr_sis[tr_sis$PeptideSequence == "THLAPYSDELR" & tr_sis$IsotopeLabelType == "heavy", ]
  expect_equal(unique(arg2_h$ModifiedSequence), "THLAPYSDELR[+10.0083]")
  expect_equal(arg2_h$PrecursorMz - arg2_l$PrecursorMz, rep(10.008269 / 2, nrow(arg2_l)), tolerance = 2e-4)

  arg3_l <- tr_sis[tr_sis$PeptideSequence == "SYFEFQELYTALGPQFLVSDLR" & tr_sis$IsotopeLabelType == "light", ]
  arg3_h <- tr_sis[tr_sis$PeptideSequence == "SYFEFQELYTALGPQFLVSDLR" & tr_sis$IsotopeLabelType == "heavy", ]
  expect_true(all(arg3_l$PrecursorCharge == 3L))
  expect_equal(arg3_h$PrecursorMz - arg3_l$PrecursorMz, rep(10.008269 / 3, nrow(arg3_l)), tolerance = 2e-4)
  expect_equal(
    arg3_h$ProductMz - arg3_l$ProductMz,
    10.008269 / arg3_l$ProductCharge,
    tolerance = 2e-4
  )
})
