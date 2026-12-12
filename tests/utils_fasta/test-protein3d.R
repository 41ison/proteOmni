# Unit and integration tests for 3D protein structure parsing, coordinate
# mapping, NGL selection/color scheme generation, fast I/L-equivalent proteome
# alignment, and the Protein3D Shiny submodule.

make_pdb_atom_line <- function(
  serial,
  atom = "CA",
  alt = " ",
  res3 = "ALA",
  chain = "A",
  resno = 1L,
  ins = " ",
  x = 0,
  y = 0,
  z = 0,
  occ = 1.0,
  bfac = 92.5,
  record = "ATOM  "
) {
  sprintf(
    "%-6s%5d %-4s%1s%3s %1s%4d%1s   %8.3f%8.3f%8.3f%6.2f%6.2f",
    record, serial, atom, alt, res3, chain, resno, ins, x, y, z, occ, bfac
  )
}

test_that("peptide_starts and protein_coverage support I/L equivalence", {
  # Exact mode rejects I/L swap; il_equivalent mode matches both occurrences
  expect_identical(peptide_starts("PEPTLDE", "MKPEPTIDEKPEPTLDE"), 11L)
  expect_equal(
    peptide_starts("PEPTLDE", "MKPEPTIDEKPEPTLDE", il_equivalent = TRUE),
    c(3L, 11L)
  )

  cov_exact <- protein_coverage("MKAIIKPEPTIDER", c("ALLK", "PEPTLDER"), il_equivalent = FALSE)
  expect_equal(sum(cov_exact$mask), 0L)
  expect_equal(cov_exact$n_unmapped, 2L)

  cov_il <- protein_coverage(
    "MKAIIKPEPTIDER",
    c("ALLK", "PEPTLDER"),
    counts = c(2, 3),
    il_equivalent = TRUE
  )
  expect_equal(cov_il$n_unmapped, 0L)
  expect_equal(cov_il$depth, c(0, 0, 2, 2, 2, 2, 3, 3, 3, 3, 3, 3, 3, 3))
  expect_true(all(cov_il$mask[3:14]))
})

test_that("align_peptides_to_proteome finds tryptic, semi-tryptic, and I/L-swapped peptides", {
  proteome <- c(
    "sp|P04075|ALDOA_HUMAN" = "MPYQYPALTPEQKKELSDIAHRIVAPGKGILAADESTGSIAK",
    "sp|P02769|ALBU_BOVIN" = "MKWVTFISLLLLFSSAYSRGVFRRDTHKSEIAHRFKDLGEEHFK",
    "sp|Q99999|DUP_HUMAN" = "MKKKELSDIAHRIVAPGKKKK"
  )
  idx <- build_proteome_index(proteome, il_equivalent = TRUE)

  queries <- c(
    "MPYQYPALTPEQK",          # Exact N-terminal tryptic on P04075
    "GLLAADESTGSLAK",         # All I -> L Casanovo style on P04075 ("GILAADESTGSIAK")
    "WVTFISLLLLFSS",          # Non-tryptic internal de novo read on P02769
    "ELSDLAHR",               # Shared between P04075 and Q99999 (with I -> L)
    "YPALTPEQKKWVTF",         # Cross-boundary chimera (must NOT match across '|')
    "ZZZZZZZ",                # Non-standard AA -> Unmapped
    "MKWV"                    # Shorter than default min_len = 5 -> Unmapped
  )

  res <- align_peptides_to_proteome(queries, idx, il_equivalent = TRUE, min_len = 5L)
  expect_equal(nrow(res), length(queries))
  expect_equal(res$peptide, queries)

  expect_equal(res$classification[1], "Proteotypic")
  expect_equal(res$mapped_proteins[1], "P04075")

  expect_equal(res$classification[2], "Proteotypic")
  expect_equal(res$mapped_proteins[2], "P04075")

  expect_equal(res$classification[3], "Proteotypic")
  expect_equal(res$mapped_proteins[3], "P02769")

  expect_equal(res$classification[4], "Shared")
  expect_equal(res$n_proteins[4], 2L)
  expect_setequal(strsplit(res$mapped_proteins[4], ";")[[1]], c("P04075", "Q99999"))

  expect_equal(res$classification[5], "Unmapped")
  expect_true(is.na(res$mapped_proteins[5]))
  expect_equal(res$classification[6], "Unmapped")
  expect_equal(res$classification[7], "Unmapped")

  # When il_equivalent = FALSE, I->L swapped peptides do not match
  res_strict <- align_peptides_to_proteome(queries, proteome, il_equivalent = FALSE)
  expect_equal(res_strict$classification[1], "Proteotypic")
  expect_equal(res_strict$classification[2], "Unmapped")
  expect_equal(res_strict$classification[4], "Unmapped")
})

test_that("extract_uniprot_accession and resolve_uniprot_accession handle engine formats", {
  expect_equal(extract_uniprot_accession("sp|P04075|ALDOA_HUMAN"), "P04075")
  expect_equal(extract_uniprot_accession("contam_sp|P02769|ALBU_BOVIN"), "P02769")
  expect_equal(extract_uniprot_accession("tr|A0A024RBG1|X_HUMAN;sp|P04075|ALDOA_HUMAN"), "A0A024RBG1")
  expect_equal(extract_uniprot_accession("P05067-2"), "P05067-2")
  expect_true(is.na(extract_uniprot_accession("ALDOA_HUMAN")))
  expect_true(is.na(extract_uniprot_accession("trypsin_pig")))

  # Resolve via module lookup (e.g. FragPipe entry_name -> protein_id)
  lkp <- c(ALDOA_HUMAN = "P04075", ENOA_HUMAN = "P06733")
  expect_equal(
    resolve_uniprot_accession("ALDOA_HUMAN", id_lookup = lkp, allow_remote = FALSE),
    "P04075"
  )

  # Resolve via FASTA headers
  hdrs <- c(
    "sp|P04075|ALDOA_HUMAN Fructose-bisphosphate aldolase A",
    "sp|P02769|ALBU_BOVIN Albumin"
  )
  expect_equal(
    resolve_uniprot_accession("ALBU_BOVIN", fasta_headers = hdrs, allow_remote = FALSE),
    "P02769"
  )
})

test_that("protein_ids_contain_any and extract_selectable_proteins rank and match tokens", {
  ids <- c(
    "sp|P04075|ALDOA_HUMAN;sp|P09972|ALDOC_HUMAN",
    "sp|P04075|ALDOA_HUMAN",
    "contam_sp|P02769|ALBU_BOVIN",
    NA_character_
  )
  peps <- c("PEP1", "PEP2", "PEP3", "PEP4")

  expect_equal(
    protein_ids_contain_any(ids, c("P09972", "P02769")),
    c(TRUE, FALSE, TRUE, FALSE)
  )

  choices <- extract_selectable_proteins(ids, peps)
  expect_equal(unname(choices[1]), "P04075")
  expect_match(names(choices)[1], "^P04075 \\(2 peptides\\)$")
  expect_true(all(c("P09972", "P02769") %in% unname(choices)))
})

test_that("parse_pdb_residues and parse_cif_residues extract backbone CA chains, gaps, and B-factors", {
  # PDB with standard ATOM, MSE HETATM, altLoc B (ignored), and NMR model 2 (ignored)
  aa3 <- c("MET", "MSE", "ALA", "LYS", "GLY", "ILE", "LEU", "ARG")
  pdb_lines <- c(
    "MODEL        1",
    vapply(seq_along(aa3), function(i) {
      rec <- if (aa3[i] == "MSE") "HETATM" else "ATOM  "
      make_pdb_atom_line(i, "CA", " ", aa3[i], "A", i, bfac = 95 - i, record = rec)
    }, character(1)),
    make_pdb_atom_line(99, "CA", "B", "VAL", "A", 3L, bfac = 10),
    make_pdb_atom_line(100, "CB", " ", "ALA", "A", 3L, bfac = 90),
    "ENDMDL",
    "MODEL        2",
    make_pdb_atom_line(101, "CA", " ", "TRP", "A", 1L, bfac = 50),
    "ENDMDL"
  )
  pdb_df <- parse_pdb_residues(pdb_lines)
  expect_equal(nrow(pdb_df), 8L)
  expect_equal(paste0(pdb_df$aa, collapse = ""), "MMAKGILR")
  expect_equal(pdb_df$resno, 1:8)
  expect_equal(pdb_df$bfactor[1], 94)

  # mmCIF with 2 chains (A and B) and an author residue gap (10..13, then 20..23)
  cif_lines <- c(
    "data_TEST",
    "loop_",
    "_atom_site.group_PDB",
    "_atom_site.label_atom_id",
    "_atom_site.label_alt_id",
    "_atom_site.label_comp_id",
    "_atom_site.auth_asym_id",
    "_atom_site.auth_seq_id",
    "_atom_site.B_iso_or_equiv",
    "_atom_site.pdbx_PDB_model_num",
    "ATOM CA . ALA A 10 88.5 1",
    "ATOM CA . LYS A 11 89.0 1",
    "ATOM CA . PRO A 12 91.0 1",
    "ATOM CA . GLU A 13 92.0 1",
    "ATOM CA . GLY A 20 60.0 1",
    "ATOM CA . ILE A 21 62.0 1",
    "ATOM CA . LEU A 22 64.0 1",
    "ATOM CA . ARG A 23 66.0 1",
    "ATOM CA . ALA B 10 85.0 1",
    "ATOM CA . LYS B 11 86.0 1",
    "ATOM CA . PRO B 12 87.0 1",
    "ATOM CA . GLU B 13 88.0 1",
    "#"
  )
  cif_file <- withr::local_tempfile(lines = cif_lines, fileext = ".cif")
  st <- load_local_structure(cif_file, "homodimer.cif")
  expect_equal(st$format, "cif")
  expect_equal(nrow(st$residues), 12L)
  expect_equal(unique(st$residues$chain), c("A", "B"))

  # Gap check: "PEGI" spans residue 12-13 ("PE") and 20-21 ("GI") across the missing loop 14..19,
  # so without a loop-bridging ref_seq it MUST NOT match across the coordinate break!
  peps_df <- data.frame(
    peptide = c("AKPE", "GILR", "PEGI"),
    classification = c("Proteotypic", "Shared", "Proteotypic"),
    count = c(3, 1, 1),
    stringsAsFactors = FALSE
  )
  cm <- map_peptides_to_structure(st, peps_df, ref_seq = NULL, il_equivalent = FALSE)
  expect_equal(cm$n_peptides_mapped, 2L) # AKPE (on A & B) and GILR (on A); PEGI rejected!
  expect_equal(cm$n_proteotypic_mapped, 1L)
  expect_equal(cm$n_shared_mapped, 1L)
  expect_equal(cm$n_residues_covered, 12L)
  expect_true(grepl("10-13", cm$sele_proteotypic))
  expect_equal(cm$sele_shared_only, "20-23:A")
})

test_that("build_ngl_color_spec generates disjoint 2-color and 4-band pLDDT schemes", {
  res_df <- data.frame(
    chain = rep("A", 12),
    resno = 1:12,
    aa = strsplit("ACDEFGWWYIKL", "")[[1]],
    bfactor = c(95, 92, 85, 75, 65, 55, 42, 38, 91, 94, 96, 93),
    stringsAsFactors = FALSE
  )
  st <- list(
    source = "alphafold",
    id = "AF-TEST",
    sequence = "ACDEFGWWYIKL",
    residues = res_df
  )
  peps <- data.frame(
    peptide = c("ACDE", "DEFG", "YIKL"),
    classification = c("Proteotypic", "Shared", "Shared"),
    count = c(2, 1, 1),
    stringsAsFactors = FALSE
  )
  cm <- map_peptides_to_structure(st, peps)
  # Residues 1-4 are Proteotypic (3-4 overlap Shared, Proteotypic takes precedence);
  # Residues 5-6 and 9-12 are Shared-only; Residues 7-8 ("WW") are uncovered.
  expect_equal(cm$sele_proteotypic, "1-4:A")
  expect_equal(cm$sele_shared_only, "(5-6 or 9-12) and :A")

  spec_single <- build_ngl_color_spec(
    res_df, cm, base_scheme = "plddt", show_coverage = TRUE,
    split_proteotypic = FALSE, cov_color = "#e63946", is_alphafold = TRUE
  )
  expect_equal(spec_single$mode, "selection_scheme")
  expect_equal(spec_single$base_color[[1]], c("#e63946", "(1-6 or 9-12) and :A"))

  spec_split <- build_ngl_color_spec(
    res_df, cm, base_scheme = "plddt", show_coverage = TRUE,
    split_proteotypic = TRUE, cov_color = "#e63946", shared_color = "#f4a261",
    is_alphafold = TRUE
  )
  expect_equal(spec_split$base_color[[1]], c("#e63946", "1-4:A"))
  expect_equal(spec_split$base_color[[2]], c("#f4a261", "(5-6 or 9-12) and :A"))

  spec_chain <- build_ngl_color_spec(
    res_df, cm, base_scheme = "chainname", show_coverage = TRUE,
    split_proteotypic = TRUE, cov_color = "#e63946", shared_color = "#f4a261",
    is_alphafold = FALSE
  )
  expect_equal(spec_chain$mode, "builtin_plus_overlay")
  expect_equal(spec_chain$base_color, "chainname")
  expect_equal(length(spec_chain$overlays), 2L)
})

test_that("Protein3D_server loads local structure and toggles coverage/de-novo via testServer", {
  suppressPackageStartupMessages({
    library(shiny)
    library(shinydashboard)
    library(NGLVieweR)
  })

  aa3 <- c("MET", "LYS", "ALA", "ILE", "ILE", "LYS", "PRO", "GLU", "PRO", "THR", "ARG")
  pdb_lines <- vapply(seq_along(aa3), function(i) {
    make_pdb_atom_line(i, "CA", " ", aa3[i], "A", i, bfac = 90)
  }, character(1))
  pdb_path <- withr::local_tempfile(lines = pdb_lines, fileext = ".pdb")

  # De novo records with Casanovo-style L-for-I peptides
  rec_df <- data.frame(
    protein_ids = c("P1", "P1"),
    peptide = c("MKALLK", "PEPTR"),
    classification = c("Proteotypic", "Shared"),
    sample = c("Run1", "Run2"),
    count = c(4, 2),
    stringsAsFactors = FALSE
  )

  shiny::testServer(
    Protein3D_server,
    args = list(
      records_r = reactive(rec_df),
      de_novo = TRUE,
      embedded = FALSE
    ),
    {
      session$setInputs(
        structure_source = "upload",
        structure_file = data.frame(
          name = "test_model.pdb",
          size = file.info(pdb_path)$size,
          type = "chemical/x-pdb",
          datapath = pdb_path,
          stringsAsFactors = FALSE
        ),
        sample_filter = "__all__",
        show_coverage = TRUE,
        split_proteotypic = TRUE,
        cov_color = "#e63946",
        shared_color = "#f4a261",
        show_sidechains = FALSE,
        base_repr = "cartoon",
        base_scheme = "uniform",
        bg_mode = "light",
        spin = FALSE
      )
      session$setInputs(load_3d = 1L)

      expect_null(struct_state$error)
      expect_false(is.null(struct_state$structure))
      cm <- coverage_map()
      expect_equal(cm$n_residues_total, 11L)
      expect_equal(cm$n_residues_covered, 11L)
      expect_equal(cm$n_proteotypic_mapped, 1L)
      expect_equal(cm$n_shared_mapped, 1L)
      expect_equal(cm$sele_proteotypic, "1-6:A")
      expect_equal(cm$sele_shared_only, "7-11:A")

      # Filtering by Run1 retains only MKALLK (6 / 11 residues covered)
      session$setInputs(sample_filter = "Run1")
      cm_r1 <- coverage_map()
      expect_equal(cm_r1$n_residues_covered, 6L)
      expect_equal(cm_r1$n_peptides_mapped, 1L)
    }
  )
})

test_that("All 9 modules (7 search engines + SeqProfile + TargetDesign) parse and construct UI with 3D Protein Viewer", {
  suppressPackageStartupMessages({
    library(shiny)
    library(shinydashboard)
    library(shinyjs)
    library(NGLVieweR)
    library(colourpicker)
    library(DT)
    library(plotly)
  })

  mod_env <- new.env(parent = globalenv())
  mod_env$OMNIVIEW_LOADED <- TRUE
  mod_env$proteOmni_LOADED <- TRUE

  mod_files <- c(
    "utils_fasta.r",
    "mod_QC4DIANN.r",
    "mod_PSManalyst.r",
    "mod_MaxQuantMSMS.r",
    "mod_Sage.r",
    "mod_EncyclopeDIA.r",
    "mod_InstaNovo.r",
    "dash_deNovo.r",
    "mod_SeqProfile.r",
    "mod_TargetDesign.r"
  )
  for (mf in mod_files) {
    source(file.path(fa_app_dir, "modules", mf), local = mod_env)
  }

  ui_builders <- list(
    diann = function() mod_env$QC4DIANN_ui("diann"),
    fragpipe = function() mod_env$PSManalyst_ui("fp"),
    maxquant = function() list(mod_env$MaxQuantMSMS_sidebar_ui("mq"), mod_env$MaxQuantMSMS_body_ui("mq")),
    sage = function() list(mod_env$Sage_sidebar_ui("sg"), mod_env$Sage_body_ui("sg")),
    encyclopedia = function() list(mod_env$EncyclopeDIA_sidebar_ui("enc"), mod_env$EncyclopeDIA_body_ui("enc")),
    instanovo = function() list(mod_env$InstaNovo_sidebar_ui("ins"), mod_env$InstaNovo_body_ui("ins")),
    casanovo = function() list(mod_env$deNovo_sidebar_ui("dnv"), mod_env$deNovo_body_ui("dnv")),
    seqprofile = function() mod_env$SeqProfile_body_ui("sp"),
    targetdesign = function() list(mod_env$TargetDesign_sidebar_ui("td"), mod_env$TargetDesign_body_ui("td"))
  )

  for (nm in names(ui_builders)) {
    html <- as.character(htmltools::renderTags(ui_builders[[nm]]())$html)
    # Every module must render an NGLVieweR output container for its prot3d viewer
    expect_true(
      grepl("prot3d-viewer", html, fixed = TRUE),
      info = paste("Missing prot3d-viewer in module:", nm)
    )
    # Every module must expose the coverage checkbox and 2-color proteotypic toggle
    expect_true(
      grepl("prot3d-show_coverage", html, fixed = TRUE),
      info = paste("Missing show_coverage checkbox in module:", nm)
    )
    expect_true(
      grepl("prot3d-split_proteotypic", html, fixed = TRUE),
      info = paste("Missing split_proteotypic checkbox in module:", nm)
    )
  }

  # Verify DIA-NN and FragPipe retained their 1D sequence coverage UI alongside 3D
  diann_html <- as.character(htmltools::renderTags(ui_builders$diann())$html)
  expect_true(grepl("diann-protein_coverage_plot_ui", diann_html, fixed = TRUE))

  fp_html <- as.character(htmltools::renderTags(ui_builders$fragpipe())$html)
  expect_true(grepl("fp-protein_coverage_plot_ui", fp_html, fixed = TRUE))

  # Verify Casanovo now renders the FASTA upload sidebar
  dnv_html <- as.character(htmltools::renderTags(ui_builders$casanovo())$html)
  expect_true(grepl("dnv-fasta-fasta_file", dnv_html, fixed = TRUE))

  # Verify top-level proteOmni.r parses cleanly without syntax errors
  expect_error(parse(file = file.path(fa_app_dir, "proteOmni.r")), NA)
})

test_that("extract_sequence_box_protein_id and 3D reactives work in SeqProfile and TargetDesign", {
  expect_equal(
    extract_sequence_box_protein_id(">sp|P02647|APOA1_HUMAN Apolipoprotein A-I\nMKAAVLTL", ""),
    "P02647"
  )
  expect_equal(
    extract_sequence_box_protein_id(">custom_construct description\nMKAAVLTL", ""),
    "custom_construct"
  )
  expect_equal(
    extract_sequence_box_protein_id("MKAAVLTLAVLFLTGSQAR", "Q07730"),
    "Q07730"
  )
  expect_equal(
    extract_sequence_box_protein_id("MKAAVLTLAVLFLTGSQAR", ""),
    ""
  )

  suppressPackageStartupMessages({
    library(shiny)
    library(shinydashboard)
    library(NGLVieweR)
    library(DT)
    library(plotly)
  })
  source(file.path(fa_app_dir, "modules", "mod_SeqProfile.r"), local = environment())
  source(file.path(fa_app_dir, "modules", "mod_TargetDesign.r"), local = environment())

  # 1. SeqProfile_server 3D reactive records (auto-digests in-range peptides)
  shiny::testServer(SeqProfile_server, {
    session$setInputs(
      sequence = SEQPROFILE_EXAMPLE,
      accession = "",
      enzyme = "trypsin",
      max_missed = 0,
      min_len = 6,
      max_len = 30,
      mz_filter = TRUE,
      mz_min = 350,
      mz_max = 1500,
      carbamidomethyl = FALSE,
      oxidation = FALSE
    )
    expect_equal(seqprofile_active_id(), "Q07730")
    rec <- seqprofile_3d_records()
    expect_true(is.data.frame(rec) && nrow(rec) > 0L)
    expect_true(all(rec$protein_ids == "Q07730"))
    expect_true(all(rec$classification %in% c("Proteotypic", "Shared")))
  })

  # 2. TargetDesign_server 3D reactive records (proteotypic vs shared across FASTA)
  tmp_fa <- withr::local_tempfile(
    lines = c(
      ">sp|P02647|APOA1_HUMAN",
      "MKTHLAPYSDELRSHADEDPEPTIDEK",
      ">sp|P02652|APOA2_HUMAN",
      "MKSHADEDPEPTIDEK"
    ),
    fileext = ".fasta"
  )

  shiny::testServer(TargetDesign_server, {
    session$setInputs(
      sequence = ">sp|P02647|APOA1_HUMAN\nMKTHLAPYSDELRSHADEDPEPTIDEK",
      accession = "",
      proteome_fasta = data.frame(
        name = "bg.fasta",
        size = file.info(tmp_fa)$size,
        type = "text/plain",
        datapath = tmp_fa,
        stringsAsFactors = FALSE
      ),
      equate_il = TRUE,
      enzyme = "trypsin",
      max_missed = 0,
      opt_min_len = 8,
      opt_max_len = 22,
      mz_min = 350,
      mz_max = 1500,
      min_transitions = 2,
      max_transitions = 5,
      carbamidomethyl = TRUE,
      allow_alkylated_cys = TRUE,
      penalize_met = TRUE,
      penalize_trp = TRUE,
      oxidation = FALSE,
      tier_filter = "all",
      evaluate = 1L,
      evaluate_inline = 0L
    )

    expect_equal(td_active_id(), "P02647")
    rec <- td_3d_records()
    expect_true(is.data.frame(rec) && nrow(rec) >= 2L)
    # THLAPYSDELR is unique to P02647; SHADEDPEPTIDEK is shared with P02652
    expect_equal(rec$classification[rec$peptide == "THLAPYSDELR"], "Proteotypic")
    expect_equal(rec$classification[rec$peptide == "SHADEDPEPTIDEK"], "Shared")

    # Switching tier_filter to "recommended" excludes the Shared (Avoid) peptide
    session$setInputs(tier_filter = "recommended")
    rec_t1 <- td_3d_records()
    expect_false("SHADEDPEPTIDEK" %in% rec_t1$peptide)
    expect_true("THLAPYSDELR" %in% rec_t1$peptide)
  })
})
