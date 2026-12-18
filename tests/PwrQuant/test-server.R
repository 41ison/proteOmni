# Exercises the real ingestion reactives of PwrQuant_server() via
# shiny::testServer, so the fixture reader in helper-pwrquant.R cannot drift
# from the app's own parsing. Packages are attached only for this file
# (withr::local_package detaches them afterwards).

server_pkgs <- c(
  "shiny",
  "shinyjs",
  "shinydashboard",
  "tidyverse",
  "DT",
  "data.table"
)

# The upload also renders the QC plots, which emit ggplot warnings about the
# 976 all-NA proteins. They are expected and not what these tests check, so
# each testServer() call is wrapped in suppressWarnings(). (A wrapper function
# would break testServer's quoting of its expression.)

local_server_packages <- function(env = parent.frame()) {
  for (p in server_pkgs) {
    skip_if_not_installed(p)
  }
  for (p in server_pkgs) {
    suppressPackageStartupMessages(withr::local_package(p, .local_envir = env))
  }
}

fixture_upload <- data.frame(
  name = basename(pq_fixture_path),
  size = file.size(pq_fixture_path),
  type = "text/tab-separated-values",
  datapath = pq_fixture_path
)

test_that("uploading mtx_maxLFQ.tsv yields the expected raw and log2 matrices", {
  local_server_packages()
  suppressWarnings(shiny::testServer(PwrQuant_server, {
    session$setInputs(matrix_file = fixture_upload, already_log2 = FALSE)
    expect_equal(raw_matrix_full(), pq_raw)
    expect_equal(raw_matrix(), pq_raw)
    expect_equal(log2_input(), pq_log2)
  }))
})

test_that("already_log2 = TRUE bypasses the transform", {
  local_server_packages()
  suppressWarnings(shiny::testServer(PwrQuant_server, {
    session$setInputs(matrix_file = fixture_upload, already_log2 = TRUE)
    expect_equal(log2_input(), pq_raw)
  }))
})

test_that("limma runs end to end with free-form condition and display names", {
  local_server_packages()
  conds <- c(m0 = "WT (ctrl)", m1 = "KO-1", m2 = "a.*b|c+")
  suppressWarnings(shiny::testServer(PwrQuant_server, {
    session$setInputs(matrix_file = fixture_upload, already_log2 = FALSE)
    meta <- metadata_base()
    meta$Condition <- unname(conds[sub("_r[0-9]+$", "", meta$Sample)])
    meta$Display_Name <- paste0(meta$Condition, " [", seq_len(nrow(meta)), "]")
    meta_all(meta)

    contrasts <- c("KO-1 vs WT (ctrl)", "a.*b|c+ vs KO-1")
    session$setInputs(
      contrast_pairs = contrasts,
      limma_method = "robust",
      imputation_method = "minprob",
      norm_method = "none",
      trend_param = "TRUE",
      min_valid_pct = 0,
      sig_fdr = 0.05,
      sig_lfc = 0,
      run_limma = 1
    )
    res <- limma_results_ev()
    lr <- res$limma_results

    expect_equal(colnames(res$design), sort(unname(conds)))
    expect_equal(colnames(res$contrast_matrix), contrasts)
    expect_equal(unique(lr$comparison), contrasts)
    per_contrast <- lr[match(contrasts, lr$comparison), ]
    expect_equal(per_contrast$group_a, c("KO-1", "a.*b|c+"))
    expect_equal(per_contrast$group_b, c("WT (ctrl)", "KO-1"))

    # Imputation-driven = a group of the contrast is entirely missing.
    log2_mat <- res$log2_mat
    all_na <- function(cond) {
      cols <- meta$Sample[meta$Condition == cond]
      rowSums(!is.na(log2_mat[, cols, drop = FALSE])) == 0
    }
    first <- lr[lr$comparison == contrasts[1], ]
    expected <- (all_na("KO-1") | all_na("WT (ctrl)"))[first$Protein]
    expect_equal(first$imputation_driven, unname(expected))
    expect_true(any(first$imputation_driven))
    expect_false(anyNA(lr$imputation_driven))

    expect_equal(unname(get_display_names()), meta$Display_Name)
  }))
})

test_that("SAM runs end to end and returns its own result columns", {
  local_server_packages()
  logged <- character(0)
  withCallingHandlers(
    suppressWarnings(shiny::testServer(PwrQuant_server, {
      session$setInputs(matrix_file = fixture_upload, already_log2 = FALSE)
      meta <- metadata_base()
      meta$Condition <- sub("_r[0-9]+$", "", meta$Sample)
      meta_all(meta)

      session$setInputs(
        stat_method = "sam",
        contrast_pairs = c("m1 vs m0", "m2 vs m0"),
        sam_imputation = "none",
        sam_nperm = 200,
        sam_s0_mode = "auto",
        sam_fdr_method = "samr",
        sam_delta_mode = "fdr",
        sam_seed = 99,
        norm_method = "none",
        min_valid_pct = 60,
        sig_fdr = 0.05,
        sig_lfc = 1,
        run_limma = 1
      )
      res <- limma_results_ev()
      lr <- res$limma_results

      expect_equal(res$stat_method, "sam")
      expect_null(res$contrast_fit)
      expect_null(res$impute_method)
      expect_equal(res$sam$summary$comparison, c("m1 vs m0", "m2 vs m0"))
      expect_true(all(
        c("d", "d_expected", "q.value", "P.Value", "SE", "s0", "status") %in%
          names(lr)
      ))
      expect_false(any(
        c("t", "B", "adj.P.Val", "Sigma", "fdr_pass") %in% names(lr)
      ))
      expect_equal(lr$group_a[match("m1 vs m0", lr$comparison)], "m1")
      expect_false(any(lr$imputation_driven))

      # Significance = SAM call + the shared |log2FC| cutoff.
      sig <- lr$status != "Not significant"
      expect_true(any(sig))
      expect_true(all(lr$sam_called[sig]))
      expect_true(all(abs(lr$logFC[sig]) >= 1))
      expect_true(all(lr$q.value[sig] <= 0.05))
      expect_equal(
        as.character(lr$status[sig]),
        ifelse(lr$logFC[sig] > 0, "Increased", "Decreased")
      )

      # The results table adapts its columns to the method.
      tbl <- limma_table_data()
      expect_true(all(c("d", "q.value") %in% names(tbl)))
      expect_false(any(c("t", "adj.P.Val") %in% names(tbl)))
      expect_false(is.unsorted(tbl$q.value))

      expect_false(any(res$sam$summary$blocked)) # single batch

      # A manual delta replaces the FDR criterion.
      session$setInputs(sam_delta_mode = "manual", sam_delta = 2, run_limma = 2)
      res2 <- limma_results_ev()
      expect_equal(res2$sam$summary$delta, c(2, 2))
      expect_equal(
        res2$limma_results$sam_called,
        res2$limma_results$sam_delta >= 2
      )
    })),
    message = function(m) {
      logged <<- c(logged, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  runs <- grep("PwrQuant SAM parameters", logged, value = TRUE)
  expect_length(runs, 2)
  expect_match(
    runs[1],
    "SAM permutations used per contrast\\s+: 20 \\(complete"
  )
  expect_match(runs[2], "\\(manual\\)")
  expect_length(grep("PwrQuant limma parameters", logged), 0)
})

test_that("SAM permutes within Batch when batches cross the conditions", {
  local_server_packages()
  suppressWarnings(shiny::testServer(PwrQuant_server, {
    session$setInputs(matrix_file = fixture_upload, already_log2 = FALSE)
    meta <- metadata_base()
    meta$Condition <- sub("_r[0-9]+$", "", meta$Sample)
    meta$Batch <- ifelse(grepl("_r1$", meta$Sample), "A", "B")
    meta_all(meta)
    session$setInputs(
      stat_method = "sam",
      contrast_pairs = "m1 vs m0",
      sam_nperm = 200,
      norm_method = "none",
      min_valid_pct = 100,
      sig_fdr = 0.05,
      sig_lfc = 0,
      run_limma = 1
    )
    sm <- limma_results_ev()$sam$summary
    expect_true(sm$blocked)
    # 1 of 2 batch-A samples x 2 of 4 batch-B samples
    expect_equal(sm$n_perm, choose(2, 1) * choose(4, 2))

    session$setInputs(sam_block_batch = FALSE, run_limma = 2)
    sm <- limma_results_ev()$sam$summary
    expect_false(sm$blocked)
    expect_equal(sm$n_perm, choose(6, 3))
  }))
})

test_that("every Start limma press logs parameters and metadata assignment", {
  local_server_packages()
  logged <- character(0)
  withCallingHandlers(
    suppressWarnings(shiny::testServer(PwrQuant_server, {
      session$setInputs(matrix_file = fixture_upload, already_log2 = FALSE)
      session$setInputs(exclude_samples = "m2_r3")
      meta <- metadata_base()
      meta$Condition <- sub("_r[0-9]+$", "", meta$Sample)
      meta$Batch <- ifelse(meta$Condition == "m0", "A", "B")
      meta_all(meta)

      # Nothing reads limma_results_ev() here: the press alone must log.
      session$setInputs(
        contrast_pairs = "m1 vs m0",
        limma_method = "ls",
        norm_method = "none",
        trend_param = "TRUE",
        min_valid_pct = 0,
        sig_fdr = 0.05,
        sig_lfc = 0,
        run_limma = 1
      )
      session$setInputs(norm_method = "quantile", run_limma = 2)

      # A press that cannot run is recorded too.
      session$setInputs(contrast_pairs = "nope vs m0", run_limma = 3)
    })),
    message = function(m) {
      logged <<- c(logged, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )

  runs <- grep("PwrQuant limma parameters", logged, value = TRUE)
  expect_length(runs, 2)
  expect_match(runs[1], "Normalization\\s+: none")
  expect_match(runs[2], "Normalization\\s+: quantile")
  expect_match(runs[2], "PwrQuant sample metadata assignment", fixed = TRUE)
  expect_match(runs[2], "m0_r1\\s+m0_r1\\s+m0\\s+A")
  expect_match(runs[2], "m1_r2\\s+m1_r2\\s+m1\\s+B")
  expect_match(runs[2], "Removed samples : m2_r3", fixed = TRUE)
  expect_no_match(runs[2], "m2_r3\\s+m2_r3")
  expect_length(grep("PwrQuant limma not run", logged), 1)
})

test_that("excluding samples drops columns and enforces two kept samples", {
  local_server_packages()
  suppressWarnings(shiny::testServer(PwrQuant_server, {
    session$setInputs(matrix_file = fixture_upload, already_log2 = FALSE)
    session$setInputs(exclude_samples = c("m2_r3", "m0_r1"))
    expect_equal(
      colnames(raw_matrix()),
      setdiff(colnames(pq_raw), c("m2_r3", "m0_r1"))
    )

    session$setInputs(exclude_samples = colnames(pq_raw)[-1])
    expect_error(raw_matrix(), "At least two samples")
  }))
})

test_that("PwrQuant_server ls limma matches helper fixtures and enforces trend / sig_lfc", {
  local_server_packages()
  suppressWarnings(shiny::testServer(PwrQuant_server, {
    session$setInputs(matrix_file = fixture_upload, already_log2 = FALSE)
    meta <- metadata_base()
    meta$Condition <- sub("_r[0-9]+$", "", meta$Sample)
    meta_all(meta)

    for (tr in c("TRUE", "FALSE")) {
      session$setInputs(
        stat_method = "limma",
        contrast_pairs = c("m1 vs m0", "m2 vs m0", "m2 vs m1"),
        limma_method = "ls",
        norm_method = "none",
        trend_param = tr,
        min_valid_pct = 60,
        sig_fdr = 0.05,
        sig_lfc = 0.8,
        run_limma = if (tr == "TRUE") 1L else 2L
      )
      res <- limma_results_ev()
      expect_identical(as.matrix(res$log2_mat), pq_log2_67)

      ref_fit <- fit_pwrquant(
        pq_log2_67,
        pq_groups,
        contrasts = c("m1 vs m0", "m2 vs m0", "m2 vs m1"),
        trend = as.logical(tr),
        method = "ls"
      )
      ref_ps <- extract_power_stats_fast(
        ref_fit$contrast_fit,
        fdr = 0.05,
        target_power = 0.80
      )
      lr <- res$limma_results
      expect_equal(lr$logFC, ref_ps$logFC)
      expect_equal(lr$t, ref_ps$t)
      expect_equal(lr$P.Value, ref_ps$P.Value)
      expect_equal(lr$adj.P.Val, ref_ps$adj.P.Val)
      expect_equal(lr$Conditional_MDD_Log2FC, ref_ps$Conditional_MDD_Log2FC)

      sig <- lr$status != "Not significant"
      expect_true(any(sig))
      expect_true(all(lr$adj.P.Val[sig] <= 0.05 & abs(lr$logFC[sig]) >= 0.8))
      expect_false(any(lr$adj.P.Val[!sig] <= 0.05 & abs(lr$logFC[!sig]) >= 0.8))
    }
  }))
})

test_that("PwrQuant_server runs missForest via groupwise_imputation_fast for limma, SAM and MDD", {
  local_server_packages()
  skip_if_not_installed("missForest")
  skip_if_not_installed("MASS")

  # Compact 50-protein matrix: 1 protein completely missing in m0 (to test
  # global downshift + imputation_driven suppression) plus 49 proteins from
  # pq_log2_67 with partial missingness.
  sub_raw <- rbind(
    pq_raw["A0A0U1RRL7", , drop = FALSE],
    pq_raw[rownames(pq_log2_67)[seq_len(49)], , drop = FALSE]
  )
  tmp_tsv <- withr::local_tempfile(fileext = ".tsv")
  out_df <- cbind(Protein = rownames(sub_raw), as.data.frame(sub_raw))
  data.table::fwrite(out_df, tmp_tsv, sep = "\t", na = "NA")
  sub_upload <- data.frame(
    name = "sub_missforest.tsv",
    size = file.size(tmp_tsv),
    type = "text/tab-separated-values",
    datapath = tmp_tsv
  )

  # Exact user-side imputation + downshift expected on log2(sub_raw + 1):
  sub_log2 <- log2(sub_raw + 1)
  with_local_seed(123L, {
    expected_imp <- groupwise_imputation_fast(
      sub_log2,
      pq_groups,
      method = "missforest",
      verbose = FALSE
    )
    gmin <- min(expected_imp, na.rm = TRUE)
    for (i in seq_len(nrow(expected_imp))) {
      na_idx <- which(is.na(expected_imp[i, ]))
      if (length(na_idx) > 0) {
        expected_imp[i, na_idx] <- stats::rnorm(
          length(na_idx),
          mean = gmin - 1,
          sd = 0.3
        )
      }
    }
  })

  utils::capture.output(suppressWarnings(shiny::testServer(PwrQuant_server, {
    session$setInputs(matrix_file = sub_upload, already_log2 = FALSE)
    meta <- metadata_base()
    meta$Condition <- sub("_r[0-9]+$", "", meta$Sample)
    meta_all(meta)

    # 1. limma robust + missForest
    session$setInputs(
      stat_method = "limma",
      contrast_pairs = c("m1 vs m0", "m2 vs m1"),
      limma_method = "robust",
      imputation_method = "missforest",
      norm_method = "none",
      trend_param = "TRUE",
      min_valid_pct = 0,
      sig_fdr = 0.05,
      sig_lfc = 0,
      run_limma = 1L
    )
    res_limma <- limma_results_ev()
    expect_equal(res_limma$impute_method, "missforest")
    expect_identical(as.matrix(res_limma$norm_mat), expected_imp)

    lr_limma <- res_limma$limma_results
    row_m1m0 <- lr_limma[
      lr_limma$Protein == "A0A0U1RRL7" & lr_limma$comparison == "m1 vs m0",
    ]
    expect_true(row_m1m0$imputation_driven)
    expect_lte(row_m1m0$adj.P.Val, 0.05) # downshift creates huge artificial effect
    expect_equal(as.character(row_m1m0$status), "Not significant")

    # Prospective MDD simulation on the missForest run propagates impute_method:
    session$setInputs(
      mdd_missing = TRUE,
      mdd_nsim = 1L,
      mdd_lfc_max = 2,
      mdd_lfc_step = 1,
      mdd_seed = 4817L,
      run_mdd = 1L
    )
    mdd_res <- mdd_sim_ev()
    expect_equal(mdd_res$settings$impute_method, "missforest")
    expect_true(mdd_res$settings$missingness)

    # 2. SAM + missForest on the exact same matrix
    session$setInputs(
      stat_method = "sam",
      sam_imputation = "missforest",
      sam_nperm = 100,
      sam_s0_mode = "auto",
      sam_fdr_method = "samr",
      sam_delta_mode = "fdr",
      sam_seed = 6143L,
      run_limma = 2L
    )
    res_sam <- limma_results_ev()
    expect_equal(res_sam$impute_method, "missforest")
    expect_identical(as.matrix(res_sam$norm_mat), expected_imp)

    lr_sam <- res_sam$limma_results
    sam_m1m0 <- lr_sam[
      lr_sam$Protein == "A0A0U1RRL7" & lr_sam$comparison == "m1 vs m0",
    ]
    expect_true(sam_m1m0$imputation_driven)
    expect_equal(as.character(sam_m1m0$status), "Not significant")
  })))
})

test_that("PwrQuant_server applies ComBat batch correction, fallbacks, and all normalizations", {
  local_server_packages()
  skip_if_not_installed("sva")
  skip_if_not_installed("edgeR")

  # Complete 80-protein matrix with a synthetic +3 log2 shift on Batch B
  base_log2 <- pq_log2_complete[seq_len(80), ]
  batches <- rep(c("A", "A", "B"), times = 3) # crossed across m0, m1, m2
  shifted_log2 <- base_log2
  shifted_log2[, batches == "B"] <- shifted_log2[, batches == "B"] + 3

  tmp_tsv <- withr::local_tempfile(fileext = ".tsv")
  data.table::fwrite(
    cbind(Protein = rownames(shifted_log2), as.data.frame(shifted_log2)),
    tmp_tsv,
    sep = "\t"
  )
  batch_upload <- data.frame(
    name = "batch_test.tsv",
    size = file.size(tmp_tsv),
    type = "text/tab-separated-values",
    datapath = tmp_tsv
  )

  ref_combat <- suppressMessages(sva::ComBat(
    dat = shifted_log2,
    batch = batches,
    mod = NULL,
    par.prior = TRUE,
    prior.plots = FALSE
  ))

  suppressWarnings(shiny::testServer(PwrQuant_server, {
    session$setInputs(matrix_file = batch_upload, already_log2 = TRUE)
    meta <- metadata_base()
    meta$Condition <- sub("_r[0-9]+$", "", meta$Sample)
    meta$Batch <- batches
    meta_all(meta)

    session$setInputs(
      stat_method = "limma",
      contrast_pairs = "m1 vs m0",
      limma_method = "ls",
      norm_method = "none",
      trend_param = "TRUE",
      min_valid_pct = 0,
      sig_fdr = 0.05,
      sig_lfc = 0,
      run_limma = 1L
    )
    res_cb <- limma_results_ev()
    expect_equal(as.matrix(res_cb$batch_mat), ref_combat, tolerance = 1e-8)
    # ComBat removes the +3 batch offset between A and B samples:
    raw_gap <- mean(shifted_log2[, batches == "B"]) -
      mean(shifted_log2[, batches == "A"])
    cb_gap <- mean(as.matrix(res_cb$batch_mat)[, batches == "B"]) -
      mean(as.matrix(res_cb$batch_mat)[, batches == "A"])
    expect_gt(raw_gap, 2.5)
    expect_lt(abs(cb_gap), 0.2)

    # Normalization parity on the batch-corrected matrix:
    step <- 2L
    for (nm in c("scale", "quantile", "cyclicloess", "TMM")) {
      session$setInputs(norm_method = nm, run_limma = step)
      step <- step + 1L
      res_nm <- limma_results_ev()
      expected_nm <- if (nm == "TMM") {
        out <- tmm_normalize_log2(as.matrix(res_nm$batch_mat))
        attr(out, "tmm") <- NULL
        out
      } else {
        limma::normalizeBetweenArrays(as.matrix(res_nm$batch_mat), method = nm)
      }
      expect_equal(as.matrix(res_nm$norm_mat), expected_nm, tolerance = 1e-8)
    }

    # Single-batch run skips ComBat untouched:
    meta$Batch <- "only_one"
    meta_all(meta)
    session$setInputs(norm_method = "none", run_limma = step)
    step <- step + 1L
    expect_equal(as.matrix(limma_results_ev()$batch_mat), shifted_log2)
  }))

  # All-NA row in ls mode with min_valid_pct = 0 triggers ComBat error fallback:
  bad_combat_mat <- rbind(
    ALL_NA_PROT = rep(NA_real_, ncol(shifted_log2)),
    shifted_log2
  )
  tmp_bad <- withr::local_tempfile(fileext = ".tsv")
  data.table::fwrite(
    cbind(Protein = rownames(bad_combat_mat), as.data.frame(bad_combat_mat)),
    tmp_bad,
    sep = "\t",
    na = "NA"
  )
  bad_upload <- data.frame(
    name = "bad_batch.tsv",
    size = file.size(tmp_bad),
    type = "text/tab-separated-values",
    datapath = tmp_bad
  )
  cb_logs <- character(0)
  withCallingHandlers(
    suppressWarnings(shiny::testServer(PwrQuant_server, {
      session$setInputs(matrix_file = bad_upload, already_log2 = TRUE)
      meta <- metadata_base()
      meta$Condition <- sub("_r[0-9]+$", "", meta$Sample)
      meta$Batch <- batches
      meta_all(meta)
      session$setInputs(
        stat_method = "limma",
        contrast_pairs = "m1 vs m0",
        limma_method = "ls",
        norm_method = "none",
        trend_param = "FALSE",
        min_valid_pct = 0,
        run_limma = 1L
      )
      res_fb <- limma_results_ev()
      expect_identical(as.matrix(res_fb$batch_mat), as.matrix(res_fb$log2_mat))
      expect_equal(as.matrix(res_fb$batch_mat), bad_combat_mat, tolerance = 1e-12)
    })),
    message = function(m) {
      cb_logs <<- c(cb_logs, conditionMessage(m))
      invokeRestart("muffleMessage")
    }
  )
  expect_true(any(grepl("ComBat failed and was bypassed", cb_logs)))
})
