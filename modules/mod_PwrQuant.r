# ── Helper Functions ────────────────────────────────────────────────────────

#' Within-group coefficient of variation (%), per protein
#'
#' CV = 100 * SD / mean over the group's observed values (NAs dropped). Expects
#' linear-scale intensities; a CV computed on log2 values is not comparable.
#' NA when a protein has fewer than 2 observed values in the group.
#'
#' @return data.frame, proteins x groups, columns named `CV_<group>`.
compute_cv_mtx <- function(protein_matrix, group_labels) {
  unique_groups <- unique(group_labels)
  cv_results <- data.frame(row.names = rownames(protein_matrix))

  for (group in unique_groups) {
    group_samples <- which(group_labels == group)
    group_data <- protein_matrix[, group_samples, drop = FALSE]
    group_means <- rowMeans(group_data, na.rm = TRUE)
    group_sds <- apply(group_data, 1, sd, na.rm = TRUE)
    cv_values <- (group_sds / group_means) * 100
    cv_results[[paste0("CV_", group)]] <- cv_values
  }
  return(cv_results)
}

#' TMM normalization of a log2 intensity matrix
#'
#' Trimmed Mean of M-values (Robinson & Oshlack 2010): one scaling factor per
#' sample, from the trimmed, precision-weighted mean of log-ratios (M) against
#' a reference sample. Assumes most proteins are *not* differentially
#' abundant; robust to asymmetric regulation and to a few dominant proteins,
#' where median or total-intensity scaling fail.
#'
#' Adaptations to MS intensities (edgeR expects complete count matrices):
#'
#' * Non-detects are non-finite cells and cells with `x <= nondetect_log2`
#'   (raw zeros, which `log2(0 + 1)` maps to 0). All other cells are
#'   back-transformed with `2^x`, since TMM works on the linear scale.
#' * Each sample is compared with the reference on the proteins detected in
#'   both (pairwise complete cases). Library sizes are the column sums over
#'   that shared set, so both columns are measured on the same proteins.
#' * Reference: the sample whose upper-quartile relative intensity is closest
#'   to the across-sample mean (edgeR's rule), among samples with at least
#'   median completeness so the pairwise overlap stays large.
#' * Fallbacks by number of shared proteins: `>= min_shared`, full TMM;
#'   10 to `min_shared - 1`, plain median of M (the 30 % / 5 % trimming would
#'   leave too little to average); `< 10`, factor 1 with a warning.
#' * Factors are centred to a geometric mean of 1 (overall intensity level
#'   preserved) and applied as a per-sample shift on the log2 scale, so NAs
#'   stay NA.
#'
#' Caveat: every finite value above `nondetect_log2` counts as detected, so
#' imputed values enter the factors when the matrix was imputed upstream.
#'
#' @param log2_mat Numeric matrix, proteins x samples, log2 scale, may have NAs.
#' @param logratio_trim,sum_trim Fractions of M and A values trimmed from
#'   each tail, as in `edgeR::calcNormFactors()`.
#' @param nondetect_log2 Values at or below this log2 threshold are treated as
#'   non-detects.
#' @param min_shared Minimum shared detected proteins for a full TMM fit.
#' @return The normalized log2 matrix with attribute `"tmm"`: a data.frame
#'   with one row per sample (`sample`, `scale_factor`, `n_shared`,
#'   `method`, `is_reference`).
tmm_normalize_log2 <- function(
  log2_mat,
  logratio_trim = 0.3,
  sum_trim = 0.05,
  nondetect_log2 = 0,
  min_shared = 50L
) {
  if (!requireNamespace("edgeR", quietly = TRUE)) {
    stop("TMM normalization requires the Bioconductor package 'edgeR'.")
  }
  log2_mat <- as.matrix(log2_mat)
  n_samp <- ncol(log2_mat)
  if (n_samp < 2L) {
    stop("TMM normalization needs at least two samples.")
  }
  samp_names <- colnames(log2_mat)
  if (is.null(samp_names)) {
    samp_names <- paste0("S", seq_len(n_samp))
  }

  # normLibSizes() is the edgeR >= 4.0 name of calcNormFactors(); use it when
  # available.
  tmm_fun <- if (exists("normLibSizes", envir = asNamespace("edgeR"))) {
    edgeR::normLibSizes
  } else {
    edgeR::calcNormFactors
  }

  lin <- 2^log2_mat
  detected <- is.finite(log2_mat) & log2_mat > nondetect_log2
  lin[!detected] <- NA_real_

  completeness <- colMeans(detected)
  if (any(colSums(detected) < 2L)) {
    stop(
      "TMM normalization: sample(s) with fewer than two detected proteins: ",
      paste(samp_names[colSums(detected) < 2L], collapse = ", ")
    )
  }

  # Reference sample: edgeR's upper-quartile rule, among samples with at
  # least median completeness.
  rel <- sweep(lin, 2, colSums(lin, na.rm = TRUE), "/")
  uq <- apply(rel, 2, stats::quantile, probs = 0.75, na.rm = TRUE)
  eligible <- which(completeness >= stats::median(completeness))
  ref <- eligible[which.min(abs(uq[eligible] - mean(uq)))]

  scale_log2 <- numeric(n_samp)
  n_shared <- integer(n_samp)
  method <- character(n_samp)

  for (j in seq_len(n_samp)) {
    if (j == ref) {
      n_shared[j] <- sum(detected[, ref])
      method[j] <- "reference"
      next
    }
    shared <- detected[, j] & detected[, ref]
    n_shared[j] <- sum(shared)
    pair <- lin[shared, c(j, ref), drop = FALSE]
    lib <- colSums(pair)

    if (n_shared[j] >= min_shared) {
      # edgeR scales the pair's two factors to a product of 1. The log2 shift
      # of sample j is its effective library size (lib * f) relative to the
      # reference's, both on the shared proteins.
      f <- tmm_fun(
        pair,
        lib.size = lib,
        method = "TMM",
        refColumn = 2L,
        logratioTrim = logratio_trim,
        sumTrim = sum_trim,
        doWeighting = TRUE
      )
      scale_log2[j] <- log2(lib[1] * f[1]) - log2(lib[2] * f[2])
      method[j] <- "TMM"
    } else if (n_shared[j] >= 10L) {
      scale_log2[j] <- stats::median(log2(pair[, 1]) - log2(pair[, 2]))
      method[j] <- "median-M (too few shared proteins for TMM)"
    } else {
      warning(
        sprintf(
          "TMM: sample '%s' shares only %d detected proteins with the reference; scaling factor set to 1.",
          samp_names[j],
          n_shared[j]
        )
      )
      scale_log2[j] <- 0
      method[j] <- "none (insufficient overlap)"
    }
  }

  # Centre the shifts: geometric mean of the scaling factors = 1.
  scale_log2 <- scale_log2 - mean(scale_log2)
  out <- sweep(log2_mat, 2, scale_log2, "-")
  dimnames(out) <- dimnames(log2_mat)

  attr(out, "tmm") <- data.frame(
    sample = samp_names,
    scale_factor = 2^scale_log2,
    n_shared = n_shared,
    method = method,
    is_reference = seq_len(n_samp) == ref,
    stringsAsFactors = FALSE
  )
  out
}

# Groupwise KNN (impute::impute.knn), run separately on each group's
# proteins x samples block. Neighbours are proteins: Euclidean distance over
# the group's samples in which the protein is observed (averaged over the
# coordinates a candidate neighbour also has). A gap in sample j becomes the
# unweighted mean of the k nearest proteins' observed values in sample j.
# Proteins entirely missing within a group are skipped and stay NA. k is
# capped at (proteins in the block - 1). Errors propagate so the caller can
# fall back.
knn_impute_groupwise <- function(data, group_labels, k, verbose = FALSE) {
  imputed <- data
  for (group in unique(group_labels)) {
    g_cols <- which(group_labels == group)
    g_mat <- data[, g_cols, drop = FALSE]
    keep_rows <- rowSums(!is.na(g_mat)) > 0
    g_mat <- g_mat[keep_rows, , drop = FALSE]
    if (!anyNA(g_mat)) {
      next
    }
    if (ncol(g_mat) < 2L) {
      stop("KNN needs at least 2 samples in group '", group, "'")
    }
    k_use <- max(1L, min(as.integer(k), nrow(g_mat) - 1L))
    # rowmax = 1: every retained protein is imputed by KNN. At the default
    # (0.5) a protein missing in more than half of the group's samples (e.g.
    # observed in 1 of 3) would get the sample mean instead, far above where
    # such proteins sit. impute.knn's fixed default rng.seed keeps the result
    # deterministic.
    # capture.output(): impute.knn prints cluster traces to stdout, which would
    # flood the log when the MDD simulation imputes hundreds of matrices.
    knn_out <- NULL
    if (verbose) {
      knn_out <- impute::impute.knn(g_mat, k = k_use, rowmax = 1)$data
    } else {
      utils::capture.output(
        knn_out <- impute::impute.knn(g_mat, k = k_use, rowmax = 1)$data
      )
    }
    imputed[keep_rows, g_cols] <- knn_out
  }
  imputed
}

#' Choose k for KNN imputation by masked-value cross-validation
#'
#' k counts neighbouring *proteins*, so it is bounded by the number of
#' proteins, not samples, and its best value is data-dependent (Troyanskaya et
#' al. 2001 found a broad optimum around 10-20 on expression arrays; with few
#' replicates per group the protein-protein distances are noisier).
#'
#' Procedure: hide `mask_frac` of the observed cells at random, re-impute with
#' each k in `k_grid`, and take the mean squared error on the hidden cells;
#' repeat `n_rep` times and return the k with the lowest average MSE (ties:
#' smallest k). Masks are lifted wherever a protein would keep fewer than 2
#' unmasked values in a group, so held-out cells resemble the gaps KNN really
#' has to fill. Cells are hidden uniformly at random, so the score measures
#' recovery of values missing at random, not of below-detection (MNAR) dropout.
#'
#' Candidates above `nrow(data) - 1` are dropped; `default_k` (capped at the
#' largest candidate) is returned if no MSE could be computed. Runs under a
#' fixed `seed` and restores the caller's RNG state, so the choice is
#' reproducible.
select_knn_k <- function(
  data,
  group_labels,
  k_grid = c(3L, 5L, 8L, 10L, 15L, 20L),
  mask_frac = 0.05,
  n_rep = 3L,
  seed = 7919L,
  default_k = 10L
) {
  has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (has_seed) {
    old_seed <- get(".Random.seed", envir = globalenv())
  }
  on.exit(
    if (has_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  )
  set.seed(seed)

  k_grid <- sort(unique(as.integer(k_grid)))
  k_grid <- k_grid[k_grid <= nrow(data) - 1L]
  if (length(k_grid) == 0L) {
    return(max(1L, nrow(data) - 1L))
  }
  if (length(k_grid) == 1L) {
    return(k_grid)
  }

  sq_err <- matrix(NA_real_, n_rep, length(k_grid))
  observed <- which(!is.na(data))
  for (r in seq_len(n_rep)) {
    mask <- matrix(FALSE, nrow(data), ncol(data))
    mask[sample(observed, max(1L, round(mask_frac * length(observed))))] <- TRUE
    for (g in unique(group_labels)) {
      cols <- which(group_labels == g)
      left <- rowSums(
        !is.na(data[, cols, drop = FALSE]) & !mask[, cols, drop = FALSE]
      )
      mask[left < 2L, cols] <- FALSE
    }
    if (!any(mask)) {
      next
    }
    x <- data
    x[mask] <- NA
    for (i in seq_along(k_grid)) {
      out <- knn_impute_groupwise(x, group_labels, k_grid[i])
      sq_err[r, i] <- mean((out[mask] - data[mask])^2)
    }
  }
  mse <- colMeans(sq_err, na.rm = TRUE)
  if (all(!is.finite(mse))) {
    return(min(default_k, max(k_grid)))
  }
  k_grid[which.min(mse)]
}

#' Evaluate `expr` under a fixed seed, then restore the caller's RNG state
#'
#' `expr` is evaluated in the calling frame, so assignments made inside it
#' remain visible to the caller. The RNG state (or its absence) is restored on
#' exit, including when `expr` fails.
with_local_seed <- function(seed, expr) {
  has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  if (has_seed) {
    old_seed <- get(".Random.seed", envir = globalenv())
  }
  on.exit(
    if (has_seed) {
      assign(".Random.seed", old_seed, envir = globalenv())
    } else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
      rm(".Random.seed", envir = globalenv())
    }
  )
  set.seed(seed)
  expr
}

#' Missing-value imputation of a log2 matrix (proteins x samples)
#'
#' Every method is sample-wise: samples (columns) are the variables, proteins
#' (rows) the observations, and a filled value is on the scale of the sample
#' it lands in. The methods differ in what else a fill depends on, and in the
#' kind of missingness they suit:
#'
#'   minprob    - random draw from the sample's own left tail; independent of
#'                the protein's observed values. For MNAR (below detection).
#'   knn        - mean of the same sample's values in the k most similar
#'                proteins; similarity is judged on the protein's observed
#'                replicates within the group. For MAR.
#'   missforest - one random forest per sample, predicting it from the
#'                group's other samples. For MAR; slowest.
#'   bpca       - Bayesian PCA on the whole matrix: the sample's loadings
#'                times the protein's scores. For MAR.
#'
#' Scope: minprob, knn and missforest never fill a protein in a group where
#' it has no observed value. Those cells are returned NA; the caller fills
#' them with a global downshift and flags the affected contrasts as
#' imputation-driven. knn and missforest are also fitted within each group
#' only, so no information crosses conditions. bpca is global: it fills such
#' cells from the other groups, and only proteins missing in every sample
#' stay NA.
#'
#' Fallbacks, each with a warning: bpca -> knn -> minprob; missforest ->
#' minprob for the failing group only.
#'
#' Reproducibility: knn is deterministic and missforest runs under a fixed
#' seed. minprob draws from the caller's RNG stream and no seed is set here:
#' the caller decides. The main pipeline seeds it (`with_local_seed()`); the
#' MDD simulation lets it follow the simulation's own stream.
#'
#' @param knn_k Number of neighbouring proteins for KNN. NULL selects it with
#'   `select_knn_k()`; the value used is returned as attribute `"knn_k"`.
#' @return Matrix shaped like `data`; `data` itself when it has no NAs.
groupwise_imputation <- function(
  data,
  group_labels,
  method = "minprob",
  verbose = TRUE,
  knn_k = NULL
) {
  # Nothing to impute.
  if (sum(is.na(data)) == 0) {
    return(data)
  }

  # TRUE for cells whose protein has no observed value in that cell's group.
  # Groupwise methods leave these NA.
  group_all_na <- matrix(FALSE, nrow(data), ncol(data))
  for (group in unique(group_labels)) {
    g_cols <- which(group_labels == group)
    all_na <- rowSums(!is.na(data[, g_cols, drop = FALSE])) == 0
    group_all_na[all_na, g_cols] <- TRUE
  }

  # Down-shifted normal, per sample: NAs are drawn from a normal with mean
  # (mean - 1.8 * SD) and standard deviation (0.3 * SD), where mean and SD are
  # those of the sample's observed values (SD = 0.1 if undefined or zero).
  # These are the Perseus defaults (down shift 1.8, width 0.3). Despite the
  # "minprob" label this is not imputeLCMD::impute.MinProb, which centres the
  # draw on a low quantile of the sample.
  # Every gap gets a low value whatever the protein's own abundance, which is
  # appropriate only for left-censored (MNAR) missingness.
  minprob_fill <- function(x, cols) {
    for (j in cols) {
      fill <- which(is.na(x[, j]) & !group_all_na[, j])
      if (length(fill) == 0) {
        next
      }
      col_mean <- mean(x[, j], na.rm = TRUE)
      col_sd <- stats::sd(x[, j], na.rm = TRUE)
      if (!is.finite(col_mean)) {
        col_mean <- mean(x, na.rm = TRUE)
        col_sd <- stats::sd(x, na.rm = TRUE)
      }
      if (is.na(col_sd) || col_sd == 0) {
        col_sd <- 0.1
      }
      x[fill, j] <- stats::rnorm(
        length(fill),
        mean = col_mean - 1.8 * col_sd,
        sd = 0.3 * col_sd
      )
    }
    x
  }

  if (method == "bpca") {
    # ── Bayesian PCA (Oba et al. 2003): global, not groupwise ────────────────
    # Proteins are observations and samples are variables: the latent factors
    # describe how samples co-vary, and a missing value is rebuilt from the
    # protein's scores and the sample's loadings, with min(10, samples - 1)
    # components. Deliberately fitted on the full matrix; per-group fits would
    # undercut the factor model. Consequence: a group with no observation for
    # a protein is filled from the other groups. Falls back to KNN on error.
    if (verbose) {
      message("Imputation: Bayesian PCA (sample-wise, global, full matrix)...")
    }
    result <- tryCatch(
      {
        # Proteins never observed carry no information for the model; they
        # stay NA for the caller's downshift.
        keep_rows <- rowSums(!is.na(data)) > 0
        n_pcs <- max(1L, min(10L, ncol(data) - 1L))
        pc <- pcaMethods::pca(
          data[keep_rows, , drop = FALSE],
          method = "bpca",
          nPcs = n_pcs,
          verbose = FALSE
        )
        completed <- data
        completed[keep_rows, ] <- pcaMethods::completeObs(pc)
        completed
      },
      error = function(e) {
        warning(
          "Bayesian PCA imputation failed, falling back to KNN: ",
          e$message
        )
        NULL
      }
    )
    if (!is.null(result)) {
      if (verbose) {
        message("Bayesian PCA imputation complete.")
      }
      return(result)
    }
    method <- "knn"
  }

  if (method == "knn") {
    # ── KNN: sample-wise, groupwise ──────────────────────────────────────────
    # Algorithm: see knn_impute_groupwise(). Running per group prevents
    # borrowing across conditions. k is chosen by masked-value
    # cross-validation unless supplied. Every protein with at least one
    # observed value in the group is imputed by KNN (rowmax = 1); one observed
    # only once is matched to its neighbours on that single sample.
    # impute.knn defaults still in force: blocks of more than 1500 proteins
    # are split by two-means clustering before the neighbour search (maxp),
    # and a sample missing more than 80 % of its proteins is an error (colmax),
    # which triggers the MinProb fallback below.
    result <- tryCatch(
      {
        if (is.null(knn_k)) {
          knn_k <- select_knn_k(data, group_labels)
        }
        if (verbose) {
          message(sprintf(
            "Imputation: KNN (k=%d, sample-wise, groupwise)...",
            as.integer(knn_k)
          ))
        }
        knn_impute_groupwise(data, group_labels, knn_k, verbose = verbose)
      },
      error = function(e) {
        warning("KNN imputation failed, falling back to MinProb: ", e$message)
        NULL
      }
    )
    if (is.null(result)) {
      method <- "minprob"
    } else {
      if (verbose) {
        message("KNN imputation complete.")
      }
      attr(result, "knn_k") <- as.integer(knn_k)
      return(result)
    }
  }
  if (method == "minprob") {
    # ── MinProb: sample-wise down-shifted normal (see minprob_fill) ──────────
    # Each sample's own distribution sets its left tail, standing in for that
    # sample's detection limit (what MNAR dropout depends on). No group
    # information enters the draw; groups only decide which cells are left NA
    # (protein entirely missing in a group, see group_all_na).
    if (verbose) {
      message("Imputation: MinProb (sample-wise) ...")
    }
    imputed_data <- minprob_fill(data, seq_len(ncol(data)))
    if (verbose) {
      message("MinProb imputation complete.")
    }
    return(imputed_data)
  }

  if (method == "missforest") {
    # ── missForest: sample-wise, groupwise ───────────────────────────────────
    # Proteins are observations and the group's samples are variables: one
    # forest per sample predicts its missing values from the other samples of
    # the same condition, iterated with the missForest defaults (100 trees, at
    # most 10 iterations).
    if (verbose) {
      message("Imputation: missForest (sample-wise, groupwise) ...")
    }
    # Fixed seed: reproducible forests (and MinProb fallback draws). The
    # caller's RNG state is restored on exit, so callers drawing in a loop
    # (e.g. the power simulation) keep their own stream.
    has_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (has_seed) {
      old_seed <- get(".Random.seed", envir = globalenv())
    }
    on.exit(
      if (has_seed) {
        assign(".Random.seed", old_seed, envir = globalenv())
      } else if (
        exists(".Random.seed", envir = globalenv(), inherits = FALSE)
      ) {
        rm(".Random.seed", envir = globalenv())
      },
      add = TRUE
    )
    set.seed(4817L)
    imputed_data <- data
    for (group in unique(group_labels)) {
      g_cols <- which(group_labels == group)
      keep_rows <- !group_all_na[, g_cols[1]]
      g_mat <- data[keep_rows, g_cols, drop = FALSE]
      if (!anyNA(g_mat)) {
        next
      }
      result <- tryCatch(
        {
          if (ncol(g_mat) < 2L || any(colSums(!is.na(g_mat)) == 0L)) {
            stop(
              "missForest needs at least 2 samples with observed values per group"
            )
          }
          ximp <- missForest::missForest(
            as.data.frame(g_mat),
            verbose = verbose
          )$ximp
          res_mat <- as.matrix(ximp)
          if (!identical(dim(res_mat), dim(g_mat))) {
            stop("missForest returned unexpected dimensions")
          }
          res_mat
        },
        error = function(e) {
          warning(
            "missForest imputation failed for group '",
            group,
            "', falling back to MinProb for that group: ",
            e$message
          )
          NULL
        }
      )
      if (is.null(result)) {
        imputed_data <- minprob_fill(imputed_data, g_cols)
      } else {
        imputed_data[keep_rows, g_cols] <- result
      }
      if (verbose) message(sprintf("         Group '%s' done.", group))
    }
    if (verbose) {
      message("missForest imputation complete.")
    }
    return(imputed_data)
  }

  stop(
    "Unknown imputation method: ",
    method,
    ". Use 'minprob', 'knn', 'missforest', or 'bpca'."
  )
}

# ── Sensitivity / minimum detectable difference (MDD) ───────────────────────
#
# Two quantities that answer different questions:
#
#   1. `extract_power_stats()`: *conditional* (data-dependent) MDD, per
#      protein. The |log2FC| that would reach the target power given that
#      protein's posterior variance and the FDR criterion actually used.
#      Descriptive only: it must NOT be used as a second significance filter
#      (observed-power fallacy; algebraically a hidden extra cutoff on the
#      moderated t statistic).
#
#   2. `simulate_pipeline_mdd()`: *prospective* MDD of the whole pipeline.
#      Fresh data are simulated from the empirical Bayes prior, known effects
#      are spiked in, and the real design and contrasts are run through
#      lmFit -> eBayes -> BH. This one is a genuine power statement.

#' Per-test alpha implied by a Benjamini-Hochberg FDR criterion
#'
#' Calls are made on BH-adjusted p-values, so the nominal 0.05 of a classical
#' power calculation is not the operating per-test threshold. With R
#' rejections among m tests, BH rejects raw p-values up to `fdr * R / m`.
#' With R = 0 the threshold a first rejection would have to meet, `fdr / m`
#' (Bonferroni), is returned. Data-dependent: R comes from the observed
#' p-values.
bh_effective_alpha <- function(p, fdr = 0.05) {
  p <- p[is.finite(p)]
  m <- length(p)
  if (m == 0L) {
    return(NA_real_)
  }
  n_rejected <- sum(stats::p.adjust(p, method = "BH") <= fdr)
  if (n_rejected == 0L) fdr / m else fdr * n_rejected / m
}

#' Non-centrality parameter attaining `power` for a two-sided t-test
#'
#' Solves P(|T| > t_crit) = power for T ~ non-central t(df, ncp), with
#' t_crit = qt(1 - alpha / 2, df). The non-central t is used rather than a
#' normal approximation because moderated df can still be modest. The
#' detectable effect is then ncp * SE. Returns 0 when `power <= alpha`, and NA
#' for an invalid alpha or when no root is bracketed below 1e8. Solved once
#' per unique (alpha, df) pair, since df is typically constant across proteins.
solve_ncp <- function(alpha, df, power = 0.80) {
  n <- max(length(alpha), length(df))
  alpha <- rep_len(alpha, n)
  # pt(..., ncp = ) is unstable at df = Inf; 1e6 df is numerically equivalent.
  # df below 1 is raised to 1.
  df <- pmin(pmax(rep_len(df, n), 1), 1e6)

  key <- paste(signif(alpha, 10), signif(df, 10))
  idx <- match(key, unique(key))
  uniq <- !duplicated(key)

  solved <- mapply(
    function(a, d) {
      if (!is.finite(a) || !is.finite(d) || a <= 0 || a >= 1) {
        return(NA_real_)
      }
      crit <- stats::qt(1 - a / 2, d)
      f <- function(ncp) {
        stats::pt(crit, d, ncp, lower.tail = FALSE) +
          stats::pt(-crit, d, ncp) -
          power
      }
      if (f(0) >= 0) {
        return(0)
      }
      hi <- max(crit + 20, crit * 2)
      while (is.finite(hi) && hi < 1e8 && f(hi) < 0) {
        hi <- hi * 2
      }
      if (!is.finite(hi) || f(hi) < 0) {
        return(NA_real_)
      }
      stats::uniroot(f, c(0, hi), tol = 1e-6)$root
    },
    alpha[uniq],
    df[uniq],
    USE.NAMES = FALSE
  )
  solved[idx]
}

#' Conditional per-protein MDD from a fitted limma contrast model
#'
#' Per contrast: MDD = ncp * SE, where SE = sqrt(s2.post) * stdev.unscaled
#' (the denominator of the moderated t) and ncp comes from `solve_ncp()` at
#' the BH-implied per-test alpha (`bh_effective_alpha()`, computed over all
#' proteins of the contrast) and the moderated df. `Above_MDD` marks
#' |logFC| >= MDD and is descriptive only (see the section note).
#'
#' @param contrast_fit An `eBayes()`-processed contrast fit.
#' @param fdr FDR level used to call significance downstream.
#' @param target_power Power the MDD is defined at.
#' @return `topTable()` output (BH-adjusted within each contrast, all
#'   proteins) for every contrast, stacked, plus `Sigma` (posterior SD), `SE`,
#'   `df_total`, `alpha_eff`, `Conditional_MDD_Log2FC`, `Above_MDD` and
#'   `comparison`.
extract_power_stats <- function(
  contrast_fit,
  fdr = 0.05,
  target_power = 0.80
) {
  coef_names <- colnames(contrast_fit$coefficients)
  sigma_post <- sqrt(contrast_fit$s2.post)
  # Moderated df = residual df + prior df; the residual df alone understates
  # what the reported p-values use. eBayes additionally caps the total at the
  # residual df pooled over all proteins; that cap is not applied here.
  df_total <- contrast_fit$df.residual + contrast_fit$df.prior

  purrr::map(coef_names, \(coef) {
    tt <- limma::topTable(
      contrast_fit,
      coef = coef,
      number = Inf,
      sort.by = "none",
      adjust.method = "BH"
    ) |>
      tibble::rownames_to_column("Protein")

    alpha_eff <- bh_effective_alpha(tt$P.Value, fdr = fdr)

    # stdev.unscaled encodes the design and the contrast weights, so
    # unbalanced groups and non-pairwise contrasts need no per-group n.
    se <- sigma_post * contrast_fit$stdev.unscaled[, coef]

    tt |>
      dplyr::mutate(
        Sigma = sigma_post,
        SE = se,
        df_total = df_total,
        alpha_eff = alpha_eff,
        Conditional_MDD_Log2FC = solve_ncp(
          alpha_eff,
          df_total,
          target_power
        ) *
          se,
        Above_MDD = abs(logFC) >= Conditional_MDD_Log2FC,
        comparison = coef
      )
  }) |>
    dplyr::bind_rows()
}

#' Estimate an abundance-dependent (MNAR) missingness model from real data
#'
#' Proteomics missingness is intensity-dependent: low-abundance proteins drop
#' out more often. A logistic regression (binomial GLM) of each protein's
#' missing / observed cell counts on its mean observed log2 abundance captures
#' that with two parameters, which can be replayed onto simulated matrices.
#'
#' Simplifications: cells are independent with one probability per protein
#' (no sample or group effect), and proteins with no observed value are left
#' out of the fit. Returns NULL for complete data or if the GLM fails.
#'
#' @param log2_matrix Proteins x samples log2 matrix, NAs = missing.
#' @return List: `coefficients` (intercept, slope on log2 abundance),
#'   `overall_rate` (fraction of all cells missing), `abundance_range`.
estimate_missingness_model <- function(log2_matrix) {
  log2_matrix <- as.matrix(log2_matrix)
  present <- !is.na(log2_matrix)
  n_obs <- rowSums(present)
  n_mis <- rowSums(!present)
  # Mean of the observed values: the only abundance summary available for a
  # partly missing row. It overstates abundance when low values drop out
  # preferentially.
  abundance <- rowMeans(log2_matrix, na.rm = TRUE)

  usable <- is.finite(abundance) & n_obs > 0
  if (!any(usable) || sum(n_mis[usable]) == 0) {
    return(NULL)
  }

  model <- tryCatch(
    stats::glm(
      cbind(n_mis[usable], n_obs[usable]) ~ abundance[usable],
      family = stats::binomial()
    ),
    error = function(e) NULL
  )
  if (is.null(model)) {
    return(NULL)
  }

  list(
    coefficients = unname(stats::coef(model)),
    overall_rate = sum(n_mis) / length(log2_matrix),
    abundance_range = range(abundance[usable])
  )
}

#' Replay a fitted missingness model onto a complete simulated matrix
#'
#' Each cell is dropped independently with its protein's probability,
#' plogis(b0 + b1 * row mean of the complete matrix). Drops are then capped
#' per group so every protein keeps at least `min_valid` values in each
#' group, mirroring the `min_valid_pct` filter applied to the real data and
#' keeping the group means estimable. The cap can leave the realised missing
#' rate below the model's.
apply_simulated_missingness <- function(
  complete_mat,
  miss_model,
  group_labels,
  min_valid = 2L
) {
  n_row <- nrow(complete_mat)
  n_col <- ncol(complete_mat)
  abundance <- rowMeans(complete_mat)
  p_miss <- stats::plogis(
    miss_model$coefficients[1] + miss_model$coefficients[2] * abundance
  )

  # rep(p, times = n_col) matches the column-major layout: every cell of a
  # row is drawn with that row's probability.
  drop <- matrix(
    stats::runif(n_row * n_col) < rep(p_miss, times = n_col),
    nrow = n_row,
    ncol = n_col
  )
  # Cap the drops per row within each group at (group size - min_valid) by
  # keeping only the first `cap` drops in column order: one vectorised pass
  # per column instead of a loop over proteins. Later samples of a group lose
  # fewer values as a result, which does not matter here because simulated
  # replicates within a group are exchangeable.
  for (g in unique(group_labels)) {
    cols <- which(group_labels == g)
    cap <- max(0L, length(cols) - min(min_valid, length(cols)))
    n_dropped <- integer(n_row)
    for (j in cols) {
      allowed <- drop[, j] & (n_dropped < cap)
      drop[, j] <- allowed
      n_dropped <- n_dropped + allowed
    }
  }

  holed <- complete_mat
  holed[drop] <- NA_real_
  holed
}

#' Prospective MDD by parametric simulation from the fitted eBayes priors
#'
#' Each simulated dataset, per contrast and true log2FC:
#'
#'   1. Variances: `sigma^2_g = d0 * s0^2 / chisq(d0)`, the scaled inverse
#'      chi-squared prior estimated by `eBayes()` (s0^2 per protein under
#'      `trend`, so the mean-variance trend is kept).
#'   2. Data: `Amean_g + N(0, sigma^2_g)` in every sample; no group
#'      differences other than the spiked ones.
#'   3. Effects: `floor(pi1 * proteins)` random proteins (at least 1) get a
#'      contrast value of +/- the true log2FC, sign at random.
#'   4. Optionally, missing values and imputation (`miss_model`).
#'   5. Test: lmFit -> contrasts.fit -> eBayes(trend) -> BH at `fdr_cutoff`,
#'      on the real design and contrast matrix.
#'
#' Power = spiked proteins called / spiked proteins, averaged over `n_sim`
#' datasets. The MDD is the log2FC at which power reaches `target_power`,
#' interpolated linearly on the monotonised power curve.
#'
#' Limits. The priors and `Amean` are estimated from the analysed data, so
#' this is a design-level sensitivity *given the estimated noise structure*:
#' it removes the observed-power fallacy, not data-dependence. Not simulated:
#' batch effects and ComBat, normalization, and robust regression (`lmFit`
#' here is always least squares). Noise is Gaussian and independent across
#' proteins.
#'
#' @param contrast_fit An `eBayes()`-processed contrast fit (supplies priors).
#' @param design The design matrix used for `lmFit()`.
#' @param contrast_matrix The contrast matrix used for `contrasts.fit()`.
#' @param trend Whether `eBayes(trend = )` was used; propagated to the simulation.
#' @param pi1 Assumed proportion of truly differential proteins.
#' @param fdr_cutoff BH-FDR level at which simulated proteins are called.
#' @param target_power Power the MDD is defined at.
#' @param lfc_grid True log2FC values evaluated ("grid"), or whose range is
#'   the bracket ("bisect").
#' @param n_sim Simulation replicates per fold-change grid point.
#' @param seed Seed set once at the start; NULL leaves the RNG alone.
#' @param miss_model Optional `estimate_missingness_model()` output. When given,
#'   values are knocked out of each simulated matrix before fitting, so the
#'   sensitivity cost of missing data is included.
#' @param impute_method Imputation passed to `groupwise_imputation()` when
#'   missingness is simulated. NULL leaves NAs in place, matching the module's
#'   least-squares path where limma handles them directly.
#' @param knn_k Neighbour count for KNN imputation. Pass the k selected on the
#'   real matrix so every simulated matrix is imputed with the same k; NULL
#'   re-selects it by cross-validation on each simulated matrix (slower).
#' @param group_labels Sample group labels, needed for groupwise imputation.
#'   Derived from `design` when omitted.
#' @param min_valid_per_group Minimum observed values per group to retain.
#' @param search "grid" evaluates every point in `lfc_grid` and returns a full
#'   power curve. "bisect" uses only the endpoints of `lfc_grid` as a bracket
#'   and bisects to the target power, which is far cheaper when the MDD number
#'   matters more than the curve (as in the replicate sweep).
#' @param bisect_iter,bisect_tol Iteration cap and log2FC tolerance for "bisect".
#' @param progress Optional zero-argument callback invoked once per replicate.
#' @return List: `curve` (per contrast and log2FC: `Power`, its Monte Carlo
#'   `Power_SE`, mean false discovery proportion `FDP`, `Missing_Rate`), `mdd`
#'   (per contrast, with a `note` when the target is not bracketed) and
#'   `settings`.
simulate_pipeline_mdd <- function(
  contrast_fit,
  design,
  contrast_matrix,
  trend = TRUE,
  pi1 = 0.10,
  fdr_cutoff = 0.05,
  target_power = 0.80,
  lfc_grid = seq(0.2, 2.0, by = 0.2),
  n_sim = 5L,
  seed = NULL,
  miss_model = NULL,
  impute_method = NULL,
  knn_k = NULL,
  group_labels = NULL,
  min_valid_per_group = 2L,
  search = c("grid", "bisect"),
  bisect_iter = 8L,
  bisect_tol = 0.02,
  progress = NULL
) {
  search <- match.arg(search)
  if (!is.null(seed) && is.finite(seed)) {
    set.seed(as.integer(seed))
  }

  n_proteins <- nrow(contrast_fit$coefficients)
  n_samples <- nrow(design)

  if (is.null(group_labels)) {
    # The module builds designs as ~ 0 + group, so each row is an indicator.
    group_labels <- colnames(design)[apply(design, 1, which.max)]
  }

  amean <- contrast_fit$Amean
  if (is.null(amean) || length(amean) != n_proteins) {
    amean <- rep(0, n_proteins)
  }

  # Under trend = TRUE s2.prior is a per-protein function of abundance;
  # keeping it as a vector preserves the mean-variance trend. df.prior is a
  # vector only under robust eBayes; rep_len covers both cases.
  s2_prior <- rep_len(contrast_fit$s2.prior, n_proteins)
  df_prior <- rep_len(contrast_fit$df.prior, n_proteins)

  draw_sigma <- function() {
    v <- s2_prior
    estimable <- is.finite(df_prior) & df_prior > 0
    # d0 = Inf: the prior is a point mass at s0^2, so s0^2 is used as is.
    # Substituting an arbitrary finite df would fabricate spread.
    if (any(estimable)) {
      v[estimable] <- (df_prior[estimable] * s2_prior[estimable]) /
        stats::rchisq(sum(estimable), df = df_prior[estimable])
    }
    sqrt(v)
  }

  num_de <- max(1L, floor(n_proteins * pi1))
  coef_names <- colnames(contrast_matrix)

  curve <- purrr::map_dfr(coef_names, function(cf) {
    w <- contrast_matrix[, cf]
    # Group means beta = lfc * w / sum(w^2) give w'beta = lfc, and any beta
    # with that contrast value yields the same test statistic, so this works
    # for any contrast. For A - B it is +lfc/2 on A and -lfc/2 on B.
    offset_vec <- as.numeric(design %*% w) / sum(w^2)
    cm <- contrast_matrix[, cf, drop = FALSE]

    eval_point <- function(true_lfc) {
      reps <- vapply(
        seq_len(n_sim),
        function(i) {
          if (is.function(progress)) {
            progress()
          }
          sim_sd <- draw_sigma()
          de_idx <- sample.int(n_proteins, num_de)
          signed <- numeric(n_proteins)
          # Random sign: real experiments regulate in both directions.
          signed[de_idx] <- true_lfc *
            sample(c(-1, 1), num_de, replace = TRUE)

          # rnorm fills column-major, so the per-protein SD vector is recycled
          # down each sample column: one SD per row.
          sim_data <- amean +
            matrix(
              stats::rnorm(n_proteins * n_samples, mean = 0, sd = sim_sd),
              nrow = n_proteins,
              ncol = n_samples
            ) +
            outer(signed, offset_vec)

          # Optional missing-data arm: knock out values with the abundance
          # dependence fitted on the real matrix, then impute as the module
          # does before fitting.
          miss_rate <- 0
          if (!is.null(miss_model)) {
            sim_data <- apply_simulated_missingness(
              sim_data,
              miss_model,
              group_labels,
              min_valid = min_valid_per_group
            )
            miss_rate <- mean(is.na(sim_data))
            if (!is.null(impute_method)) {
              # Imputation warnings are muted: across hundreds of synthetic
              # matrices they only repeat. The realised NA rate is reported in
              # `settings` instead. Warnings on the real matrix, raised in the
              # main pipeline, are unaffected.
              sim_data <- suppressWarnings(groupwise_imputation_fast(
                sim_data,
                group_labels,
                method = impute_method,
                verbose = FALSE,
                knn_k = knn_k
              ))
              # Same downshift as the module for cells imputation left NA:
              # normal with mean (matrix min - 1) and SD 0.3.
              still_na <- which(is.na(sim_data))
              if (length(still_na) > 0) {
                sim_data[still_na] <- stats::rnorm(
                  length(still_na),
                  mean = min(sim_data, na.rm = TRUE) - 1,
                  sd = 0.3
                )
              }
            }
          }

          is_de <- logical(n_proteins)
          is_de[de_idx] <- TRUE

          cfit <- limma::contrasts.fit(limma::lmFit(sim_data, design), cm)
          # Drop proteins that cannot be tested (NA coefficient, non-finite
          # sigma or no residual df; under trend also non-finite Amean) before
          # eBayes. They stay in the power denominator: a spiked protein that
          # cannot be tested counts as a miss.
          estimable <- is.finite(cfit$sigma) &
            !is.na(cfit$coefficients[, 1]) &
            cfit$df.residual > 0
          if (trend) {
            estimable <- estimable & is.finite(cfit$Amean)
          }
          if (!all(estimable)) {
            cfit <- cfit[estimable, ]
            is_de <- is_de[estimable]
          }

          sim_fit <- limma::eBayes(cfit, trend = trend)
          adj <- stats::p.adjust(sim_fit$p.value[, 1], method = "BH")
          called <- adj <= fdr_cutoff

          c(
            power = sum(called & is_de) / num_de,
            # Realised false discovery proportion among the calls (0 when
            # nothing is called): a check that BH holds its level here.
            fdp = if (sum(called) == 0L) {
              0
            } else {
              sum(called & !is_de) / sum(called)
            },
            miss = miss_rate
          )
        },
        numeric(3)
      )

      data.frame(
        comparison = cf,
        True_LFC = true_lfc,
        Power = mean(reps["power", ]),
        Power_SE = stats::sd(reps["power", ]) / sqrt(n_sim),
        FDP = mean(reps["fdp", ]),
        Missing_Rate = mean(reps["miss", ])
      )
    }

    if (identical(search, "grid")) {
      return(purrr::map_dfr(lfc_grid, eval_point))
    }

    # Bisection over [min, max] of lfc_grid. Power is monotone in the true
    # effect, so the target crossing is located in ~log2(range / tol)
    # evaluations instead of a full grid scan. This matters with simulated
    # missingness, where lmFit falls back to a much slower per-row fit. If the
    # bracket does not contain the target power, only its two endpoints are
    # evaluated and returned.
    lo <- min(lfc_grid)
    hi <- max(lfc_grid)
    visited <- list(eval_point(lo), eval_point(hi))

    if (
      visited[[1]]$Power < target_power && visited[[2]]$Power >= target_power
    ) {
      for (it in seq_len(bisect_iter)) {
        if ((hi - lo) < bisect_tol) {
          break
        }
        mid <- (lo + hi) / 2
        point <- eval_point(mid)
        visited[[length(visited) + 1L]] <- point
        if (point$Power < target_power) {
          lo <- mid
        } else {
          hi <- mid
        }
      }
    }
    dplyr::bind_rows(visited) |> dplyr::arrange(True_LFC)
  })

  mdd <- curve |>
    dplyr::group_by(comparison) |>
    dplyr::group_modify(function(d, k) {
      d <- d[order(d$True_LFC), ]
      # Monte Carlo noise can make the curve locally non-monotone; true power
      # is monotone in the effect, so enforce it (cummax) before interpolating
      # linearly to the target power.
      pw <- cummax(d$Power)
      if (pw[1] >= target_power) {
        return(data.frame(
          MDD_Log2FC = d$True_LFC[1],
          note = "target power already reached at the smallest LFC tested"
        ))
      }
      if (max(pw) < target_power) {
        return(data.frame(
          MDD_Log2FC = NA_real_,
          note = "target power not reached within the tested LFC range"
        ))
      }
      keep <- !duplicated(pw)
      data.frame(
        MDD_Log2FC = stats::approx(
          pw[keep],
          d$True_LFC[keep],
          xout = target_power
        )$y,
        note = NA_character_
      )
    }) |>
    dplyr::ungroup()

  list(
    curve = curve,
    mdd = mdd,
    settings = list(
      pi1 = pi1,
      fdr_cutoff = fdr_cutoff,
      target_power = target_power,
      n_sim = n_sim,
      n_proteins = n_proteins,
      n_samples = n_samples,
      trend = trend,
      seed = seed,
      s2_prior_median = stats::median(s2_prior),
      df_prior = stats::median(df_prior),
      missingness = !is.null(miss_model),
      impute_method = impute_method,
      knn_k = if (identical(impute_method, "knn")) knn_k else NULL,
      realised_missing = mean(curve$Missing_Rate),
      target_missing = if (is.null(miss_model)) {
        NA_real_
      } else {
        miss_model$overall_rate
      }
    )
  )
}

#' Prospective MDD as a function of replicates per group
#'
#' Rebuilds a balanced design at each replicate count and reruns
#' `simulate_pipeline_mdd()`. The variance prior used to generate the data
#' (s0^2, d0) stays at its estimate from the observed design: it is treated
#' as a known property of the assay, independent of sample size, and its own
#' estimation uncertainty is not propagated. eBayes is re-run on every
#' simulated dataset, so shrinkage is re-estimated at each replicate count.
#'
#' @param n_grid Replicates per group to evaluate.
#' @param ... Passed to `simulate_pipeline_mdd()`.
simulate_mdd_by_replicates <- function(
  contrast_fit,
  design,
  contrast_matrix,
  n_grid = c(3, 4, 5, 6, 8, 10, 12, 15),
  progress = NULL,
  ...
) {
  groups <- colnames(design)
  # Contrast weights are defined over groups, not samples, so they apply
  # unchanged at any replicate count. Reusing them (rather than re-parsing
  # labels) keeps free-form condition names working.
  contrast_n <- contrast_matrix[groups, , drop = FALSE]

  purrr::map_dfr(sort(unique(n_grid)), function(n) {
    labels_n <- rep(groups, each = n)
    design_n <- stats::model.matrix(
      ~ 0 + factor(labels_n, levels = groups)
    )
    colnames(design_n) <- groups

    sim <- simulate_pipeline_mdd(
      contrast_fit = contrast_fit,
      design = design_n,
      contrast_matrix = contrast_n,
      group_labels = labels_n,
      progress = progress,
      ...
    )
    sim$mdd |>
      dplyr::mutate(
        n_per_group = n,
        n_samples = n * length(groups),
        realised_missing = sim$settings$realised_missing
      )
  })
}

# ── Free-form condition names in contrasts ──────────────────────────────────
#
# Condition names are free text (spaces, operators, regex metacharacters),
# but limma::makeContrasts() parses a contrast as an R expression and accepts
# only syntactic level names. A contrast is therefore resolved against
# syntactic aliases (grp_1, grp_2, ...) and the weight matrix is relabelled
# with the user's names. Nothing downstream sees an alias, and no step
# recovers a group by pattern-matching a contrast label.

#' All ordered condition pairs, with the label shown in the contrast selector
contrast_pair_labels <- function(conditions) {
  conditions <- unique(as.character(conditions))
  pairs <- expand.grid(
    group_a = conditions,
    group_b = conditions,
    stringsAsFactors = FALSE
  )
  pairs <- pairs[pairs$group_a != pairs$group_b, , drop = FALSE]
  # " vs " rather than "-": condition names often contain a hyphen, which
  # would make a label such as "KO-1-WT" ambiguous.
  pairs$label <- paste0(pairs$group_a, " vs ", pairs$group_b)
  rownames(pairs) <- NULL
  pairs
}

#' Rewrite a typed contrast in terms of condition aliases
#'
#' Single left-to-right pass with literal (never regex) matching, longest
#' condition first, so a name that contains another name, an operator or an
#' alias-like string is still replaced as a whole and never re-scanned.
alias_contrast_expression <- function(expr, aliases) {
  conds <- names(aliases)[order(nchar(names(aliases)), decreasing = TRUE)]
  out <- character(0)
  while (nzchar(expr)) {
    hit <- conds[startsWith(expr, conds)][1]
    if (is.na(hit)) {
      out <- c(out, substr(expr, 1, 1))
      expr <- substring(expr, 2)
    } else {
      out <- c(out, aliases[[hit]])
      expr <- substring(expr, nchar(hit) + 1)
    }
  }
  paste(out, collapse = "")
}

#' Contrast matrix for arbitrary condition names
#'
#' Drop-in replacement for `limma::makeContrasts(contrasts =, levels =)`.
#' A contrast that is exactly one of the `A vs B` pair labels is resolved by
#' lookup to weights +1 (A) and -1 (B), so its logFC is A - B. Anything else
#' (e.g. `(A+B)/2-C`, `A-B`) is evaluated as an arithmetic expression over
#' the condition names. Only + - * / and parentheses are allowed, so typed
#' text cannot run arbitrary R code.
#'
#' @param contrasts Contrast labels as selected or typed by the user.
#' @param conditions Condition names; become the row names (design columns).
#' @return Numeric matrix, conditions x contrasts, named with the user's text.
build_contrast_matrix <- function(contrasts, conditions) {
  conditions <- unique(as.character(conditions))
  contrasts <- unique(as.character(contrasts))
  if (anyNA(conditions) || any(!nzchar(conditions))) {
    stop("Condition names cannot be empty.", call. = FALSE)
  }

  n <- length(conditions)
  alias_names <- sprintf("grp_%d", seq_len(n))
  # Parenthesised so an alias can never fuse with neighbouring characters.
  aliases <- setNames(sprintf("(%s)", alias_names), conditions)
  units <- diag(n)
  alias_env <- setNames(
    lapply(seq_len(n), function(i) units[, i]),
    alias_names
  )
  allowed <- c(alias_names, "+", "-", "*", "/", "(")
  pairs <- contrast_pair_labels(conditions)

  weights <- lapply(contrasts, function(label) {
    hit <- match(label, pairs$label)
    expr <- if (!is.na(hit)) {
      paste0(aliases[[pairs$group_a[hit]]], "-", aliases[[pairs$group_b[hit]]])
    } else {
      alias_contrast_expression(label, aliases)
    }
    w <- tryCatch(
      {
        parsed <- parse(text = expr, keep.source = FALSE)
        if (length(parsed) != 1L || !all(all.names(parsed) %in% allowed)) {
          stop("not a contrast")
        }
        eval(parsed[[1]], alias_env, baseenv())
      },
      error = function(e) NULL
    )
    if (!is.numeric(w) || length(w) != n || !all(is.finite(w)) || all(w == 0)) {
      stop(
        sprintf(
          "Could not interpret contrast '%s'. Write it as <condition> vs <condition>, with the condition names exactly as typed in the metadata table (%s).",
          label,
          paste(sprintf("'%s'", conditions), collapse = ", ")
        ),
        call. = FALSE
      )
    }
    w
  })

  matrix(
    unlist(weights),
    nrow = n,
    dimnames = list(Levels = conditions, Contrasts = contrasts)
  )
}

#' The two groups of each pairwise contrast, read off the contrast weights
#'
#' `group_a` has weight +1 and `group_b` weight -1; both are NA for contrasts
#' that are not a plain A - B.
contrast_group_table <- function(contrast_matrix) {
  side <- function(value) {
    vapply(
      seq_len(ncol(contrast_matrix)),
      function(j) {
        w <- contrast_matrix[, j]
        hit <- which(w == value)
        if (length(hit) == 1L && sum(w != 0) == 2L) {
          rownames(contrast_matrix)[hit]
        } else {
          NA_character_
        }
      },
      character(1)
    )
  }
  tibble::tibble(
    comparison = colnames(contrast_matrix),
    group_a = side(1),
    group_b = side(-1)
  )
}

# ── SAM: Significance Analysis of Microarrays (Tusher et al. 2001) ──────────
#
# Implemented here rather than through the `samr` package, which accepts only
# fixed response types (no arbitrary contrast weights), KNN-imputes every
# missing value itself and returns formatted character tables per delta. The
# algorithm follows the paper, generalised to run on the same contrast matrix
# and the same (possibly NA-containing) matrix as limma.
#
# Statistic for protein i, with w_g the contrast weight of group g, n_g its
# number of observed values, K the number of groups with non-zero weight and
# n the sum of their n_g:
#
#   d(i) = r(i) / (s(i) + s0)                                        [Eq. 1]
#   r(i) = sum_g w_g * mean_g(i)             (= mean_I - mean_U for A vs B)
#   s(i) = sqrt( sum_g(w_g^2 / n_g) * pooled within-group SS / (n - K) )
#                                            (= Eq. 2 for A vs B)
#
# Steps (sam_contrast):
#   1. s0 minimises the coefficient of variation of d(i) across windows of
#      s(i), so that the spread of d does not depend on s.
#   2. The sample labels of the groups in the contrast are permuted; the mean
#      of the sorted permuted d gives the expected order statistics dE(i).
#   3. A protein is called when |d(i) - dE(i)| exceeds delta.
#   4. FDR(delta) = permuted d beyond the resulting cutoffs (the estimated
#      false calls) / proteins called.
#
# Differences from limma to keep in mind when comparing results:
#   - the variance is pooled over the groups in the contrast only, not over
#     every group of the design;
#   - s0 is one constant added to every s(i); there is no empirical Bayes
#     shrinkage of the variances;
#   - significance comes from label permutations, so it is limited by the
#     number of distinct labellings when replicates are few.

#' Numerator r and scatter s of the relative difference, for many labellings
#'
#' Matrix products evaluate all labellings at once. Missing values are
#' handled per protein: n_g, the group means and the within-group SS use the
#' observed values only.
#'
#' @param x0 Row-centred matrix (proteins x samples) with NA replaced by 0.
#' @param x0sq `x0^2`.
#' @param obs 1 where a value was observed, 0 where it was missing.
#' @param labs Character matrix, samples x labellings, of group labels.
#' @param w Named non-zero contrast weights (names = group labels).
#' @return List of `r` and `s`, proteins x labellings; NA where a group has no
#'   observed value or no residual degree of freedom is left.
sam_stat_components <- function(x0, x0sq, obs, labs, w) {
  num <- 0
  ss <- 0
  inv_n <- 0
  n_tot <- 0
  ok <- TRUE
  for (g in names(w)) {
    ind <- (labs == g) * 1
    n_g <- obs %*% ind
    sum_g <- x0 %*% ind
    mean_g <- sum_g / n_g
    num <- num + w[[g]] * mean_g
    ss <- ss + (x0sq %*% ind - sum_g * mean_g)
    inv_n <- inv_n + w[[g]]^2 / n_g
    n_tot <- n_tot + n_g
    ok <- ok & n_g >= 1
  }
  df <- n_tot - length(w)
  s <- sqrt(inv_n * pmax(ss, 0) / df)
  bad <- !ok | df < 1
  num[bad] <- NA_real_
  s[bad] <- NA_real_
  list(r = num, s = s)
}

#' Exchangeability factor s0 (Tusher et al. 2001)
#'
#' Candidates are 0 and the 5 %, 10 %, ..., 100 % quantiles of s. For each,
#' d = r / (s + s0) is split into 100 quantile windows of s and the MAD of d
#' is taken per window; the candidate with the smallest coefficient of
#' variation of those MADs wins, i.e. the one that makes the spread of d
#' least dependent on s. With fewer than 500 proteins the windows are too
#' thin, so the 5th percentile of s is used (the same fallback as samr).
#' Proteins with non-finite r or s, or s = 0, are ignored; 0 is returned if
#' none remain.
sam_estimate_s0 <- function(r, s, s0_perc = seq(0, 1, by = 0.05)) {
  keep <- is.finite(r) & is.finite(s) & s > 0
  r <- r[keep]
  s <- s[keep]
  if (length(s) == 0) {
    return(0)
  }
  if (length(s) < 500) {
    return(unname(stats::quantile(s, 0.05)))
  }
  breaks <- unique(stats::quantile(s, seq(0, 1, length.out = 101)))
  window <- cut(s, breaks, labels = FALSE, include.lowest = TRUE)
  candidates <- unname(stats::quantile(s, s0_perc))
  candidates[s0_perc == 0] <- 0
  cv <- vapply(
    candidates,
    function(s0) {
      mads <- tapply(r / (s + s0), window, stats::mad)
      stats::sd(mads) / mean(mads)
    },
    numeric(1)
  )
  candidates[which.min(cv)]
}

#' Sample labellings for the SAM null distribution
#'
#' Every distinct split is enumerated when a two-group contrast has no more
#' of them than `n_perm` (the observed labelling is one of them); otherwise
#' `n_perm` random permutations are drawn independently, so repeats and the
#' observed labelling can occur.
#'
#' With `block`, labels are only shuffled among samples of the same block, so
#' every labelling keeps the observed number of samples of each group in each
#' block. These are the "balanced" permutations of Tusher et al. (2001), who
#' kept two samples of each cell line in each permuted group.
#'
#' @param lab Group label of each sample.
#' @param n_perm Number of labellings wanted.
#' @param block Optional block (e.g. batch) of each sample.
#' @return Character matrix, samples x labellings, with attributes `complete`
#'   and `n_distinct` (number of distinct labellings that exist).
sam_labellings <- function(lab, n_perm, block = NULL) {
  m <- length(lab)
  grp <- unique(lab)
  block <- if (is.null(block)) rep("1", m) else as.character(block)
  block[is.na(block)] <- "NA"
  strata <- unname(split(seq_len(m), block))
  n_distinct <- exp(sum(vapply(
    strata,
    function(ix) lfactorial(length(ix)) - sum(lfactorial(table(lab[ix]))),
    numeric(1)
  )))
  if (is.finite(n_distinct) && n_distinct < 1e15) {
    n_distinct <- round(n_distinct)
  }
  if (length(grp) == 2 && n_distinct <= n_perm) {
    # Per block: every choice of which samples carry the first label.
    splits <- lapply(strata, function(ix) {
      k <- sum(lab[ix] == grp[1])
      choice <- utils::combn(length(ix), k)
      matrix(ix[choice], nrow = k, ncol = ncol(choice))
    })
    pick <- expand.grid(lapply(splits, function(sp) seq_len(ncol(sp))))
    labs <- matrix(grp[2], nrow = m, ncol = nrow(pick))
    for (j in seq_len(nrow(pick))) {
      first <- unlist(Map(function(sp, col) sp[, col], splits, pick[j, ]))
      labs[first, j] <- grp[1]
    }
    complete <- TRUE
  } else {
    labs <- vapply(
      seq_len(n_perm),
      function(i) {
        out <- lab
        for (ix in strata) {
          out[ix] <- lab[ix][sample.int(length(ix))]
        }
        out
      },
      character(m)
    )
    labs <- matrix(labs, nrow = m)
    complete <- FALSE
  }
  attr(labs, "complete") <- complete
  attr(labs, "n_distinct") <- n_distinct
  labs
}

#' SAM for one contrast
#'
#' @param x Numeric matrix, proteins x samples, log2 scale; NAs allowed.
#' @param groups Group label of each column of `x`.
#' @param weights Named contrast weights over the groups (must sum to zero).
#'   Only samples of groups with a non-zero weight are used and permuted.
#' @param n_perm Number of label permutations.
#' @param block Optional block (e.g. batch) of each column of `x`. Labels are
#'   then permuted within blocks only. Ignored, with `blocked = FALSE` in the
#'   summary, when the samples of the contrast share one block or when block
#'   and group are confounded so that no within-block permutation exists.
#' @param s0 Fixed exchangeability factor; `NULL` estimates it (see
#'   `sam_estimate_s0()`), or takes the `s0_perc` quantile of s when given.
#' @param fdr_method `"samr"`: pi0 x median number of falsely called proteins
#'   (the estimator of the later SAM software). `"tusher"`: mean number of
#'   falsely called proteins, no pi0, exactly as in the 2001 paper.
#' @param fdr Target FDR used to pick delta when `delta` is `NULL`.
#' @param delta Manual threshold on |d - dE|; overrides `fdr`.
#' @param max_grid Maximum number of delta values the FDR is evaluated at.
#' @return List: `table` (one row per protein), `delta_table` (delta, cutoffs,
#'   called, falsely called, FDR) and `summary` (one row describing the run).
#'   In `table`: `logFC` = r, `SE` = s (without s0), `d`, `d_expected` = dE,
#'   `P.Value` (pooled permutation p-value), `q.value` (lowest FDR at which
#'   the protein is called), `sam_delta` (largest delta at which it is still
#'   called) and `sam_called`. Proteins that cannot be tested (a group with
#'   no observed value, or no residual df) have NA statistics.
sam_contrast <- function(
  x,
  groups,
  weights,
  n_perm = 1000,
  block = NULL,
  s0 = NULL,
  s0_perc = NULL,
  fdr_method = c("samr", "tusher"),
  fdr = 0.05,
  delta = NULL,
  max_grid = 2000
) {
  fdr_method <- match.arg(fdr_method)
  x <- as.matrix(x)
  groups <- as.character(groups)
  w <- weights[weights != 0]
  if (length(w) < 2 || abs(sum(w)) > 1e-8) {
    stop(
      "SAM needs a contrast between groups (weights summing to zero).",
      call. = FALSE
    )
  }
  ids <- rownames(x)
  if (is.null(ids)) {
    ids <- as.character(seq_len(nrow(x)))
  }

  cols <- which(groups %in% names(w))
  lab <- groups[cols]
  xc <- x[, cols, drop = FALSE]
  # Row-centring changes neither a zero-sum contrast nor the within-group SS,
  # and keeps sum(x^2) - sum(x)^2 / n numerically stable at log2 intensities.
  # NAs are then set to 0 and tracked in `obs`.
  xc <- xc - rowMeans(xc, na.rm = TRUE)
  obs <- (!is.na(xc)) * 1
  xc[is.na(xc)] <- 0
  xsq <- xc^2

  observed <- sam_stat_components(xc, xsq, obs, matrix(lab, ncol = 1), w)
  r <- unname(drop(observed$r))
  s <- unname(drop(observed$s))
  # s0: fixed by the caller, a given quantile of the positive s, or estimated.
  # Computed once on the observed labelling and reused for every permutation.
  if (is.null(s0)) {
    s_pos <- s[is.finite(s) & s > 0]
    s0 <- if (!is.null(s0_perc) && length(s_pos) > 0) {
      unname(stats::quantile(s_pos, s0_perc))
    } else {
      sam_estimate_s0(r, s)
    }
  }
  d <- r / (s + s0)
  tested <- is.finite(d)
  p <- sum(tested)
  if (p < 2) {
    stop("SAM: fewer than two proteins could be tested.", call. = FALSE)
  }

  # ── Null distribution: order statistics of d under permuted labels ───────
  blocked <- !is.null(block) && length(unique(block[cols])) > 1
  labs <- sam_labellings(lab, n_perm, if (blocked) block[cols])
  if (blocked && attr(labs, "n_distinct") < 2) {
    # Block confounded with group: only the observed labelling is balanced,
    # so fall back to unrestricted permutations.
    blocked <- FALSE
    labs <- sam_labellings(lab, n_perm)
  }
  xt <- xc[tested, , drop = FALSE]
  xt_sq <- xsq[tested, , drop = FALSE]
  obs_t <- obs[tested, , drop = FALSE]
  # Sorted d of one labelling. A permutation can leave a protein with missing
  # values untestable, so its order statistics are interpolated back to
  # length p (exact when nothing is missing).
  order_stats <- function(v) {
    v <- sort(v)
    if (length(v) == p) {
      v
    } else if (length(v) >= 2) {
      stats::approx(
        seq(0, 1, length.out = length(v)),
        v,
        xout = seq(0, 1, length.out = p)
      )$y
    } else {
      rep(NA_real_, p)
    }
  }
  n_lab <- ncol(labs)
  d_perm <- matrix(NA_real_, nrow = p, ncol = n_lab)
  # Labellings are processed in chunks of about 2e6 cells to bound memory.
  chunk <- max(1L, floor(2e6 / p))
  for (start in seq(1L, n_lab, by = chunk)) {
    jj <- start:min(n_lab, start + chunk - 1L)
    perm <- sam_stat_components(xt, xt_sq, obs_t, labs[, jj, drop = FALSE], w)
    dp <- perm$r / (perm$s + s0)
    dp[!is.finite(dp)] <- NA_real_
    d_perm[, jj] <- vapply(
      seq_along(jj),
      function(k) order_stats(dp[, k]),
      numeric(p)
    )
  }
  d_perm <- d_perm[, !is.na(d_perm[1, ]), drop = FALSE]
  n_used <- ncol(d_perm)
  if (n_used < 2) {
    stop("SAM: too few usable permutations.", call. = FALSE)
  }

  ord <- order(d[tested])
  d_sorted <- d[tested][ord]
  # dE(i): mean over labellings of the i-th smallest permuted d.
  d_exp <- rowMeans(d_perm)

  # Two-sided permutation p-value against a null pooled over all proteins and
  # labellings: #{|d*| >= |d(i)|} / (p * labellings), with a floor of one
  # count. Pooling assumes d has the same null distribution for every protein.
  # The (1 - 1e-10) factor makes floating-point ties count as >=.
  abs_null <- sort(abs(d_perm))
  n_ge <- length(abs_null) -
    findInterval(abs(d_sorted) * (1 - 1e-10), abs_null, left.open = TRUE)
  p_value <- pmax(n_ge, 1) / length(abs_null)

  # pi0, the share of true nulls, as in samr: observed d inside the
  # interquartile range of the permuted d, over the 50 % expected there under
  # the null; capped at 1.
  null_q <- stats::quantile(d_perm, c(0.25, 0.75))
  pi0 <- min(1, sum(d_sorted > null_q[1] & d_sorted < null_q[2]) / (0.5 * p))

  # ── Delta: largest threshold at which each protein is still called ───────
  # On each side of dE = 0, moving outwards, SAM calls the first protein
  # whose distance from the d = dE line exceeds delta and every protein
  # beyond it. A protein's own threshold is therefore the running maximum of
  # that distance from the centre out to it. The two sides are handled
  # separately, so the cutoffs on d need not be symmetric.
  dist <- d_sorted - d_exp
  up <- d_exp >= 0
  delta_i <- numeric(p)
  if (any(up)) {
    delta_i[up] <- cummax(dist[up])
  }
  if (any(!up)) {
    delta_i[!up] <- rev(cummax(rev(-dist[!up])))
  }

  # Deltas at which the FDR is evaluated: every distinct delta_i.
  grid <- sort(unique(delta_i[delta_i >= 0]))
  if (length(grid) > max_grid) {
    # Above max_grid values: keep the largest max_grid / 4 deltas (the
    # strongest calls) in full and thin the rest evenly.
    n_top <- max_grid %/% 4
    n_rest <- length(grid) - n_top
    grid <- grid[unique(c(
      round(seq(1, n_rest, length.out = max_grid - n_top)),
      (n_rest + 1):length(grid)
    ))]
  }
  if (!is.null(delta)) {
    grid <- sort(unique(c(grid, delta)))
  }
  if (length(grid) == 0) {
    grid <- 0
  }

  delta_up <- delta_i[up]
  delta_lo <- rev(delta_i[!up])
  n_up <- length(delta_up) - findInterval(grid, delta_up, left.open = TRUE)
  n_lo <- length(delta_lo) - findInterval(grid, delta_lo, left.open = TRUE)
  # Horizontal cutoffs: smallest d called up, least negative d called down.
  cut_up <- ifelse(n_up > 0, d_sorted[pmin(p - n_up + 1, p)], Inf)
  cut_lo <- ifelse(n_lo > 0, d_sorted[pmax(n_lo, 1)], -Inf)
  n_called <- n_up + n_lo

  # False calls per labelling and delta: permuted d at or beyond the cutoffs.
  # Their expectation is the mean over labellings ("tusher") or pi0 times the
  # median ("samr"); FDR = expected false calls / proteins called, capped at 1.
  false_calls <- matrix(
    unlist(lapply(seq_len(n_used), function(b) {
      (p - findInterval(cut_up, d_perm[, b], left.open = TRUE)) +
        findInterval(cut_lo, d_perm[, b])
    })),
    nrow = length(grid)
  )
  n_false <- if (fdr_method == "tusher") {
    rowMeans(false_calls)
  } else {
    pi0 * apply(false_calls, 1, stats::median)
  }
  fdr_grid <- ifelse(n_called > 0, pmin(1, n_false / n_called), NA_real_)

  # q-value: lowest FDR over all deltas at which the protein is called
  # (delta <= delta_i).
  q_grid <- cummin(ifelse(is.na(fdr_grid), Inf, fdr_grid))
  k <- findInterval(delta_i, grid)
  q_value <- ifelse(k >= 1, pmin(1, q_grid[pmax(k, 1)]), 1)

  # Automatic: the smallest delta whose FDR is within the target, i.e. the
  # most calls at that FDR. Manual: the given delta; its FDR is reported but
  # not controlled.
  if (is.null(delta)) {
    hit <- which(q_grid <= fdr)
    sel <- if (length(hit) > 0) hit[1] else NA_integer_
    called <- (k >= 1) & (q_value <= fdr)
  } else {
    sel <- match(delta, grid)
    called <- delta_i >= delta
  }

  unsort <- function(v) {
    out <- rep(NA, length(d))
    out[which(tested)[ord]] <- v
    out
  }
  delta_table <- data.frame(
    delta = grid,
    cut_up = cut_up,
    cut_down = cut_lo,
    n_called = n_called,
    n_false = n_false,
    FDR = fdr_grid
  )
  list(
    table = data.frame(
      Protein = ids,
      logFC = r,
      AveExpr = unname(rowMeans(x, na.rm = TRUE)),
      d = d,
      d_expected = unsort(d_exp),
      SE = s,
      s0 = s0,
      P.Value = unsort(p_value),
      q.value = unsort(q_value),
      sam_delta = unsort(delta_i),
      sam_called = unsort(called),
      stringsAsFactors = FALSE
    ),
    delta_table = delta_table,
    summary = data.frame(
      s0 = s0,
      pi0 = pi0,
      n_tested = p,
      n_perm = n_used,
      complete_enumeration = isTRUE(attr(labs, "complete")),
      n_distinct_labellings = attr(labs, "n_distinct"),
      blocked = blocked,
      fdr_method = fdr_method,
      delta = if (is.na(sel)) NA_real_ else grid[sel],
      cut_up = if (is.na(sel)) NA_real_ else cut_up[sel],
      cut_down = if (is.na(sel)) NA_real_ else cut_lo[sel],
      n_called = if (is.na(sel)) 0 else n_called[sel],
      n_false = if (is.na(sel)) NA_real_ else n_false[sel],
      FDR = if (is.na(sel)) NA_real_ else fdr_grid[sel]
    )
  )
}

#' SAM for every column of a contrast matrix
#'
#' @param mat Proteins x samples matrix (log2), as passed to `lmFit()`.
#' @param group_labels Condition of each column of `mat`.
#' @param contrast_matrix Conditions x contrasts, from `build_contrast_matrix()`.
#' @param s0_mode `"auto"` (minimise the CV of d), `"percentile"` (the
#'   `s0_perc` quantile of s) or `"zero"` (ordinary t statistic).
#' @param seed Seed for the label permutations, set once before the first
#'   contrast (the global RNG state is not restored); `NULL` leaves the RNG
#'   alone.
#' @param ... Passed to `sam_contrast()` (`n_perm`, `block`, `fdr_method`,
#'   `fdr`, `delta`).
#' @return List of `results` (long table, one row per protein and contrast,
#'   in the layout of the limma results), `summary` and `delta_table`.
run_sam <- function(
  mat,
  group_labels,
  contrast_matrix,
  s0_mode = c("auto", "percentile", "zero"),
  s0_perc = 0.05,
  seed = NULL,
  ...
) {
  s0_mode <- match.arg(s0_mode)
  if (!is.null(seed)) {
    set.seed(seed)
  }
  fits <- lapply(colnames(contrast_matrix), function(cf) {
    fit <- sam_contrast(
      mat,
      group_labels,
      contrast_matrix[, cf],
      s0 = if (s0_mode == "zero") 0 else NULL,
      s0_perc = if (s0_mode == "percentile") s0_perc else NULL,
      ...
    )
    lapply(fit, function(part) cbind(part, comparison = cf))
  })
  bind <- function(part) {
    out <- do.call(rbind, lapply(fits, `[[`, part))
    rownames(out) <- NULL
    out
  }
  list(
    results = tibble::as_tibble(bind("table")),
    summary = bind("summary"),
    delta_table = bind("delta_table")
  )
}

#' Columns whose role differs between the limma and the SAM result tables
#'
#' Downstream tables and plots ask this instead of hard-coding limma names.
stat_result_columns <- function(lr) {
  if ("q.value" %in% names(lr)) {
    list(
      method = "sam",
      label = "SAM",
      score = "d",
      fdr = "q.value",
      volcano_y = "P.Value",
      volcano_lab = "(permutation p-value)"
    )
  } else {
    list(
      method = "limma",
      label = "limma",
      score = "t",
      fdr = "adj.P.Val",
      volcano_y = "adj.P.Val",
      volcano_lab = "(adj. p-value)"
    )
  }
}

sam_status_colors <- c(
  "Decreased" = "steelblue",
  "Not significant" = "grey60",
  "Increased" = "firebrick"
)

# SAM plot: observed vs expected relative difference, with the delta band
sam_qq_plot <- function(
  lr,
  sam_summary,
  ncol = 2L,
  font_size = 16,
  base_theme = ggplot2::theme_bw(base_size = font_size)
) {
  lr <- lr[!is.na(lr$d) & !is.na(lr$d_expected), , drop = FALSE]
  band <- sam_summary[is.finite(sam_summary$delta), , drop = FALSE]
  band <- rbind(
    data.frame(comparison = band$comparison, intercept = band$delta),
    data.frame(comparison = band$comparison, intercept = -band$delta)
  )
  ggplot(lr, aes(x = d_expected, y = d)) +
    geom_point(aes(color = status), alpha = 0.4) +
    geom_abline(slope = 1, intercept = 0) +
    geom_abline(
      data = band,
      aes(slope = 1, intercept = intercept),
      linetype = "dashed",
      color = "grey40"
    ) +
    scale_color_manual(values = sam_status_colors) +
    guides(color = guide_legend(override.aes = list(alpha = 1, size = 3))) +
    facet_wrap(~comparison, scales = "free", ncol = ncol) +
    base_theme +
    labs(
      x = "Expected relative difference *d<sub>E</sub>(i)*",
      y = "Observed relative difference *d(i)*"
    ) +
    theme(
      text = element_text(size = font_size),
      strip.text = element_text(face = "bold"),
      strip.background = element_blank(),
      legend.position = "bottom",
      legend.title = element_blank(),
      axis.title.y = element_markdown(face = "bold", color = "black"),
      axis.title.x = element_markdown(face = "bold", color = "black"),
      axis.text = element_text(face = "bold", color = "black")
    )
}

#' Relative difference d(i) against the gene-specific scatter s(i)
sam_scatter_plot <- function(lr) {
  lr <- lr[!is.na(lr$d), , drop = FALSE]
  ggplot(lr, aes(x = SE, y = d)) +
    geom_point(aes(color = status), alpha = 0.4) +
    geom_hline(yintercept = 0, color = "grey40") +
    scale_color_manual(values = sam_status_colors) +
    guides(color = guide_legend(override.aes = list(alpha = 1, size = 3))) +
    facet_wrap(~comparison, scales = "free", ncol = 2) +
    theme_bw() +
    labs(x = "Gene-specific scatter s(i)", y = "Relative difference d(i)") +
    theme(
      text = element_text(size = 16),
      strip.text = element_text(face = "bold"),
      strip.background = element_blank(),
      legend.position = "bottom",
      legend.title = element_blank(),
      axis.title = element_text(face = "bold", color = "black"),
      axis.text = element_text(face = "bold", color = "black")
    )
}

# Byte-compiled copies of the helpers called by the server.
compute_cv_mtx_fast <- compiler::cmpfun(compute_cv_mtx)
groupwise_imputation_fast <- compiler::cmpfun(groupwise_imputation)
extract_power_stats_fast <- compiler::cmpfun(extract_power_stats)

# ── Protein-ID resolution helpers (shared by enrichment & STRING) ───────────

is_uniprot_accession <- function(x) {
  grepl(
    "^[OPQ][0-9][A-Z0-9]{3}[0-9](-[0-9]+)?$|^[A-NR-Z][0-9]([A-Z][A-Z0-9]{2}[0-9]){1,2}(-[0-9]+)?$",
    x
  )
}

extract_uniprot_lookup_id <- function(protein_ids) {
  first_id <- str_extract(protein_ids, "^[^;,]+")
  first_id <- ifelse(is.na(first_id) | first_id == "", protein_ids, first_id)
  # The hyphen keeps isoform accessions (sp|P12345-2|NAME_ORG) intact.
  acc <- str_extract(first_id, "(?<=\\|)[A-Za-z0-9-]+(?=\\|)")
  gene <- str_extract(first_id, "(?<=GN=)[A-Za-z0-9_]+")
  gene <- ifelse(
    is.na(gene),
    str_extract(first_id, "(?<=\\|)[A-Za-z0-9_]+(?=_)"),
    gene
  )
  lookup <- ifelse(!is.na(acc), acc, ifelse(!is.na(gene), gene, first_id))
  ifelse(is.na(lookup) | lookup == "", protein_ids, lookup)
}

# Canonical accession of an isoform accession (P12345-2 -> P12345). UniProt
# annotates GO terms on the canonical entry.
strip_uniprot_isoform <- function(x) sub("-[0-9]+$", "", x)

# ── limma run parameter log ─────────────────────────────────────────────────

#' Format the parameters of a limma run as a block for the session log
#'
#' The session log ("Download Log History") captures every `message()`, so
#' emitting this block once per successful run documents the run's settings.
#'
#' @param p Named list of run parameters; `NULL` entries are shown as "n/a" and
#'   vectors are collapsed with ", ".
#' @return Character vector of log lines.
format_limma_params_log <- function(p, method = "limma") {
  fmt <- function(x) {
    if (is.null(x) || length(x) == 0) {
      return("n/a")
    }
    paste(as.character(x), collapse = ", ")
  }
  labels <- c(
    input_file = "Input file",
    already_log2 = "Input already log2",
    n_samples = "Samples",
    samples_per_group = "Samples per condition",
    n_proteins_input = "Proteins in input",
    min_valid_pct = "Min. valid values per group (%)",
    n_proteins_filtered = "Proteins after valid-value filter",
    regression_method = "lmFit method",
    imputation = "Imputation",
    knn_k = "KNN k",
    downshift = "Downshift for all-NA cells",
    batch_correction = "Batch correction",
    normalization = "Normalization",
    design = "Design",
    contrasts = "Contrasts",
    ebayes_trend = "eBayes trend",
    n_trend_excluded = "Proteins excluded (unestimable, trend fit)",
    p_adjust = "P-value adjustment",
    sam_permutations = "SAM permutations (requested)",
    sam_permutations_used = "SAM permutations used per contrast",
    sam_permutation_scheme = "SAM permutation scheme per contrast",
    sam_s0_mode = "SAM s0 selection",
    sam_s0 = "SAM s0 per contrast",
    sam_pi0 = "SAM pi0 per contrast",
    sam_fdr_method = "SAM FDR estimator",
    sam_delta = "SAM delta per contrast",
    sam_seed = "SAM permutation seed",
    sig_fdr = "Significance FDR",
    sig_lfc = "Minimum |log2FC|",
    mdd_target_power = "Conditional MDD target power",
    limma_version = "limma version"
  )
  keys <- intersect(names(labels), names(p))
  width <- max(nchar(labels[keys]))
  header <- sprintf("=== PwrQuant %s parameters ===", method)
  c(
    header,
    sprintf(
      "  %-*s : %s",
      width,
      labels[keys],
      vapply(p[keys], fmt, character(1))
    ),
    strrep("=", nchar(header))
  )
}

#' Format the sample metadata assignment of a limma run for the session log
#'
#' @param meta Metadata of the analysed samples (Sample, Display_Name,
#'   Condition, Batch), one row per sample, in matrix column order.
#' @param excluded Samples removed from the analysis by the user.
#' @return Character vector of log lines: an aligned table plus the removed
#'   samples.
format_limma_metadata_log <- function(meta, excluded = character(0)) {
  cols <- intersect(
    c("Sample", "Display_Name", "Condition", "Batch"),
    names(meta)
  )
  tbl <- vapply(
    cols,
    function(col) as.character(meta[[col]]),
    character(nrow(meta))
  )
  tbl <- matrix(tbl, nrow = nrow(meta), dimnames = list(NULL, cols))
  tbl[is.na(tbl)] <- "NA"
  tbl <- rbind(cols, tbl)
  widths <- apply(nchar(tbl), 2, max)
  rows <- apply(tbl, 1, function(r) {
    trimws(
      paste(sprintf("%-*s", widths, r), collapse = "  "),
      which = "right"
    )
  })
  c(
    "=== PwrQuant sample metadata assignment ===",
    paste0("  ", rows),
    paste0(
      "  Removed samples : ",
      if (length(excluded) > 0) paste(excluded, collapse = ", ") else "none"
    ),
    "==========================================="
  )
}

# ── clusterProfiler GO enrichment (per-contrast enrichGO) helpers ───────────

# Bioconductor OrgDb (org.*) annotation packages offered for
# clusterProfiler::enrichGO(). Per row: NCBI taxon ID (also selects the STRING
# organism), OrgDb package, and the label shown in the organism dropdown.
# Extend this table to support more organisms.
pwrquant_orgdb_organisms <- data.frame(
  taxon = c(
    "9606",
    "10090",
    "10116",
    "7227",
    "7955",
    "6239",
    "559292",
    "3702",
    "9913",
    "9823",
    "9615",
    "9031",
    "9544",
    "9598",
    "8355",
    "7165",
    "83333",
    "386585",
    "36329",
    "246197"
  ),
  pkg = c(
    "org.Hs.eg.db",
    "org.Mm.eg.db",
    "org.Rn.eg.db",
    "org.Dm.eg.db",
    "org.Dr.eg.db",
    "org.Ce.eg.db",
    "org.Sc.sgd.db",
    "org.At.tair.db",
    "org.Bt.eg.db",
    "org.Ss.eg.db",
    "org.Cf.eg.db",
    "org.Gg.eg.db",
    "org.Mmu.eg.db",
    "org.Pt.eg.db",
    "org.Xl.eg.db",
    "org.Ag.eg.db",
    "org.EcK12.eg.db",
    "org.EcSakai.eg.db",
    "org.Pf.plasmo.db",
    "org.Mxanthus.db"
  ),
  label = c(
    "Homo sapiens (human)",
    "Mus musculus (mouse)",
    "Rattus norvegicus (rat)",
    "Drosophila melanogaster (fruit fly)",
    "Danio rerio (zebrafish)",
    "Caenorhabditis elegans (worm)",
    "Saccharomyces cerevisiae (yeast)",
    "Arabidopsis thaliana",
    "Bos taurus (cow)",
    "Sus scrofa (pig)",
    "Canis familiaris (dog)",
    "Gallus gallus (chicken)",
    "Macaca mulatta (rhesus)",
    "Pan troglodytes (chimpanzee)",
    "Xenopus laevis (frog)",
    "Anopheles gambiae (mosquito)",
    "Escherichia coli K-12",
    "Escherichia coli O157:H7 Sakai",
    "Plasmodium falciparum",
    "Myxococcus xanthus DK 1622"
  ),
  stringsAsFactors = FALSE
)

pwrquant_orgdb_choices <- setNames(
  pwrquant_orgdb_organisms$taxon,
  paste0(pwrquant_orgdb_organisms$label, " — ", pwrquant_orgdb_organisms$pkg)
)

pwrquant_orgdb_lookup <- c(
  setNames(pwrquant_orgdb_organisms$pkg, pwrquant_orgdb_organisms$taxon),
  "4932" = "org.Sc.sgd.db",
  "511145" = "org.EcK12.eg.db"
)

ensure_orgdb <- function(taxon_id) {
  taxon_id <- trimws(as.character(taxon_id))
  if (is.na(taxon_id) || !nzchar(taxon_id)) {
    taxon_id <- "9606"
  }
  # `[` rather than `[[`: an unknown name gives NA instead of an error, so
  # the informative message below is raised.
  pkg <- unname(pwrquant_orgdb_lookup[taxon_id])
  if (is.na(pkg)) {
    stop(
      "GO enrichment via clusterProfiler requires a Bioconductor OrgDb ",
      "annotation package, but taxon ",
      taxon_id,
      " is not in the supported ",
      "organism table. Supported taxa: ",
      paste(names(pwrquant_orgdb_lookup), collapse = ", "),
      ". Use one of these taxonomy IDs, or add the organism to ",
      "pwrquant_orgdb_lookup.",
      call. = FALSE
    )
  }
  if (!requireNamespace(pkg, quietly = TRUE)) {
    ok <- tryCatch(
      {
        # Install from the dated snapshot in proteOmni.lock (set by bootstrap.R)
        # when configured, so the OrgDb version is pinned like everything else.
        repos <- getOption("proteOmni.repos")
        if (is.null(repos)) {
          BiocManager::install(pkg, update = FALSE, ask = FALSE)
        } else {
          utils::install.packages(pkg, repos = repos)
        }
        requireNamespace(pkg, quietly = TRUE)
      },
      error = function(e) FALSE
    )
    if (!isTRUE(ok)) {
      stop(
        "Could not install the OrgDb package '",
        pkg,
        "' for taxon ",
        taxon_id,
        ". Check your internet connection and Bioconductor setup.",
        call. = FALSE
      )
    }
  }
  getExportedValue(pkg, pkg)
}

detect_go_keytype <- function(lookup_ids) {
  lookup_ids <- lookup_ids[!is.na(lookup_ids) & nzchar(lookup_ids)]
  if (length(lookup_ids) == 0) {
    return("SYMBOL")
  }
  if (mean(is_uniprot_accession(lookup_ids)) >= 0.5) "UNIPROT" else "SYMBOL"
}

# Maps IDs to keys of the OrgDb's `target` keytype, trying each of `sources`
# in turn for the IDs still unmapped. Returns a vector named by ID (NA where
# no source keytype contains it).
map_ids_to_orgdb_key <- function(ids, orgdb, sources, target) {
  map <- setNames(rep(NA_character_, length(ids)), ids)
  for (src in sources) {
    todo <- names(map)[is.na(map)]
    if (length(todo) == 0) {
      break
    }
    # Some OrgDbs advertise keytypes they cannot serve (org.Pf.plasmo.db lists
    # ENTREZID but errors on it), so a failing keytype is skipped.
    hits <- tryCatch(
      intersect(todo, AnnotationDbi::keys(orgdb, keytype = src)),
      error = function(e) character(0)
    )
    if (length(hits) == 0) {
      next
    }
    map[hits] <- if (identical(src, target)) {
      hits
    } else {
      tryCatch(
        as.character(suppressMessages(AnnotationDbi::mapIds(
          orgdb,
          keys = hits,
          column = target,
          keytype = src,
          multiVals = "first"
        ))),
        error = function(e) NA_character_
      )
    }
  }
  map
}

# App-wide cache of UniProt accession -> gene-identifier lookups, so the
# enrichment tabs query each accession once per R process.
.uniprot_gene_cache <- new.env(parent = emptyenv())

# Looks up gene identifiers for UniProt accessions through the UniProt REST
# API. Returns a long data.frame (id, candidate) with each accession's
# candidates in priority order: database cross-references first (TAIR locus,
# Entrez GeneID), then locus/ORF names, then gene names. `id` is the accession
# as supplied (isoform suffix kept). Throws if UniProt cannot be reached.
fetch_uniprot_gene_ids <- function(accessions, chunk_size = 300L) {
  accessions <- unique(accessions[!is.na(accessions) & nzchar(accessions)])
  empty <- data.frame(
    id = character(0),
    candidate = character(0),
    stringsAsFactors = FALSE
  )
  if (length(accessions) == 0) {
    return(empty)
  }
  base_acc <- sub("-[0-9]+$", "", accessions)
  missing <- setdiff(unique(base_acc), ls(.uniprot_gene_cache))
  chunks <- split(missing, ceiling(seq_along(missing) / chunk_size))
  split_field <- function(x) {
    x <- unlist(strsplit(x, "[; ]+"))
    x[!is.na(x) & nzchar(x)]
  }
  for (chunk in chunks) {
    resp <- httr::GET(
      "https://rest.uniprot.org/uniprotkb/accessions",
      query = list(
        accessions = paste(chunk, collapse = ","),
        fields = "accession,xref_tair,xref_geneid,gene_oln,gene_orf,gene_primary,gene_synonym",
        format = "tsv"
      ),
      httr::timeout(60)
    )
    if (httr::status_code(resp) != 200) {
      stop("UniProt returned HTTP ", httr::status_code(resp))
    }
    tbl <- utils::read.delim(
      text = httr::content(resp, as = "text", encoding = "UTF-8"),
      colClasses = "character",
      quote = "",
      check.names = FALSE
    )
    for (i in seq_len(nrow(tbl))) {
      cands <- split_field(unlist(tbl[i, -1], use.names = FALSE))
      # Locus names are often mixed case in UniProt (At5g10270) but upper case
      # in the OrgDb.
      assign(
        tbl[[1]][i],
        unique(c(cands, toupper(cands))),
        envir = .uniprot_gene_cache
      )
    }
    # Remember accessions UniProt does not know, so they are not re-queried.
    for (acc in setdiff(chunk, tbl[[1]])) {
      assign(acc, character(0), envir = .uniprot_gene_cache)
    }
  }
  per_acc <- lapply(seq_along(accessions), function(i) {
    cands <- .uniprot_gene_cache[[base_acc[i]]]
    if (length(cands) == 0) {
      return(NULL)
    }
    data.frame(id = accessions[i], candidate = cands, stringsAsFactors = FALSE)
  })
  per_acc <- per_acc[!vapply(per_acc, is.null, logical(1))]
  if (length(per_acc) == 0) empty else do.call(rbind, per_acc)
}

# Resolves lookup IDs to keys of one OrgDb keytype usable by enrichGO().
#
# UniProt accessions for an OrgDb without a UNIPROT keytype are first turned
# into gene identifiers through the UniProt REST API.
#
# The org.*.eg.db packages (human, mouse, ...) expose SYMBOL and UNIPROT, so
# the IDs are used as they are. Other OrgDbs differ: org.Sc.sgd.db has no
# SYMBOL keytype (gene names are GENENAME/COMMON) and yeast matrices mix gene
# names with systematic ORF names; org.At.tair.db and org.Pf.plasmo.db are
# keyed on TAIR/ORF. For those, each ID is translated to the central keytype by
# trying the candidate source keytypes in turn.
#
# Returns list(keytype, map, labels): `map` is named by input ID (NA where it
# could not be resolved); `labels` is NULL when the IDs are used unchanged,
# otherwise a key -> display-name vector for relabelling enrichGO's geneID.
resolve_go_ids <- function(
  lookup_ids,
  orgdb,
  uniprot_lookup = fetch_uniprot_gene_ids
) {
  ids <- unique(lookup_ids[!is.na(lookup_ids) & nzchar(lookup_ids)])
  kts <- AnnotationDbi::keytypes(orgdb)
  preferred <- detect_go_keytype(ids)
  central <- intersect(c("ORF", "TAIR"), kts)

  if (preferred %in% kts && length(central) == 0) {
    return(list(keytype = preferred, map = setNames(ids, ids), labels = NULL))
  }

  target <- if (length(central) > 0) central[1] else "ENTREZID"
  sources <- intersect(
    unique(c(
      preferred,
      "SYMBOL",
      "GENENAME",
      "COMMON",
      target,
      "ALIAS",
      "UNIPROT"
    )),
    kts
  )
  map <- map_ids_to_orgdb_key(ids, orgdb, sources, target)

  # OrgDbs without a UNIPROT keytype (E. coli, Arabidopsis, Plasmodium, ...):
  # ask UniProt for each accession's gene identifiers and resolve those.
  via_uniprot <- identical(preferred, "UNIPROT") && !"UNIPROT" %in% kts
  uniprot_error <- NULL
  if (via_uniprot && anyNA(map)) {
    todo <- names(map)[is.na(map)]
    cand <- tryCatch(
      uniprot_lookup(todo[is_uniprot_accession(todo)]),
      error = function(e) {
        uniprot_error <<- conditionMessage(e)
        NULL
      }
    )
    if (!is.null(cand) && nrow(cand) > 0) {
      cand_sources <- intersect(
        unique(c(target, "ENTREZID", "SYMBOL", "COMMON", "ALIAS")),
        kts
      )
      cand$key <- unname(map_ids_to_orgdb_key(
        unique(cand$candidate),
        orgdb,
        cand_sources,
        target
      )[cand$candidate])
      # Candidates are in priority order, so keep each accession's first hit.
      cand <- cand[!is.na(cand$key), , drop = FALSE]
      cand <- cand[!duplicated(cand$id), , drop = FALSE]
      map[cand$id] <- cand$key
    }
  }

  if (all(is.na(map))) {
    stop(
      "None of the protein identifiers could be matched to the selected ",
      "organism's annotation package (tried keytypes: ",
      paste(sources, collapse = ", "),
      if (via_uniprot) ", plus gene identifiers looked up in UniProt",
      "). Check that the Organism (OrgDb) matches your samples",
      if (!is.null(uniprot_error)) {
        paste0(
          "; this OrgDb has no UniProt accessions and the UniProt lookup ",
          "failed (",
          uniprot_error,
          "), so check your internet connection or use a gene-name matrix"
        )
      },
      ".",
      call. = FALSE
    )
  }

  # Display names: the user's own IDs, unless those are UniProt accessions, in
  # which case gene names from the OrgDb are more readable.
  ok <- !is.na(map)
  labels <- setNames(names(map)[ok], map[ok])
  labels <- labels[!duplicated(names(labels))]
  name_col <- intersect(c("SYMBOL", "GENENAME"), kts)
  if (identical(preferred, "UNIPROT") && length(name_col) > 0) {
    gene_names <- tryCatch(
      suppressMessages(AnnotationDbi::mapIds(
        orgdb,
        keys = names(labels),
        column = name_col[1],
        keytype = target,
        multiVals = "first"
      )),
      error = function(e) NULL
    )
    if (!is.null(gene_names)) {
      gene_names <- as.character(gene_names)
      labels[] <- ifelse(is.na(gene_names), names(labels), gene_names)
    }
  }
  list(keytype = target, map = map, labels = labels)
}

# Translates lookup IDs to the enrichment keys of a resolve_go_ids() result.
to_go_keys <- function(id_res, lookup_ids) {
  lookup_ids <- lookup_ids[!is.na(lookup_ids) & nzchar(lookup_ids)]
  keys <- unname(id_res$map[lookup_ids])
  unique(keys[!is.na(keys)])
}

# Some OrgDb packages are tied to a strain-level NCBI taxon that STRING does
# not list; STRING files the same organism under another taxon ID.
pwrquant_string_taxon_alias <- c("559292" = "4932", "83333" = "511145")

string_taxon_for <- function(taxon_id) {
  taxon_id <- trimws(as.character(taxon_id %||% ""))
  if (taxon_id %in% names(pwrquant_string_taxon_alias)) {
    taxon_id <- pwrquant_string_taxon_alias[[taxon_id]]
  }
  taxon <- suppressWarnings(as.integer(taxon_id))
  if (is.na(taxon)) 9606L else taxon
}

parse_ratio_fraction <- function(x) {
  vapply(
    strsplit(as.character(x), "/", fixed = TRUE),
    function(v) {
      if (length(v) == 2L) as.numeric(v[1]) / as.numeric(v[2]) else NA_real_
    },
    numeric(1)
  )
}

# FALSE for OrgDbs that have no usable ENTREZID keytype. org.Pf.plasmo.db
# lists ENTREZID among its keytypes but errors when it is queried.
orgdb_serves_entrez <- function(orgdb) {
  tryCatch(
    length(AnnotationDbi::keys(orgdb, keytype = "ENTREZID")) > 0,
    error = function(e) FALSE
  )
}

# GO gene sets read straight from an OrgDb, in the shape enricher() expects.
# GOALL includes annotations inherited from child terms, as enrichGO() uses.
# Returns list(term2gene, term2name, ontology); `ontology` is named by GO ID.
orgdb_go_term2gene <- function(orgdb, keytype, ont = "ALL") {
  go <- suppressMessages(AnnotationDbi::select(
    orgdb,
    keys = AnnotationDbi::keys(orgdb, keytype = keytype),
    keytype = keytype,
    columns = c("GOALL", "ONTOLOGYALL")
  ))
  go <- go[!is.na(go$GOALL) & !is.na(go$ONTOLOGYALL), , drop = FALSE]
  if (!identical(ont, "ALL")) {
    go <- go[go$ONTOLOGYALL == ont, , drop = FALSE]
  }
  go <- unique(go[, c("GOALL", keytype, "ONTOLOGYALL")])
  if (nrow(go) == 0) {
    stop(
      "The selected organism's annotation package has no GO annotations ",
      "for the requested category.",
      call. = FALSE
    )
  }
  term_ids <- unique(go$GOALL)
  term_names <- suppressMessages(AnnotationDbi::select(
    GO.db::GO.db,
    keys = term_ids,
    keytype = "GOID",
    columns = "TERM"
  ))
  # Terms obsolete in the installed GO.db keep their ID as the description.
  term_names$TERM[is.na(term_names$TERM)] <- term_names$GOID[
    is.na(term_names$TERM)
  ]
  list(
    term2gene = setNames(go[, c("GOALL", keytype)], c("term", "gene")),
    term2name = setNames(term_names[, c("GOID", "TERM")], c("term", "name")),
    ontology = setNames(go$ONTOLOGYALL, go$GOALL)[term_ids]
  )
}

# ── UniProt GO annotation source (any organism) ─────────────────────────────
#
# GO annotations are fetched for the quantified accessions only. enricher()
# drops every TERM2GENE gene outside `universe` (the quantified proteins), so
# this gives the same result as downloading the whole organism proteome.

uniprot_go_cache_dir <- function() {
  getOption("proteOmni.cache_dir") %||% tools::R_user_dir("proteOmni", "cache")
}

# In-memory mirror of the disk cache (`dir`, `entries`), shared by all sessions
# of this R process.
.uniprot_go_cache <- new.env(parent = emptyenv())

# Cache table: one row per canonical accession. Accessions UniProt does not
# return (obsolete, secondary/merged) are kept with found = FALSE so they are
# not re-queried.
uniprot_go_empty_entries <- function() {
  data.frame(
    accession = character(0),
    found = logical(0),
    gene = character(0),
    organism = character(0),
    go_p = character(0),
    go_c = character(0),
    go_f = character(0),
    release = character(0),
    fetched = as.Date(character(0)),
    stringsAsFactors = FALSE
  )
}

read_uniprot_go_cache <- function(cache_dir = uniprot_go_cache_dir()) {
  if (
    identical(.uniprot_go_cache$dir, cache_dir) &&
      !is.null(.uniprot_go_cache$entries)
  ) {
    return(.uniprot_go_cache$entries)
  }
  empty <- uniprot_go_empty_entries()
  path <- file.path(cache_dir, "uniprot_go_cache.rds")
  entries <- tryCatch(
    if (file.exists(path)) readRDS(path)$entries else empty,
    error = function(e) empty
  )
  # An unreadable or outdated-format file is treated as an empty cache.
  if (!is.data.frame(entries) || !identical(names(entries), names(empty))) {
    entries <- empty
  }
  .uniprot_go_cache$dir <- cache_dir
  .uniprot_go_cache$entries <- entries
  entries
}

# Adds/replaces `new_rows` in the cache. The disk copy is best effort: when it
# cannot be written, the in-memory mirror still serves this R process.
write_uniprot_go_cache <- function(
  new_rows,
  cache_dir = uniprot_go_cache_dir()
) {
  merge_rows <- function(old) {
    rbind(old[!old$accession %in% new_rows$accession, , drop = FALSE], new_rows)
  }
  entries <- merge_rows(read_uniprot_go_cache(cache_dir))
  .uniprot_go_cache$entries <- entries
  path <- file.path(cache_dir, "uniprot_go_cache.rds")
  tryCatch(
    {
      dir.create(cache_dir, recursive = TRUE, showWarnings = FALSE)
      # Re-read the file so rows written by another R process are kept.
      on_disk <- tryCatch(
        if (file.exists(path)) readRDS(path)$entries else NULL,
        error = function(e) NULL
      )
      if (is.data.frame(on_disk) && identical(names(on_disk), names(entries))) {
        extra <- on_disk[
          !on_disk$accession %in% entries$accession,
          ,
          drop = FALSE
        ]
        entries <- rbind(entries, extra)
        .uniprot_go_cache$entries <- entries
      }
      # Written beside the target and renamed, so a concurrent reader never
      # sees a half-written file.
      tmp <- tempfile("uniprot_go_cache_", tmpdir = cache_dir, fileext = ".rds")
      saveRDS(list(version = 1L, entries = entries), tmp)
      if (!file.rename(tmp, path)) {
        unlink(tmp)
      }
    },
    error = function(e) {
      message("UniProt GO cache not written to disk: ", conditionMessage(e))
    }
  )
  invisible(entries)
}

# Default fetcher for fetch_uniprot_go(): one request to UniProt for a chunk
# of canonical accessions. Returns list(table, release); `table` has the
# columns accession, gene, organism, go_p, go_c, go_f in that order.
uniprot_go_http_fetcher <- function(accessions) {
  resp <- httr::GET(
    "https://rest.uniprot.org/uniprotkb/accessions",
    query = list(
      accessions = paste(accessions, collapse = ","),
      fields = "accession,gene_primary,organism_name,go_p,go_c,go_f",
      format = "tsv"
    ),
    httr::timeout(60)
  )
  if (httr::status_code(resp) != 200) {
    stop("UniProt returned HTTP ", httr::status_code(resp))
  }
  txt <- httr::content(resp, as = "text", encoding = "UTF-8")
  tbl <- if (is.null(txt) || !nzchar(trimws(txt))) {
    NULL
  } else {
    utils::read.delim(
      text = txt,
      colClasses = "character",
      quote = "",
      na.strings = character(0),
      check.names = FALSE
    )
  }
  list(
    table = tbl,
    release = httr::headers(resp)[["x-uniprot-release"]] %||% NA_character_
  )
}

# GO annotations of UniProt accessions, from the disk-backed cache where
# possible and otherwise from UniProt (chunked). Isoform suffixes are stripped
# and non-accession IDs ignored (UniProt rejects a whole request containing a
# malformed accession). Returns the cache rows of the requested accessions.
#
# `fetcher` is injectable for tests; see uniprot_go_http_fetcher(). Entries
# older than `ttl_days` are fetched again (NULL/NA/Inf: never expire).
fetch_uniprot_go <- function(
  accessions,
  fetcher = uniprot_go_http_fetcher,
  chunk_size = 300L,
  cache_dir = uniprot_go_cache_dir(),
  ttl_days = getOption("proteOmni.uniprot_go_ttl_days", 60),
  refresh = FALSE
) {
  acc <- unique(strip_uniprot_isoform(accessions[!is.na(accessions)]))
  acc <- acc[is_uniprot_accession(acc)]
  entries <- read_uniprot_go_cache(cache_dir)
  if (length(acc) == 0) {
    return(entries[0, , drop = FALSE])
  }
  today <- Sys.Date()
  expired <- if (is.null(ttl_days) || is.na(ttl_days)) {
    rep(FALSE, nrow(entries))
  } else {
    as.numeric(today - entries$fetched) > ttl_days
  }
  missing <- if (isTRUE(refresh)) {
    acc
  } else {
    setdiff(acc, entries$accession[!expired])
  }

  fetch_error <- NULL
  new_rows <- list()
  for (chunk in split(missing, ceiling(seq_along(missing) / chunk_size))) {
    res <- tryCatch(fetcher(chunk), error = function(e) {
      fetch_error <<- conditionMessage(e)
      NULL
    })
    if (is.null(res)) {
      break
    }
    tbl <- res$table
    field <- function(j) {
      if (is.null(tbl) || ncol(tbl) < j) {
        return(rep("", length(chunk)))
      }
      x <- as.character(tbl[[j]])[match(chunk, tbl[[1]])]
      ifelse(is.na(x), "", x)
    }
    new_rows[[length(new_rows) + 1L]] <- data.frame(
      accession = chunk,
      found = !is.null(tbl) & chunk %in% tbl[[1]],
      gene = field(2),
      organism = field(3),
      go_p = field(4),
      go_c = field(5),
      go_f = field(6),
      release = as.character(res$release %||% NA_character_),
      fetched = today,
      stringsAsFactors = FALSE
    )
  }
  # Chunks fetched before a failure are still cached.
  if (length(new_rows) > 0) {
    entries <- write_uniprot_go_cache(do.call(rbind, new_rows), cache_dir)
  }
  if (!is.null(fetch_error)) {
    uncached <- setdiff(acc, entries$accession)
    if (length(uncached) > 0) {
      stop(
        "Could not download GO annotations from UniProt (",
        fetch_error,
        "); ",
        length(uncached),
        " of ",
        length(acc),
        " accessions are not in the local cache. Check your internet ",
        "connection and try again, or use the Bioconductor OrgDb annotation ",
        "source, which works offline.",
        call. = FALSE
      )
    }
    message(
      "UniProt could not be reached (",
      fetch_error,
      "); using expired cache entries."
    )
  }
  out <- entries[match(acc, entries$accession), , drop = FALSE]
  rownames(out) <- NULL
  out
}

# Splits UniProt's "term name [GO:0005737]; ..." fields into a long table.
parse_uniprot_go_field <- function(accession, field, ontology) {
  field[is.na(field)] <- ""
  parts <- strsplit(field, "(?<=\\]); ", perl = TRUE)
  term <- unlist(parts, use.names = FALSE)
  out <- data.frame(
    accession = rep(accession, lengths(parts)),
    go_id = str_extract(term, "GO:[0-9]{7}(?=\\]$)"),
    term_name = sub(" \\[GO:[0-9]{7}\\]$", "", term),
    ontology = rep(ontology, length(term)),
    stringsAsFactors = FALSE
  )
  out[!is.na(out$go_id), , drop = FALSE]
}

# GO.db's term -> all-ancestors map of one ontology, read once per R process.
.go_ancestor_cache <- new.env(parent = emptyenv())

go_ancestor_map <- function(ont) {
  if (is.null(.go_ancestor_cache[[ont]])) {
    assign(
      ont,
      AnnotationDbi::as.list(
        getExportedValue("GO.db", paste0("GO", ont, "ANCESTOR"))
      ),
      envir = .go_ancestor_cache
    )
  }
  .go_ancestor_cache[[ont]]
}

# GO gene sets from fetch_uniprot_go() rows, in the shape of
# orgdb_go_term2gene(). UniProt lists only direct annotations, so each is
# propagated to its GO.db ancestors, matching the OrgDb route's GOALL.
#
# GO IDs newer than the installed GO.db keep UniProt's term name and get no
# ancestors; they are returned in `missing_from_go_db`. `labels` maps accession
# -> primary gene name (the accession itself when UniProt has none).
uniprot_go_term2gene <- function(entries, ont = "ALL") {
  fields <- c(BP = "go_p", CC = "go_c", MF = "go_f")
  if (!identical(ont, "ALL")) {
    fields <- fields[ont]
  }
  direct <- do.call(
    rbind,
    lapply(names(fields), function(o) {
      parse_uniprot_go_field(entries$accession, entries[[fields[[o]]]], o)
    })
  )
  if (is.null(direct) || nrow(direct) == 0) {
    stop(
      "None of the quantified UniProt accessions have GO annotations in ",
      "UniProt for the requested category.",
      call. = FALSE
    )
  }
  expanded <- do.call(
    rbind,
    lapply(names(fields), function(o) {
      d <- unique(direct[direct$ontology == o, c("accession", "go_id")])
      if (nrow(d) == 0) {
        return(NULL)
      }
      anc <- go_ancestor_map(o)[d$go_id]
      inherited <- data.frame(
        accession = rep(d$accession, lengths(anc)),
        go_id = as.character(unlist(anc, use.names = FALSE)),
        stringsAsFactors = FALSE
      )
      d <- rbind(d, inherited)
      # GO.db's ancestor maps end in the pseudo-root "all".
      d <- unique(d[!is.na(d$go_id) & d$go_id != "all", , drop = FALSE])
      d$ontology <- o
      d
    })
  )
  term_ids <- unique(expanded$go_id)
  in_go_db <- intersect(term_ids, AnnotationDbi::keys(GO.db::GO.db))
  term_names <- setNames(rep(NA_character_, length(term_ids)), term_ids)
  if (length(in_go_db) > 0) {
    go_db_names <- suppressMessages(AnnotationDbi::select(
      GO.db::GO.db,
      keys = in_go_db,
      keytype = "GOID",
      columns = "TERM"
    ))
    term_names[go_db_names$GOID] <- go_db_names$TERM
  }
  unnamed <- names(term_names)[is.na(term_names)]
  uniprot_names <- direct$term_name[match(unnamed, direct$go_id)]
  term_names[unnamed] <- ifelse(
    is.na(uniprot_names) | !nzchar(uniprot_names),
    unnamed,
    uniprot_names
  )
  has_gene <- !is.na(entries$gene) & nzchar(entries$gene)
  list(
    term2gene = data.frame(
      term = expanded$go_id,
      gene = expanded$accession,
      stringsAsFactors = FALSE
    ),
    term2name = data.frame(
      term = term_ids,
      name = unname(term_names),
      stringsAsFactors = FALSE
    ),
    ontology = setNames(expanded$ontology, expanded$go_id)[term_ids],
    labels = setNames(
      ifelse(has_gene, entries$gene, entries$accession),
      entries$accession
    ),
    missing_from_go_db = setdiff(term_ids, in_go_db)
  )
}

# Everything the enrichment tabs need for the UniProt annotation source:
# GO gene sets, the background universe and a lookup-ID -> accession map (same
# role as resolve_go_ids()$map, so to_go_keys() works on the result). Emits the
# reproducibility block for the session log.
prepare_uniprot_go <- function(
  protein_ids,
  ont = "ALL",
  fetcher = uniprot_go_http_fetcher,
  ...
) {
  lookup <- unique(extract_uniprot_lookup_id(protein_ids))
  lookup <- lookup[!is.na(lookup) & nzchar(lookup)]
  is_acc <- is_uniprot_accession(lookup)
  if (length(lookup) == 0 || mean(is_acc) < 0.5) {
    stop(
      "The UniProt annotation source needs UniProt accessions (e.g. P12345 ",
      "or sp|P12345|NAME_ORG), but only ",
      sum(is_acc),
      " of ",
      length(lookup),
      " protein identifiers look like accessions. Supply a matrix keyed by ",
      "UniProt accession, or switch the annotation source to Bioconductor ",
      "OrgDb for gene-symbol matrices.",
      call. = FALSE
    )
  }
  map <- setNames(rep(NA_character_, length(lookup)), lookup)
  map[is_acc] <- strip_uniprot_isoform(lookup[is_acc])
  universe <- unique(unname(map[is_acc]))

  entries <- fetch_uniprot_go(universe, fetcher = fetcher, ...)
  go_sets <- uniprot_go_term2gene(entries, ont)

  organisms <- sort(
    table(entries$organism[entries$found & nzchar(entries$organism)]),
    decreasing = TRUE
  )
  shown <- utils::head(organisms, 5)
  collapse_or_na <- function(x) {
    x <- sort(unique(x[!is.na(x)]))
    if (length(x) == 0) "n/a" else paste(x, collapse = ", ")
  }
  log <- c(
    "── GO annotation source ──",
    "Annotation source: UniProt REST API",
    paste0("UniProt release(s): ", collapse_or_na(entries$release)),
    paste0(
      "Annotations fetched on: ",
      collapse_or_na(format(entries$fetched))
    ),
    paste0("GO category: ", ont),
    sprintf("Quantified accessions queried: %d", length(universe)),
    sprintf("Found in UniProt: %d", sum(entries$found)),
    sprintf(
      "Annotated with GO terms: %d",
      length(unique(go_sets$term2gene$gene))
    ),
    paste0(
      "Organism(s): ",
      if (length(shown) == 0) {
        "n/a"
      } else {
        paste(sprintf("%s (%d)", names(shown), shown), collapse = "; ")
      },
      if (length(organisms) > length(shown)) {
        sprintf("; and %d more", length(organisms) - length(shown))
      }
    ),
    sprintf(
      "GO IDs absent from the installed GO.db (UniProt term names used, no ancestors): %d",
      length(go_sets$missing_from_go_db)
    )
  )
  message(paste(log, collapse = "\n"))
  list(go_sets = go_sets, map = map, universe = universe, entries = entries)
}

# Runs GO over-representation per gene cluster and stacks the results.
#
# With `go_sets = NULL` the OrgDb route is used: enrichGO(), or enricher() on
# the OrgDb's own GO annotations when the OrgDb cannot serve ENTREZID. Passing
# pre-built `go_sets` (list(term2gene, term2name, ontology[, labels]), as from
# uniprot_go_term2gene()) uses enricher() and makes `orgdb`/`keytype` optional.
run_per_contrast_enrichment <- function(
  gene_clusters,
  orgdb = NULL,
  keytype = NULL,
  universe = NULL,
  ont = "ALL",
  pvalue_cutoff = 0.05,
  qvalue_cutoff = 0.2,
  labels = NULL,
  go_sets = NULL
) {
  gene_clusters <- gene_clusters[
    vapply(gene_clusters, function(g) length(g) > 0, logical(1))
  ]
  if (length(gene_clusters) == 0) {
    return(NULL)
  }
  if (is.null(go_sets)) {
    if (is.null(orgdb)) {
      stop("Supply either `orgdb` or pre-built `go_sets`.", call. = FALSE)
    }
    # enrichGO() converts every ID to ENTREZID, which some OrgDbs cannot serve;
    # those are tested with enricher() on GO annotations read from the OrgDb.
    if (!orgdb_serves_entrez(orgdb)) {
      go_sets <- orgdb_go_term2gene(orgdb, keytype, ont)
    }
  } else if (is.null(labels)) {
    labels <- go_sets$labels
  }
  # Like enrichGO(ont = "ALL"), each ontology is tested on its own, with its
  # own annotated background and BH adjustment, and the results are stacked.
  # One pooled enricher() call would inflate both.
  enrich_go_sets <- function(genes) {
    onts <- if (identical(ont, "ALL")) c("BP", "CC", "MF") else ont
    term_ont <- unname(go_sets$ontology[as.character(go_sets$term2gene$term)])
    per_ont <- lapply(onts, function(sub_ont) {
      t2g <- go_sets$term2gene[
        !is.na(term_ont) & term_ont == sub_ont,
        ,
        drop = FALSE
      ]
      if (nrow(t2g) == 0) {
        return(NULL)
      }
      eg <- clusterProfiler::enricher(
        gene = genes,
        TERM2GENE = t2g,
        TERM2NAME = go_sets$term2name,
        universe = universe,
        pvalueCutoff = pvalue_cutoff,
        qvalueCutoff = qvalue_cutoff
      )
      if (is.null(eg) || nrow(as.data.frame(eg)) == 0) {
        return(NULL)
      }
      d <- as.data.frame(eg)
      if (identical(ont, "ALL")) {
        # Same leading column enrichGO(ont = "ALL") returns.
        d <- cbind(ONTOLOGY = sub_ont, d, stringsAsFactors = FALSE)
      }
      d
    })
    per_ont <- per_ont[!vapply(per_ont, is.null, logical(1))]
    if (length(per_ont) == 0) NULL else dplyr::bind_rows(per_ont)
  }
  per <- lapply(names(gene_clusters), function(cmp) {
    if (is.null(go_sets)) {
      want_readable <- is.null(labels) &&
        !identical(keytype, "SYMBOL") &&
        ("SYMBOL" %in% AnnotationDbi::keytypes(orgdb))
      eg <- clusterProfiler::enrichGO(
        gene = gene_clusters[[cmp]],
        OrgDb = orgdb,
        keyType = keytype,
        ont = ont,
        universe = universe,
        pvalueCutoff = pvalue_cutoff,
        qvalueCutoff = qvalue_cutoff,
        readable = want_readable
      )
      if (is.null(eg) || nrow(as.data.frame(eg)) == 0) {
        return(NULL)
      }
      d <- as.data.frame(eg)
    } else {
      d <- enrich_go_sets(gene_clusters[[cmp]])
      if (is.null(d)) {
        return(NULL)
      }
    }
    if (!is.null(labels)) {
      # setReadable() needs a SYMBOL keytype, which these OrgDbs may lack.
      d$geneID <- vapply(
        strsplit(as.character(d$geneID), "/", fixed = TRUE),
        function(g) {
          lab <- unname(labels[g])
          paste(ifelse(is.na(lab), g, lab), collapse = "/")
        },
        character(1)
      )
    }
    d$Group <- cmp
    d
  })
  per <- per[!vapply(per, is.null, logical(1))]
  if (length(per) == 0) {
    return(NULL)
  }
  out <- dplyr::bind_rows(per)
  out$Group <- factor(out$Group, levels = names(gene_clusters))
  out
}

# ── STRINGdb interaction network helpers ────────────────────────────────────

# STRING database version; one constant so the species-coverage check and
# STRINGdb$new() always use the same version.
STRING_DB_VERSION <- "12.0"

# App-wide (not per-session) cache of STRING's species list: static reference
# data, fetched once per R process.
.string_species_cache <- new.env(parent = emptyenv())

# Downloads (and caches) STRING's species list for a database version.
# Columns: taxon_id, STRING_type, STRING_name_compact, official_name_NCBI,
# domain. Throws on failure so callers can decide how to degrade.
fetch_string_species_table <- function(version = STRING_DB_VERSION) {
  cache_key <- paste0("v", version)
  cached <- .string_species_cache[[cache_key]]
  if (!is.null(cached)) {
    return(cached)
  }
  resp <- httr::GET(
    sprintf("https://stringdb-downloads.org/download/species.v%s.txt", version),
    httr::timeout(60)
  )
  if (httr::status_code(resp) != 200) {
    stop(
      "Could not download the STRING species list (HTTP ",
      httr::status_code(resp),
      ")."
    )
  }
  txt <- httr::content(resp, as = "text", encoding = "UTF-8")
  tbl <- readr::read_tsv(txt, show_col_types = FALSE)
  colnames(tbl)[1] <- "taxon_id"
  .string_species_cache[[cache_key]] <- tbl
  tbl
}

# Checks whether a taxon ID is covered by this STRING version. If not, looks
# up the taxon's scientific name (UniProt taxonomy API) and suggests covered
# organisms of the same genus. Returns:
#   - NULL if the check could not be performed (e.g. offline); callers should
#     then try the real STRINGdb call rather than block the user.
#   - list(valid = TRUE) if the taxon is covered.
#   - list(valid = FALSE, taxon_species=, org_name=, suggestions=) otherwise;
#     `suggestions` is a data.frame of candidate species rows, or NULL.
validate_string_species <- function(
  taxon_species,
  version = STRING_DB_VERSION
) {
  species_tbl <- tryCatch(
    fetch_string_species_table(version),
    error = function(e) NULL
  )
  if (is.null(species_tbl)) {
    return(NULL)
  }

  if (as.character(taxon_species) %in% as.character(species_tbl$taxon_id)) {
    return(list(valid = TRUE))
  }

  org_name <- tryCatch(
    {
      resp <- httr::GET(
        sprintf("https://rest.uniprot.org/taxonomy/%d.json", taxon_species),
        httr::timeout(15)
      )
      if (httr::status_code(resp) == 200) {
        jsonlite::fromJSON(
          httr::content(resp, as = "text", encoding = "UTF-8")
        )$scientificName
      } else {
        NA_character_
      }
    },
    error = function(e) NA_character_
  )

  suggestions <- NULL
  if (!is.na(org_name) && nzchar(org_name)) {
    genus <- strsplit(org_name, "\\s+")[[1]][1]
    matches <- species_tbl[
      grepl(genus, species_tbl$official_name_NCBI, ignore.case = TRUE),
      ,
      drop = FALSE
    ]
    if (nrow(matches) > 0) {
      suggestions <- utils::head(matches, 5)
    }
  }

  list(
    valid = FALSE,
    taxon_species = taxon_species,
    org_name = org_name,
    suggestions = suggestions
  )
}

format_unsupported_species_error <- function(
  species_check,
  version = STRING_DB_VERSION
) {
  org_label <- if (
    !is.na(species_check$org_name) && nzchar(species_check$org_name)
  ) {
    paste0(species_check$org_name, " (taxon ", species_check$taxon_species, ")")
  } else {
    paste0("taxon ", species_check$taxon_species)
  }

  if (!is.null(species_check$suggestions)) {
    suggestion_lines <- paste0(
      species_check$suggestions$official_name_NCBI,
      " (taxon ",
      species_check$suggestions$taxon_id,
      ")"
    )
    suggestion_msg <- paste0(
      " Related organisms covered by STRING v",
      version,
      ": ",
      paste(suggestion_lines, collapse = "; "),
      "."
    )
  } else {
    suggestion_msg <- " No closely related organism was found in STRING's species list either."
  }

  paste0(
    "STRING does not cover ",
    org_label,
    ". This is not a network or app error \u2014 ",
    "the STRING database (v",
    version,
    ") simply has no interaction data for this ",
    "organism/strain.",
    suggestion_msg,
    " Try a different (more commonly studied) organism, or use the species-level ",
    "taxon ID instead of a strain-specific one."
  )
}

# Builds a STRINGdb instance for a species and score threshold. STRINGdb$new()
# downloads its metadata files to input_directory on first use of a (version,
# species, score_threshold) combination; tempdir() keeps them out of the
# working directory. The caller caches the returned object.
build_string_db <- function(
  species,
  score_threshold,
  version = STRING_DB_VERSION
) {
  STRINGdb::STRINGdb$new(
    version = version,
    species = species,
    score_threshold = score_threshold,
    input_directory = tempdir()
  )
}

# Maps a data.frame with a lookup-ID column to STRING identifiers via
# STRINGdb$map(). Returns the mapped data.frame (with a STRING_id column) and
# the protein IDs that failed to map, for a coverage diagnostic.
map_proteins_to_string <- function(
  string_db,
  protein_df,
  id_col = "Lookup_ID"
) {
  mapped <- tryCatch(
    string_db$map(protein_df, id_col, removeUnmappedRows = FALSE),
    error = function(e) {
      stop(
        "STRINGdb mapping failed (",
        e$message,
        "). Check your internet connection and the selected organism taxon.",
        call. = FALSE
      )
    }
  )
  unmapped <- mapped[is.na(mapped$STRING_id), , drop = FALSE]
  list(
    mapped = mapped[!is.na(mapped$STRING_id), , drop = FALSE],
    unmapped = unmapped
  )
}

# Halo colours for the STRING network plot, one per element of status_vec:
# red = Increased, blue = Decreased, grey = anything else.
string_halo_colors <- function(status_vec) {
  dplyr::case_when(
    status_vec == "Increased" ~ "#d62728",
    status_vec == "Decreased" ~ "#1f77b4",
    TRUE ~ "#7f7f7f"
  )
}

# ── Z-score heatmap row clustering ─────────────────────────────────────────

#' Hierarchical row clustering for the z-score heatmap
#'
#' Euclidean distance and complete linkage (the `dist()` / `hclust()`
#' defaults), cut into k clusters. NAs are replaced by 0 before computing
#' distances: on a row-scaled matrix 0 is the protein's own mean, so a missing
#' sample contributes no apparent regulation. Cluster labels are renumbered in
#' dendrogram order, so cluster 1 is the top slice of the drawn heatmap and
#' the table reads in the same order as the plot. Exploratory: the clusters
#' are not tested for significance.
#'
#' @param mat_z Proteins x samples z-scored matrix.
#' @param k Requested number of clusters; clamped to [2, nrow - 1].
#' @return list(hc = hclust, k = integer, cluster = named factor); NULL with
#'   fewer than 3 proteins.
cluster_heatmap_rows <- function(mat_z, k = 4L) {
  mat_z <- as.matrix(mat_z)
  n <- nrow(mat_z)
  if (n < 3L) {
    return(NULL)
  }
  hc <- stats::hclust(stats::dist(replace(mat_z, is.na(mat_z), 0)))
  k <- suppressWarnings(as.integer(k))
  if (is.na(k)) {
    k <- 4L
  }
  k <- max(2L, min(k, n - 1L))

  groups <- stats::cutree(hc, k = k)
  ord <- unique(groups[hc$order])
  relabelled <- match(groups, ord)
  cluster <- factor(relabelled, levels = seq_along(ord))
  names(cluster) <- rownames(mat_z)

  list(hc = hc, k = k, cluster = cluster)
}

# ── Color palette options (ggsci, viridis, RColorBrewer) ───────────────────
pwrquant_palette_choices <- list(
  "ggsci" = c(
    "NPG (Nature)" = "npg",
    "AAAS (Science)" = "aaas",
    "NEJM" = "nejm",
    "Lancet" = "lancet",
    "JAMA" = "jama",
    "JCO" = "jco",
    "D3 (Observable)" = "d3",
    "Futurama" = "futurama",
    "Simpsons" = "simpsons",
    "Star Trek" = "startrek",
    "UCSC Genome Browser" = "ucscgb",
    "IGV (51 colors)" = "igv"
  ),
  "Viridis" = c(
    "Viridis" = "viridis",
    "Magma" = "magma",
    "Inferno" = "inferno",
    "Plasma" = "plasma",
    "Cividis" = "cividis",
    "Rocket" = "rocket",
    "Mako" = "mako",
    "Turbo" = "turbo"
  ),
  "ColorBrewer - Qualitative" = c(
    "Set1" = "brewer_Set1",
    "Set2" = "brewer_Set2",
    "Set3" = "brewer_Set3",
    "Paired" = "brewer_Paired",
    "Dark2" = "brewer_Dark2",
    "Pastel1" = "brewer_Pastel1",
    "Pastel2" = "brewer_Pastel2",
    "Accent" = "brewer_Accent"
  ),
  "ColorBrewer - Sequential" = c(
    "Blues" = "brewer_Blues",
    "Greens" = "brewer_Greens",
    "Oranges" = "brewer_Oranges",
    "Purples" = "brewer_Purples",
    "Reds" = "brewer_Reds",
    "YlOrRd" = "brewer_YlOrRd",
    "BuGn" = "brewer_BuGn",
    "PuBuGn" = "brewer_PuBuGn"
  ),
  "ColorBrewer - Diverging" = c(
    "RdBu" = "brewer_RdBu",
    "RdYlBu" = "brewer_RdYlBu",
    "PiYG" = "brewer_PiYG",
    "Spectral" = "brewer_Spectral"
  )
)

brewer_max_n <- c(
  Set1 = 9,
  Set2 = 8,
  Set3 = 12,
  Paired = 12,
  Dark2 = 8,
  Pastel1 = 9,
  Pastel2 = 8,
  Accent = 8,
  Blues = 9,
  Greens = 9,
  Oranges = 9,
  Purples = 9,
  Reds = 9,
  YlOrRd = 9,
  BuGn = 9,
  PuBuGn = 9,
  RdBu = 11,
  RdYlBu = 11,
  PiYG = 11,
  Spectral = 11
)

# n colours from the selected palette (ggsci, viridis or RColorBrewer),
# interpolated with colorRampPalette when the palette has fewer than n.
get_palette_colors <- function(pal_name, n) {
  n <- max(n, 1L)

  if (grepl("^brewer_", pal_name)) {
    brewer_name <- sub("^brewer_", "", pal_name)
    max_n <- brewer_max_n[[brewer_name]] %||% 9
    base_n <- max(min(n, max_n), 3L)
    cols <- tryCatch(
      RColorBrewer::brewer.pal(base_n, brewer_name),
      error = function(e) RColorBrewer::brewer.pal(3L, "Set1")
    )[seq_len(min(n, base_n))]
    if (n > length(cols)) {
      cols <- colorRampPalette(cols)(n)
    }
    return(cols)
  }

  # viridis-family palettes
  if (
    pal_name %in%
      c(
        "viridis",
        "magma",
        "inferno",
        "plasma",
        "cividis",
        "rocket",
        "mako",
        "turbo"
      )
  ) {
    return(viridisLite::viridis(n, option = pal_name))
  }

  # ggsci palettes
  pal_fn <- switch(
    pal_name,
    npg = ggsci::pal_npg(),
    aaas = ggsci::pal_aaas(),
    nejm = ggsci::pal_nejm(),
    lancet = ggsci::pal_lancet(),
    jama = ggsci::pal_jama(),
    jco = ggsci::pal_jco(),
    d3 = ggsci::pal_d3(),
    futurama = ggsci::pal_futurama(),
    simpsons = ggsci::pal_simpsons(),
    startrek = ggsci::pal_startrek(),
    ucscgb = ggsci::pal_ucscgb(),
    igv = ggsci::pal_igv(),
    ggsci::pal_npg()
  )

  base_n <- min(n, 100L)
  cols <- suppressWarnings(
    tryCatch(pal_fn(base_n), error = function(e) pal_fn(1L))
  )

  cols <- cols[!is.na(cols)]
  if (length(cols) == 0) {
    cols <- suppressWarnings(pal_fn(1L))
  }
  if (n > length(cols)) {
    cols <- colorRampPalette(cols)(n)
  } else {
    cols <- cols[seq_len(n)]
  }
  cols
}

# ── UI ───────────────────────────────────────────────────────────────────────
PwrQuant_sidebar_ui <- function(id) {
  ns <- NS(id)
  tagList(
    tags$div(
      id = ns("sidebar_content"),
      tags$div(
        style = "padding:12px 16px 4px;color:#adb5bd;font-size:11px;font-weight:700;text-transform:uppercase;letter-spacing:1px;",
        "Data Upload"
      ),
      fileInput(
        ns("matrix_file"),
        "Upload Abundance Matrix (.tsv/.csv)",
        accept = c(".tsv", ".csv", ".txt")
      ),
      checkboxInput(
        ns("already_log2"),
        "Matrix is already log2-transformed",
        value = FALSE
      ),
      tags$div(
        style = "padding:0 16px 8px;margin-top:-8px;color:#adb5bd;font-size:11px;line-height:1.35;",
        "Tick this if the uploaded values are already in log2 space. ",
        "The internal log2(x + 1) step is then skipped so fold changes are ",
        "not compressed."
      ),
      selectInput(
        ns("cond_palette"),
        "Condition colour palette",
        choices = pwrquant_palette_choices,
        selected = "simpsons"
      ),
      tags$hr(style = "border-color:#2d3741;margin:4px 0;"),
      tags$div(
        style = "padding:12px 16px 4px;color:#adb5bd;font-size:11px;font-weight:700;text-transform:uppercase;letter-spacing:1px;",
        "Differential Analysis"
      ),
      selectInput(
        ns("stat_method"),
        "Statistics",
        choices = c(
          "limma \u2014 moderated t (empirical Bayes)" = "limma",
          "SAM \u2014 permutation FDR (Tusher 2001)" = "sam"
        ),
        selected = "limma"
      ),
      selectInput(
        ns("norm_method"),
        "Normalization Method",
        choices = c(
          "none",
          "scale",
          "quantile",
          "cyclicloess",
          "TMM (edgeR)" = "TMM"
        ),
        selected = "cyclicloess"
      ),
      # ── limma-specific controls ──
      conditionalPanel(
        condition = sprintf("input['%s'] == 'limma'", ns("stat_method")),
        selectInput(
          ns("limma_method"),
          "Limma Regression Method",
          choices = c("ls", "robust"),
          selected = "ls"
        ),
        conditionalPanel(
          condition = sprintf("input['%s'] == 'robust'", ns("limma_method")),
          selectInput(
            ns("imputation_method"),
            "Imputation Method (robust mode only)",
            choices = c(
              "MinProb — fastest, MNAR-aware" = "minprob",
              "KNN — fast, MAR-appropriate" = "knn",
              "missForest — accurate, slower" = "missforest",
              "Bayesian PCA — global latent-factor model" = "bpca"
            ),
            selected = "minprob"
          )
        ),
        selectInput(
          ns("trend_param"),
          "eBayes Trend",
          choices = c("TRUE", "FALSE"),
          selected = "TRUE"
        )
      ),
      # ── SAM-specific controls ──
      conditionalPanel(
        condition = sprintf("input['%s'] == 'sam'", ns("stat_method")),
        selectInput(
          ns("sam_imputation"),
          "Missing values",
          choices = c(
            "No imputation — use observed values" = "none",
            "MinProb — fastest, MNAR-aware" = "minprob",
            "KNN — fast, MAR-appropriate" = "knn",
            "missForest — accurate, slower" = "missforest",
            "Bayesian PCA — global latent-factor model" = "bpca"
          ),
          selected = "none"
        ),
        numericInput(
          ns("sam_nperm"),
          "Permutations",
          value = 1000,
          min = 50,
          max = 5000,
          step = 50
        ),
        tags$p(
          style = "padding:0 16px;color:#adb5bd;font-size:11px;",
          "Sample labels of the two groups are permuted. When a contrast has ",
          "fewer distinct splits than this (e.g. 20 for 3 vs 3), all of them ",
          "are used instead."
        ),
        checkboxInput(
          ns("sam_block_batch"),
          "Balanced permutations (within Batch)",
          value = TRUE
        ),
        tags$p(
          style = "padding:0 16px;color:#adb5bd;font-size:11px;",
          "With more than one batch, labels are only swapped between samples ",
          "of the same batch, so every permuted group keeps its batch ",
          "composition. Ignored for a contrast whose groups are confounded ",
          "with batch."
        ),
        selectInput(
          ns("sam_s0_mode"),
          "Fudge factor s\u2080",
          choices = c(
            "Automatic \u2014 minimise CV of d(i)" = "auto",
            "Percentile of s(i)" = "percentile",
            "Zero \u2014 ordinary t-statistic" = "zero"
          ),
          selected = "auto"
        ),
        conditionalPanel(
          condition = sprintf("input['%s'] == 'percentile'", ns("sam_s0_mode")),
          numericInput(
            ns("sam_s0_perc"),
            "s\u2080 percentile of s(i) (%)",
            value = 5,
            min = 0,
            max = 100,
            step = 5
          )
        ),
        selectInput(
          ns("sam_fdr_method"),
          "FDR estimator",
          choices = c(
            "\u03C0\u2080 \u00D7 median false calls (SAM software)" = "samr",
            "Mean false calls (Tusher 2001, original)" = "tusher"
          ),
          selected = "samr"
        ),
        selectInput(
          ns("sam_delta_mode"),
          "Threshold \u0394",
          choices = c(
            "From the significance FDR below" = "fdr",
            "Manual \u0394" = "manual"
          ),
          selected = "fdr"
        ),
        conditionalPanel(
          condition = sprintf("input['%s'] == 'manual'", ns("sam_delta_mode")),
          numericInput(
            ns("sam_delta"),
            "\u0394 (distance from d = dE)",
            value = 1,
            min = 0,
            step = 0.1
          )
        ),
        numericInput(
          ns("sam_seed"),
          "Permutation seed",
          value = 6143,
          min = 1,
          step = 1
        )
      ),
      numericInput(
        ns("min_valid_pct"),
        "Min. valid values per group (%)",
        value = 0,
        min = 0,
        max = 100,
        step = 5
      ),
      numericInput(
        ns("sig_fdr"),
        "Significance FDR (limma: BH adj. p-value; SAM: q-value)",
        value = 0.05,
        min = 0.001,
        max = 0.5,
        step = 0.01
      ),
      numericInput(
        ns("sig_lfc"),
        "Minimum |log\u2082FC| for significance",
        value = 0,
        min = 0,
        max = 5,
        step = 0.1
      ),
      tags$p(
        style = "padding:0 16px;color:#adb5bd;font-size:11px;",
        "Significance is called on the FDR criterion (limma: BH-adjusted ",
        "p-value; SAM: q-value, or the manual \u0394) plus this explicit ",
        "effect-size cutoff. With limma, the per-protein minimum detectable ",
        "difference is reported as a diagnostic only \u2014 it is not used as a ",
        "filter."
      ),
      uiOutput(ns("contrasts_ui")),
      tags$div(
        style = "padding:0 8px;text-align:center;",
        actionButton(
          ns("run_limma"),
          "Start analysis",
          class = "btn-primary",
          style = "width:80%;font-weight:bold;margin-top:10px;margin-bottom:10px;"
        )
      ),
      # The prospective MDD simulates from limma's eBayes priors, so its
      # controls are only offered with limma.
      conditionalPanel(
        condition = sprintf("input['%s'] == 'limma'", ns("stat_method")),
        tags$hr(style = "border-color:#2d3741;margin:4px 0;"),
        tags$div(
          style = "padding:12px 16px 4px;color:#adb5bd;font-size:11px;font-weight:700;text-transform:uppercase;letter-spacing:1px;",
          "Prospective MDD (simulation)"
        ),
        tags$p(
          style = "padding:0 16px;color:#adb5bd;font-size:11px;",
          "Simulates fresh datasets from the fitted empirical Bayes priors with ",
          "known spiked-in effects, then measures power at the same FDR ",
          "criterion. Runs on demand \u2014 it is the slow part of this module."
        ),
        numericInput(
          ns("mdd_pi1"),
          "Assumed proportion differential (\u03C0\u2081)",
          value = 0.10,
          min = 0.001,
          max = 0.9,
          step = 0.05
        ),
        numericInput(
          ns("mdd_target_power"),
          "Target power",
          value = 0.80,
          min = 0.5,
          max = 0.99,
          step = 0.05
        ),
        numericInput(
          ns("mdd_lfc_max"),
          "Max log\u2082FC tested",
          value = 2,
          min = 0.5,
          max = 6,
          step = 0.5
        ),
        numericInput(
          ns("mdd_lfc_step"),
          "log\u2082FC grid step",
          value = 0.2,
          min = 0.05,
          max = 1,
          step = 0.05
        ),
        numericInput(
          ns("mdd_nsim"),
          "Simulations per grid point",
          value = 5,
          min = 1,
          max = 50,
          step = 1
        ),
        numericInput(
          ns("mdd_seed"),
          "Random seed",
          value = 4817,
          min = 1,
          step = 1
        ),
        checkboxInput(
          ns("mdd_missing"),
          "Include missingness + imputation",
          value = TRUE
        ),
        tags$p(
          style = "padding:0 16px;color:#adb5bd;font-size:11px;",
          "Knocks values out of each simulated matrix using the intensity-",
          "dependent dropout measured on your data, then runs the same ",
          "imputation as the main pipeline. Slower, but closer to reality."
        ),
        tags$div(
          style = "padding:0 8px;text-align:center;",
          actionButton(
            ns("run_mdd"),
            "Run MDD simulation",
            class = "btn-primary",
            style = "width:80%;font-weight:bold;margin-top:10px;margin-bottom:10px;"
          )
        ),
        textInput(
          ns("mdd_n_grid"),
          "Replicates per group to sweep",
          value = "3,4,5,6,8,10,12,15"
        ),
        tags$div(
          style = "padding:0 8px;text-align:center;",
          actionButton(
            ns("run_mdd_design"),
            "Run replicate sweep",
            class = "btn-primary",
            style = "width:80%;font-weight:bold;margin-top:4px;margin-bottom:10px;"
          )
        )
      ),
      tags$hr(style = "border-color:#2d3741;margin:4px 0;"),
      tags$div(
        style = "padding:0 8px;",
        div(
          style = "margin-bottom:8px;",
          downloadButton(
            ns("download_limma"),
            "⬇ Download Statistics Results",
            class = "dl-btn",
            style = "width:100%;text-align:left;"
          )
        ),
        div(
          style = "margin-bottom:8px;",
          downloadButton(
            ns("download_ora"),
            "⬇ Download ORA Results",
            class = "dl-btn",
            style = "width:100%;text-align:left;"
          )
        ),
        div(
          style = "margin-bottom:8px;",
          downloadButton(
            ns("download_string_network"),
            "⬇ Download Network Plot",
            class = "dl-btn",
            style = "width:100%;text-align:left;"
          )
        ),
        div(
          style = "margin-bottom:8px;",
          downloadButton(
            ns("download_all_plots"),
            "⬇ Download All Plots",
            class = "dl-btn",
            style = "width:100%;text-align:left;"
          )
        )
      )
    )
  )
}

PwrQuant_body_ui <- function(id) {
  ns <- NS(id)
  tabsetPanel(
    id = ns("tabs"),
    type = "tabs",
    tabPanel(
      "Metadata Mapping",
      fluidRow(
        box(
          title = "Sample metadata assignment",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          p(
            "Please assign each sample to a valid Condition and Batch. Double-click cells in the table to edit them. Ensure consistency in naming (e.g. 'Control' and 'Treatment')."
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_meta"),
              icon("spinner", class = "fa-spin")
            ),
            # Bootstrap makes inputs inherit the cell's text colour, so the
            # in-cell editor needs its own explicit colours to stay readable.
            tags$style(HTML(sprintf(
              "#%s td input { color:#1a1a1a !important; background-color:#fff !important; }",
              ns("metadata_table")
            ))),
            DT::dataTableOutput(ns("metadata_table"))
          )
        ),
        box(
          title = "Sample removal",
          status = "warning",
          solidHeader = TRUE,
          width = 12,
          p(
            "Samples selected here are dropped from the abundance matrix before ",
            "any further step (QC, normalization, batch correction, limma, MDD ",
            "simulation, enrichment and all plots). Removal is reversible: ",
            "deselect a sample to bring it back."
          ),
          selectizeInput(
            ns("exclude_samples"),
            "Samples to remove",
            choices = NULL,
            multiple = TRUE,
            width = "100%",
            options = list(placeholder = "Upload a matrix first")
          ),
          uiOutput(ns("sample_removal_status"))
        )
      )
    ),
    tabPanel(
      "Sparsity",
      fluidRow(
        box(
          title = "Data Sparsity Plot",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_sparse"),
              icon("spinner", class = "fa-spin")
            ),
            plotOutput(ns("sparsity_plot"), height = 600)
          )
        )
      )
    ),
    tabPanel(
      "Pre-processing QC",
      fluidRow(
        box(
          title = "Coefficient of Variation (CV) distributions",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_cv"),
              icon("spinner", class = "fa-spin")
            ),
            plotOutput(ns("cv_plot"), height = 500)
          )
        ),
        box(
          title = "Mean-Variance relationship",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          p(
            "Use this plot to decide whether to enable eBayes trend. If the line (the trend) is flat, trend = FALSE is fine. If the line has a distinct slope or curve, you need trend = TRUE to avoid biased results."
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_mv"),
              icon("spinner", class = "fa-spin")
            ),
            plotOutput(ns("mv_plot"), height = 500)
          )
        ),
        box(
          title = "Raw Abundance Distribution",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_raw"),
              icon("spinner", class = "fa-spin")
            ),
            plotOutput(ns("raw_boxplots"), height = 500)
          )
        ),
        box(
          title = "Normalized Abundance Distribution",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_norm"),
              icon("spinner", class = "fa-spin")
            ),
            plotOutput(ns("norm_boxplots"), height = 500)
          )
        ),
        box(
          title = "PCA \u2014 Raw Data",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          p(
            "Principal Component Analysis of the raw log\u2082-transformed abundance matrix. Useful for inspecting sample clustering and identifying outliers before any processing."
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_pca_raw"),
              icon("spinner", class = "fa-spin")
            ),
            plotOutput(ns("pca_raw_plot"), height = 500)
          )
        ),
        box(
          title = "PCA \u2014 Post-processed Data",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          p(
            "PCA of the normalized and batch-corrected abundance matrix. Compare with the raw PCA above to verify that batch effects have been mitigated."
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_pca_proc"),
              icon("spinner", class = "fa-spin")
            ),
            plotOutput(ns("pca_processed_plot"), height = 500)
          )
        ),
        box(
          title = "PLS-DA \u2014 Raw Data",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          p(
            "Partial Least Squares Discriminant Analysis of the raw log\u2082-transformed abundance matrix. Supervised method that maximizes separation between conditions."
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_plsda_raw"),
              icon("spinner", class = "fa-spin")
            ),
            plotOutput(ns("plsda_raw_plot"), height = 500)
          )
        ),
        box(
          title = "PLS-DA \u2014 Post-processed Data",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          p(
            "PLS-DA of the normalized and batch-corrected abundance matrix. Compare with the raw PLS-DA above to assess the effect of pre-processing on class separation."
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_plsda_proc"),
              icon("spinner", class = "fa-spin")
            ),
            plotOutput(ns("plsda_processed_plot"), height = 500)
          )
        )
      )
    ),
    tabPanel(
      "Differential Abundance",
      fluidRow(
        box(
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
                ns("da_facet_ncol"),
                "Facet columns",
                value = 2,
                min = 1,
                max = 6,
                step = 1,
                width = "100%"
              )
            ),
            column(
              4,
              numericInput(
                ns("da_font_size"),
                "Font size",
                value = 16,
                min = 8,
                max = 28,
                step = 1,
                width = "100%"
              )
            ),
            column(
              4,
              selectInput(
                ns("da_theme"),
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
        )
      ),
      # Shown only after a SAM run (see output$stat_method_run).
      conditionalPanel(
        condition = sprintf("output['%s'] == 'sam'", ns("stat_method_run")),
        fluidRow(
          box(
            title = "SAM plot \u2014 observed vs expected relative difference",
            status = "primary",
            solidHeader = TRUE,
            width = 12,
            tags$p(
              style = "color:#6c757d;font-size:12px;margin-bottom:8px;",
              "Each point is a protein: its relative difference d(i) against ",
              "the value expected from the label permutations, dE(i). ",
              "Proteins further than \u0394 from the solid d = dE line (dashed ",
              "lines) are called. Proteins outside the band can still be ",
              "grey when they fail the |log\u2082FC| cutoff or rest on a fully ",
              "imputed group."
            ),
            div(class = "plot-wrap", uiOutput(ns("sam_plot_ui"))),
            tags$hr(),
            DT::dataTableOutput(ns("sam_summary_table"))
          )
        )
      ),
      fluidRow(
        box(
          title = "Bland-Altman (MA) plots",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_dap"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("dap_plot_ui"))
          )
        ),
        box(
          title = "Volcano plots",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_volcano"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("volcano_plot_ui"))
          )
        ),
        box(
          title = "Protein labels",
          status = "info",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          collapsed = TRUE,
          selectizeInput(
            ns("label_proteins"),
            "Select proteins to label in MA & Volcano plots",
            choices = NULL,
            multiple = TRUE,
            options = list(placeholder = "Type or select protein IDs...")
          )
        ),
        box(
          title = "Top differentially abundant proteins",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_barmir"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("barmir_plot_ui"))
          )
        ),
        box(
          title = "P-value distribution per contrast",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_pval_hist"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("pval_histogram_ui"))
          )
        )
      )
    ),
    tabPanel(
      "Correlation",
      fluidRow(
        box(
          title = "Advanced Contrast Correlation",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          collapsible = TRUE,
          selectInput(
            ns("adv_corr_x"),
            "X-axis contrast",
            choices = NULL
          ),
          selectInput(
            ns("adv_corr_y"),
            "Y-axis contrast",
            choices = NULL
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_adv_corr"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("adv_corr_plot_ui"))
          ),
          tags$div(
            style = "margin-top:14px;",
            tags$h5(
              style = "font-weight:700;color:#1B4965;margin-bottom:6px;",
              "Proteins in selected correlation"
            ),
            tags$p(
              style = "color:#6c757d;font-size:12px;margin-bottom:8px;",
              "Updates with the selected contrast pair. The ",
              tags$code("class"),
              " column holds the correlation status."
            ),
            DT::dataTableOutput(ns("adv_corr_table"))
          )
        )
      )
    ),
    tabPanel(
      "Power Statistics",
      # SAM run: the MDD machinery below is built on limma's eBayes fit, so
      # the SAM diagnostics take its place.
      conditionalPanel(
        condition = sprintf("output['%s'] == 'sam'", ns("stat_method_run")),
        fluidRow(
          box(
            title = "SAM diagnostics",
            status = "primary",
            solidHeader = TRUE,
            width = 12,
            tags$p(
              style = "color:#6c757d;font-size:12px;margin-bottom:8px;",
              "The minimum detectable difference (prospective simulation and ",
              "conditional MDD) is derived from limma's empirical Bayes ",
              "variance model and is not available for a SAM run. Shown ",
              "instead: the relative difference d(i) against the ",
              "gene-specific scatter s(i) \u2014 with a well-chosen s\u2080 the ",
              "spread of d(i) should not depend on s(i) \u2014 and the FDR ",
              "estimated at each threshold \u0394."
            ),
            div(class = "plot-wrap", uiOutput(ns("sam_scatter_plot_ui"))),
            tags$hr(),
            tags$h5(
              style = "font-weight:700;color:#1B4965;margin-bottom:6px;",
              "\u0394 table"
            ),
            DT::dataTableOutput(ns("sam_delta_table"))
          )
        )
      ),
      conditionalPanel(
        condition = sprintf("output['%s'] != 'sam'", ns("stat_method_run")),
        fluidRow(
          box(
            title = "Prospective MDD \u2014 simulated power curve",
            status = "primary",
            solidHeader = TRUE,
            width = 12,
            tags$p(
              style = "color:#6c757d;font-size:12px;margin-bottom:8px;",
              "Fresh datasets are simulated from the empirical Bayes prior ",
              tags$code(
                "\u03C3\u00B2 ~ d\u2080s\u2080\u00B2/\u03C7\u00B2(d\u2080)"
              ),
              ", known fold changes are spiked in, and the real design and ",
              "contrasts are run through lmFit \u2192 eBayes \u2192 BH. The MDD is the ",
              "fold change at which the pipeline reaches the target power. ",
              "Press ",
              tags$b("Run MDD simulation"),
              " in the sidebar."
            ),
            div(
              class = "plot-wrap",
              tags$div(
                class = "spinner-overlay",
                id = ns("sp_mdd"),
                icon("spinner", class = "fa-spin")
              ),
              plotOutput(ns("mdd_curve_plot"), height = 480)
            ),
            tags$hr(),
            DT::dataTableOutput(ns("mdd_summary_table"))
          )
        ),
        fluidRow(
          box(
            title = "Experimental design \u2014 MDD vs replicates per group",
            status = "primary",
            solidHeader = TRUE,
            width = 12,
            tags$p(
              style = "color:#6c757d;font-size:12px;margin-bottom:8px;",
              "Reruns the simulation on balanced designs of increasing size, ",
              "holding the estimated variance prior fixed. Use it to judge how ",
              "many replicates a target fold change would need. The prior was ",
              "estimated at the residual df of the current design, so the ",
              "small-n end is somewhat optimistic. Press ",
              tags$b("Run replicate sweep"),
              " in the sidebar."
            ),
            div(
              class = "plot-wrap",
              tags$div(
                class = "spinner-overlay",
                id = ns("sp_mdd_design"),
                icon("spinner", class = "fa-spin")
              ),
              plotOutput(ns("mdd_design_plot"), height = 480)
            ),
            tags$hr(),
            DT::dataTableOutput(ns("mdd_design_table"))
          )
        ),
        fluidRow(
          box(
            title = "Conditional sensitivity (diagnostic only)",
            status = "warning",
            solidHeader = TRUE,
            width = 12,
            tags$p(
              style = "color:#6c757d;font-size:12px;margin-bottom:8px;",
              "Per-protein minimum detectable difference at the moderated ",
              "degrees of freedom (",
              tags$code("df.residual + df.prior"),
              ") and the per-test alpha implied by the BH criterion ",
              "(",
              tags$code("FDR \u00D7 R / m"),
              "). This is conditional on the ",
              "observed variances, so it describes sensitivity after the fact ",
              "and is ",
              tags$b("not"),
              " used to call significance."
            ),
            div(
              class = "plot-wrap",
              tags$div(
                class = "spinner-overlay",
                id = ns("sp_pwr"),
                icon("spinner", class = "fa-spin")
              ),
              plotOutput(ns("limma_power_plot"), height = 600)
            )
          )
        )
      )
    ),
    tabPanel(
      "Enrichment",
      fluidRow(
        box(
          title = "GO Enrichment \u2014 enrichGO per Contrast",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          radioButtons(
            ns("go_source"),
            "Annotation source",
            choices = c(
              "Bioconductor OrgDb (pinned, offline)" = "orgdb",
              "UniProt REST API (any organism, requires UniProt accessions)" = "uniprot"
            ),
            selected = "orgdb",
            inline = TRUE
          ),
          conditionalPanel(
            condition = "input.go_source == 'uniprot'",
            ns = ns,
            tags$div(
              style = "padding:8px 14px;margin-bottom:10px;background:#2a3f54;border-radius:6px;color:#ddd;font-size:13px;",
              icon("info-circle", style = "color:#5bc0de;"),
              " GO annotations are fetched from UniProt for the quantified ",
              "UniProt accessions and tested against the quantified proteome ",
              "as background; no organism needs to be selected. Downloads are ",
              "cached locally, so only new accessions need a connection. This ",
              "source also applies to the heatmap's Cluster Enrichment. The ",
              "Interaction Network tab keeps using the organism chosen under ",
              "the OrgDb source."
            )
          ),
          fluidRow(
            column(
              3,
              conditionalPanel(
                condition = "input.go_source != 'uniprot'",
                ns = ns,
                selectInput(
                  ns("uniprot_taxon"),
                  "Organism (OrgDb)",
                  choices = pwrquant_orgdb_choices,
                  selected = "9606",
                  width = "100%"
                )
              )
            ),
            column(
              3,
              selectizeInput(
                ns("ora_contrasts"),
                "Contrasts to compare",
                choices = NULL,
                multiple = TRUE,
                options = list(placeholder = "Run limma first"),
                width = "100%"
              )
            ),
            column(
              2,
              selectInput(
                ns("ora_ontology"),
                "GO Category (ontology)",
                choices = c(
                  "All (BP + CC + MF)" = "ALL",
                  "Biological Process" = "BP",
                  "Cellular Component" = "CC",
                  "Molecular Function" = "MF"
                ),
                selected = "ALL",
                width = "100%"
              )
            ),
            column(
              2,
              numericInput(
                ns("ora_fdr_cutoff"),
                "GO term FDR cutoff",
                value = 0.2,
                min = 0.001,
                max = 1,
                step = 0.01,
                width = "100%"
              )
            ),
            column(
              2,
              numericInput(
                ns("ora_show_category"),
                "Terms per contrast",
                value = 5,
                min = 1,
                max = 30,
                step = 1,
                width = "100%"
              )
            )
          ),
          tags$p(
            style = "color:#adb5bd;font-size:12px;",
            "The organism selects the Bioconductor OrgDb (org.*) package for enrichGO ",
            "and the STRING organism in the Interaction Network tab; the package is ",
            "installed automatically on the first run if needed. enrichGO runs once ",
            "per selected contrast, so fewer contrasts (and a single GO category) ",
            "speed up the run."
          ),
          tags$div(
            style = "margin-bottom:10px;",
            actionButton(
              ns("run_ora"),
              "Start ORA",
              class = "btn-primary",
              style = "font-weight:bold;margin-right:8px;"
            ),
            downloadButton(
              ns("download_ora_plots"),
              "⬇ Download ORA Plots",
              class = "dl-btn",
              style = "text-align:left;"
            )
          ),
          tags$div(
            style = "padding:10px 14px;margin-bottom:8px;background:#2a3f54;border-radius:6px;color:#ddd;font-size:13px;",
            icon("info-circle", style = "color:#5bc0de;"),
            tags$b(" clusterProfiler enrichGO: "),
            "The significant & reliable proteins of each selected limma ",
            "contrast are tested for GO over-representation with ",
            tags$code("clusterProfiler::enrichGO()"),
            ", one call per contrast, against the shared background of all ",
            "quantified proteins. Results are stacked and shown as a ",
            tags$b("dotplot"),
            " (top terms per contrast) and a ",
            tags$b("Manhattan plot"),
            " (all enriched terms per contrast, height = -log10 adj. p-value). ",
            "Annotations come from the Bioconductor ",
            tags$code("org.*"),
            " package selected by the ",
            tags$b("Organism (OrgDb)"),
            " dropdown. Protein IDs are auto-detected as UniProt accessions ",
            "(e.g. ",
            tags$code("P12345"),
            ", ",
            tags$code("sp|P12345|TP53_HUMAN"),
            ") or gene symbols (e.g. ",
            tags$code("TP53"),
            "). Use the controls above to pick the contrasts, the GO category, the ",
            "adj. p-value cutoff, and how many terms are shown per contrast."
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_ora"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("ora_plot_ui"))
          )
        )
      )
    ),
    tabPanel(
      "Interaction Network",
      fluidRow(
        box(
          title = "Protein-Protein Interaction Network (STRING)",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          fluidRow(
            column(
              4,
              selectInput(
                ns("string_contrast"),
                "Contrast",
                choices = NULL,
                width = "100%"
              )
            ),
            column(
              4,
              radioButtons(
                ns("string_scope"),
                "Protein Set",
                choices = c(
                  "Combined (all significant)" = "combined",
                  "Increased only" = "Increased",
                  "Decreased only" = "Decreased"
                ),
                selected = "combined",
                inline = TRUE
              )
            ),
            column(
              2,
              numericInput(
                ns("string_score_threshold"),
                "Min. combined score (0-1000)",
                value = 400,
                min = 0,
                max = 1000,
                step = 50,
                width = "100%"
              )
            ),
            column(
              2,
              tags$div(
                style = "margin-top:25px;",
                actionButton(
                  ns("run_string"),
                  "Build Network",
                  class = "btn-primary",
                  style = "width:100%;font-weight:bold;"
                )
              )
            )
          ),
          tags$div(
            style = "padding:10px 14px;margin-bottom:8px;background:#2a3f54;border-radius:6px;color:#ddd;font-size:13px;",
            icon("info-circle", style = "color:#5bc0de;"),
            tags$b(" STRINGdb network: "),
            "Proteins from the selected contrast (significant & reliable, same logic as the ",
            "Overrepresentation Analysis tab) are mapped live to ",
            tags$a(
              "STRING",
              href = "https://string-db.org/",
              target = "_blank"
            ),
            " identifiers via the ",
            tags$code("STRINGdb"),
            " Bioconductor package, and rendered with ",
            tags$code("plot_network()"),
            ". Nodes are halo-colored ",
            tags$b(style = "color:#d62728;", "red"),
            " for increased and ",
            tags$b(style = "color:#1f77b4;", "blue"),
            " for decreased proteins. The organism taxon reuses the ",
            tags$b("Organism (OrgDb)"),
            " dropdown in the Enrichment tab; the ",
            tags$b("Min. combined score"),
            " field filters STRING edges by confidence (0-1000, STRING default is 400)."
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_string"),
              icon("spinner", class = "fa-spin")
            ),
            plotOutput(ns("string_network_plot"), height = 700)
          ),
          tags$hr(style = "border-color:#2d3741;margin:12px 0;"),
          tags$div(
            style = "display:flex;justify-content:space-between;align-items:center;margin-bottom:8px;",
            tags$b("Proteins that could not be mapped to STRING")
          ),
          p(
            style = "color:#adb5bd;font-size:13px;",
            "Listed for transparency \u2014 these proteins are excluded from the network above."
          ),
          div(
            class = "plot-wrap",
            DT::dataTableOutput(ns("string_unmapped_table"))
          )
        )
      )
    ),
    tabPanel(
      "Selected Proteins",
      fluidRow(
        box(
          title = "Protein abundance by condition",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          fluidRow(
            column(
              4,
              selectInput(
                ns("sel_proteins_status"),
                "Filter by statistical status",
                choices = c(
                  "All" = "All",
                  "Increased" = "Increased",
                  "Decreased" = "Decreased",
                  "Not significant" = "Not significant"
                ),
                selected = "All",
                width = "100%"
              )
            ),
            column(
              4,
              selectInput(
                ns("sel_proteins_comparison"),
                "Contrast (for status filter)",
                choices = c("All contrasts" = "All"),
                selected = "All",
                width = "100%"
              )
            ),
            column(
              4,
              numericInput(
                ns("sel_proteins_ncol"),
                "Facet columns",
                value = 3,
                min = 1,
                max = 10,
                step = 1,
                width = "100%"
              )
            )
          ),
          fluidRow(
            column(
              12,
              selectizeInput(
                ns("sel_proteins"),
                "Proteins to plot",
                choices = NULL,
                multiple = TRUE,
                options = list(placeholder = "Type or select proteins..."),
                width = "100%"
              ),
              uiOutput(ns("sel_proteins_filter_info"))
            )
          ),
          p(
            "Select proteins above to visualise their log\u2082(abundance) distributions per condition."
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_sel_prot"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("sel_prot_plot_ui"))
          )
        )
      )
    ),
    tabPanel(
      "UpSet — Proteins by Condition",
      fluidRow(
        box(
          title = "UpSet plot — proteins detected per condition",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          p(
            "A protein is considered detected in a condition if it has at least one non-missing value across all samples belonging to that condition."
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_upset"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("upset_plot_ui"))
          ),
          tags$hr(style = "border-color:#2d3741;margin:12px 0;"),
          tags$div(
            style = "display:flex;justify-content:space-between;align-items:center;margin-bottom:8px;",
            tags$b("Proteins per intersection"),
            downloadButton(
              ns("download_upset_table"),
              "⬇ Download table (.tsv)",
              class = "dl-btn"
            )
          ),
          p(
            style = "color:#adb5bd;font-size:13px;",
            "Each row lists a protein and the exact combination of conditions in which it was detected."
          ),
          div(
            class = "plot-wrap",
            DT::dataTableOutput(ns("upset_table"))
          )
        )
      )
    ),
    tabPanel(
      "Statistics Results Table",
      fluidRow(
        box(
          title = "Differential abundance — full limma / SAM results",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          p(
            style = "color:#adb5bd;font-size:13px;",
            "One row per protein and contrast. Use the column filters to search; the download exports exactly the rows currently selected by the filters above the table."
          ),
          fluidRow(
            column(
              4,
              uiOutput(ns("limma_table_comparison_ui"))
            ),
            column(
              4,
              selectInput(
                ns("limma_table_status"),
                "Status",
                choices = c(
                  "All",
                  "Significant only",
                  "Increased",
                  "Decreased",
                  "Not significant"
                ),
                selected = "All"
              )
            ),
            column(
              4,
              tags$div(
                style = "margin-top:25px;",
                downloadButton(
                  ns("download_limma_table"),
                  "⬇ Download shown rows (.tsv)",
                  class = "dl-btn"
                )
              )
            )
          ),
          div(
            class = "plot-wrap",
            DT::dataTableOutput(ns("limma_results_table"))
          )
        )
      )
    ),
    tabPanel(
      "Z-Score Heatmap",
      fluidRow(
        box(
          title = "Z-Score Protein Abundance Heatmap",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          fluidRow(
            column(
              8,
              radioButtons(
                ns("heatmap_filter"),
                "Filtering Strategy",
                choices = c(
                  "Significant & Reliable" = "sig_reliable",
                  "Top N Proteins" = "top_n"
                ),
                selected = "sig_reliable",
                inline = TRUE
              )
            ),
            column(
              4,
              conditionalPanel(
                condition = sprintf(
                  "input['%s'] == 'top_n'",
                  ns("heatmap_filter")
                ),
                numericInput(
                  ns("heatmap_top_n"),
                  "Number of proteins (N)",
                  value = 50,
                  min = 5,
                  max = 500,
                  step = 5
                )
              )
            )
          ),
          p(
            "Heatmap of Z-score transformed protein abundances with hierarchical clustering on proteins. ",
            "Samples are grouped by condition. Grey cells indicate missing values. ",
            "Use the controls above to select a filtering strategy."
          ),
          fluidRow(
            column(
              4,
              checkboxInput(
                ns("heatmap_show_clusters"),
                "Split proteins into clusters",
                value = TRUE
              )
            ),
            column(
              4,
              conditionalPanel(
                condition = sprintf(
                  "input['%s'] == true",
                  ns("heatmap_show_clusters")
                ),
                numericInput(
                  ns("heatmap_k"),
                  "Number of clusters (k)",
                  value = 4,
                  min = 2,
                  max = 20,
                  step = 1
                )
              )
            ),
            column(
              4,
              conditionalPanel(
                condition = sprintf(
                  "input['%s'] == true",
                  ns("heatmap_show_clusters")
                ),
                selectInput(
                  ns("heatmap_cluster_palette"),
                  "Cluster colour palette",
                  choices = pwrquant_palette_choices,
                  selected = "d3"
                )
              )
            )
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_heatmap"),
              icon("spinner", class = "fa-spin")
            ),
            plotOutput(ns("zscore_heatmap"), height = 700)
          )
        ),
        box(
          title = "Protein clusters",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          p(
            "Cluster membership from the same hierarchical clustering shown in the heatmap ",
            "(cluster 1 is the top block). Use the column filters to isolate a cluster, then ",
            "download either the filtered rows or the full table."
          ),
          div(
            style = "margin-bottom:10px;",
            downloadButton(
              ns("download_cluster_table"),
              "\u2b07 Download cluster table (TSV)",
              class = "dl-btn"
            )
          ),
          div(
            class = "plot-wrap",
            DT::dataTableOutput(ns("heatmap_cluster_table"))
          )
        ),
        box(
          title = "Cluster abundance profiles",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          p(
            "Mean Z-score per condition for each cluster. Thin lines are individual ",
            "proteins, the thick line is the cluster mean and the ribbon is \u00b1 1 SD. ",
            "This is the shape that defines each block of the heatmap."
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_cluster_profile"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("cluster_profile_ui"))
          )
        ),
        box(
          title = "GO enrichment of selected clusters",
          status = "primary",
          solidHeader = TRUE,
          width = 12,
          p(
            "Runs enrichGO on the proteins of the chosen clusters, one gene set per ",
            "cluster, against all quantified proteins as the background universe. ",
            "The annotation source and organism (OrgDb) are the ones selected in ",
            "the Enrichment tab."
          ),
          fluidRow(
            column(
              5,
              selectizeInput(
                ns("cluster_ora_clusters"),
                "Clusters to enrich",
                choices = NULL,
                multiple = TRUE,
                options = list(placeholder = "Select one or more clusters...")
              )
            ),
            column(
              3,
              selectInput(
                ns("cluster_ora_ontology"),
                "GO category",
                choices = c(
                  "All (BP + CC + MF)" = "ALL",
                  "Biological Process" = "BP",
                  "Cellular Component" = "CC",
                  "Molecular Function" = "MF"
                ),
                selected = "BP"
              )
            ),
            column(
              2,
              numericInput(
                ns("cluster_ora_fdr"),
                "Term FDR cutoff",
                value = 0.2,
                min = 0.001,
                max = 1,
                step = 0.01
              )
            ),
            column(
              2,
              numericInput(
                ns("cluster_ora_top_n"),
                "Terms per cluster",
                value = 8,
                min = 1,
                max = 30,
                step = 1
              )
            )
          ),
          div(
            style = "margin-bottom:10px;",
            actionButton(
              ns("run_cluster_ora"),
              "Run GO enrichment on clusters",
              class = "btn-primary",
              style = "font-weight:bold;"
            ),
            downloadButton(
              ns("download_cluster_ora"),
              "\u2b07 Download cluster GO results (TSV)",
              class = "dl-btn",
              style = "margin-left:8px;"
            )
          ),
          div(
            class = "plot-wrap",
            tags$div(
              class = "spinner-overlay",
              id = ns("sp_cluster_ora"),
              icon("spinner", class = "fa-spin")
            ),
            uiOutput(ns("cluster_ora_plot_ui"))
          ),
          div(
            class = "plot-wrap",
            DT::dataTableOutput(ns("cluster_ora_table"))
          )
        )
      )
    )
  )
}

# ── Server ───────────────────────────────────────────────────────────────────
PwrQuant_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    da_aesthetics <- reactive({
      ncol_val <- suppressWarnings(as.integer(input$da_facet_ncol %||% 2L))
      if (is.na(ncol_val) || ncol_val < 1L) {
        ncol_val <- 2L
      }
      font_size <- suppressWarnings(as.numeric(input$da_font_size %||% 16))
      if (is.na(font_size) || font_size < 6) {
        font_size <- 16
      }
      theme_name <- input$da_theme %||% "bw"
      list(
        ncol = ncol_val,
        font_size = font_size,
        theme_name = theme_name,
        theme_obj = get_da_theme(theme_name, base_size = font_size)
      )
    })

    pq_plot_h <- reactive({
      lr <- limma_results_ev()$limma_results
      req(lr, "comparison" %in% names(lr))
      n <- length(unique(lr$comparison))
      max(400L, ceiling(n / 2) * 400L)
    })

    da_plot_h <- reactive({
      lr <- limma_results_ev()$limma_results
      req(lr, "comparison" %in% names(lr))
      n <- length(unique(lr$comparison))
      ncol_val <- da_aesthetics()$ncol
      max(400L, ceiling(n / ncol_val) * 400L)
    })

    make_pq_plot_ui <- function(plot_id, height_rx = pq_plot_h) {
      renderUI({
        req(limma_results_ev())
        plotOutput(ns(plot_id), height = paste0(height_rx(), "px"))
      })
    }

    output$dap_plot_ui <- make_pq_plot_ui("dap_plot", da_plot_h)
    output$volcano_plot_ui <- make_pq_plot_ui("volcano_plot", da_plot_h)
    output$barmir_plot_ui <- make_pq_plot_ui("barmir_plot", da_plot_h)
    output$pval_histogram_ui <- make_pq_plot_ui("pval_histogram", da_plot_h)
    output$sam_plot_ui <- make_pq_plot_ui("sam_plot", da_plot_h)
    output$adv_corr_plot_ui <- make_pq_plot_ui("adv_corr_plot")
    output$sam_scatter_plot_ui <- make_pq_plot_ui("sam_scatter_plot")

    # Update contrast choices for the Selected Proteins status filter after a run
    observe({
      res <- tryCatch(limma_results_ev(), error = function(e) NULL)
      if (!is.null(res) && !is.null(res$limma_results)) {
        comps <- unique(res$limma_results$comparison)
        prev <- isolate(input$sel_proteins_comparison %||% "All")
        updateSelectInput(
          session,
          "sel_proteins_comparison",
          choices = c("All contrasts" = "All", setNames(comps, comps)),
          selected = if (prev %in% c("All", comps)) prev else "All"
        )
      } else {
        updateSelectInput(
          session,
          "sel_proteins_comparison",
          choices = c("All contrasts" = "All"),
          selected = "All"
        )
      }
    })

    # Candidate proteins for Selected Proteins tab, filtered by statistical status
    # and ranked by smallest adjusted p-value (limma: adj.P.Val; SAM: q.value)
    sel_proteins_choices <- reactive({
      req(raw_matrix())
      all_prots <- rownames(raw_matrix())
      status_filter <- input$sel_proteins_status %||% "All"

      if (identical(status_filter, "All")) {
        return(list(
          proteins = all_prots,
          auto_select = NULL,
          fdr_col = NULL,
          needs_stats = FALSE
        ))
      }

      res <- tryCatch(limma_results_ev(), error = function(e) NULL)
      if (is.null(res) || is.null(res$limma_results)) {
        return(list(
          proteins = character(0),
          auto_select = character(0),
          fdr_col = NULL,
          needs_stats = TRUE
        ))
      }

      lr <- res$limma_results
      comp_filter <- input$sel_proteins_comparison %||% "All"
      if (!identical(comp_filter, "All")) {
        lr <- lr[lr$comparison == comp_filter, , drop = FALSE]
      }

      lr <- lr[
        as.character(lr$status) == status_filter & lr$Protein %in% all_prots,
        ,
        drop = FALSE
      ]

      fdr_col <- stat_result_columns(lr)$fdr
      if (nrow(lr) > 0) {
        ord <- order(lr[[fdr_col]], -abs(lr$logFC), na.last = TRUE)
        ranked_prots <- unique(lr$Protein[ord])
      } else {
        ranked_prots <- character(0)
      }

      list(
        proteins = ranked_prots,
        auto_select = utils::head(ranked_prots, 30L),
        fdr_col = fdr_col,
        needs_stats = FALSE
      )
    })

    observe({
      info <- sel_proteins_choices()
      sel <- if (!is.null(info$auto_select)) {
        info$auto_select
      } else {
        intersect(isolate(input$sel_proteins), info$proteins)
      }
      updateSelectizeInput(
        session,
        "sel_proteins",
        choices = info$proteins,
        selected = sel,
        server = TRUE
      )
    })

    output$sel_proteins_filter_info <- renderUI({
      info <- sel_proteins_choices()
      status_filter <- input$sel_proteins_status %||% "All"
      if (isTRUE(info$needs_stats)) {
        return(tags$p(
          style = "color:#f0ad4e;font-size:12px;margin-top:-8px;",
          "Run statistical analysis (limma or SAM) first to filter proteins by status."
        ))
      }
      if (!identical(status_filter, "All")) {
        n_total <- length(info$proteins)
        n_shown <- length(info$auto_select)
        metric_lab <- if (identical(info$fdr_col, "q.value")) {
          "q-value"
        } else {
          "adjusted p-value"
        }
        return(tags$p(
          style = "color:#adb5bd;font-size:12px;margin-top:-8px;",
          sprintf(
            "%d protein(s) matching '%s' — auto-selected top %d by smallest %s.",
            n_total,
            status_filter,
            n_shown,
            metric_lab
          )
        ))
      }
      NULL
    })

    # ── Selected Proteins Plot ──────────────────────────────────────────────
    sel_prot_plot_data <- reactive({
      req(raw_matrix(), meta_edit_df(), input$sel_proteins)
      sel <- input$sel_proteins
      mat <- log2_input()
      meta <- meta_edit_df()
      disp_names <- get_display_names()
      sel_mat <- mat[rownames(mat) %in% sel, , drop = FALSE]
      req(nrow(sel_mat) > 0)

      as.data.frame(sel_mat) |>
        tibble::rownames_to_column("Protein") |>
        tidyr::pivot_longer(
          -Protein,
          names_to = "sample",
          values_to = "abundance"
        ) |>
        dplyr::mutate(
          log2_abundance = abundance,
          condition = meta$Condition[match(sample, meta$Sample)],
          display_name = disp_names[sample]
        ) |>
        dplyr::filter(!is.na(condition))
    })

    output$sel_prot_plot_ui <- renderUI({
      sel <- input$sel_proteins
      if (is.null(sel) || length(sel) == 0) {
        return(tags$p(
          style = "color:#adb5bd;text-align:center;padding:30px;",
          "Select one or more proteins above to display their abundance distributions."
        ))
      }
      ncol_val <- max(1L, as.integer(input$sel_proteins_ncol %||% 3))
      n_prots <- length(sel)
      n_rows <- ceiling(n_prots / ncol_val)
      h <- max(350, n_rows * 320)
      plotOutput(ns("sel_prot_plot"), height = paste0(h, "px"))
    })

    output$sel_prot_plot <- renderPlot({
      shinyjs::show(id = "sp_sel_prot")
      on.exit(shinyjs::hide(id = "sp_sel_prot"), add = TRUE)
      df <- sel_prot_plot_data()
      ncol_val <- max(1L, as.integer(input$sel_proteins_ncol %||% 3))

      ggplot(df, aes(x = condition, y = log2_abundance, fill = condition)) +
        geom_boxplot(outlier.alpha = 0.4, linewidth = 0.4) +
        geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
        scale_fill_manual(values = cond_colors()) +
        facet_wrap(~Protein, ncol = ncol_val, scales = "free_y") +
        labs(
          x = NULL,
          y = "log\u2082(abundance)",
          fill = "Condition"
        ) +
        theme_bw() +
        theme(
          text = element_text(size = 14),
          strip.text = element_text(face = "bold", size = 12),
          strip.background = element_blank(),
          axis.text.x = element_text(
            angle = 45,
            hjust = 1,
            face = "bold",
            color = "black"
          ),
          axis.text.y = element_text(face = "bold", color = "black"),
          axis.title = element_markdown(face = "bold"),
          legend.position = "bottom",
          legend.title = element_text(face = "bold", hjust = 0.5),
          legend.title.position = "top"
        )
    })

    ns <- session$ns

    # IDs of the spinner overlays
    spin_ids <- c(
      "sp_meta",
      "sp_sparse",
      "sp_cv",
      "sp_mv",
      "sp_raw",
      "sp_norm",
      "sp_dap",
      "sp_volcano",
      "sp_barmir",
      "sp_corr",
      "sp_pwr",
      "sp_ora",
      "sp_string",
      "sp_pca_raw",
      "sp_pca_proc",
      "sp_plsda_raw",
      "sp_plsda_proc",
      "sp_heatmap",
      "sp_cluster_profile",
      "sp_cluster_ora"
    )
    # A spinner is lowered only by the output it covers. `except` skips
    # overlays whose output will not re-render (e.g. sp_meta on a sample
    # selection change), which would otherwise stay up for good.
    show_spinners <- function(except = character(0)) {
      lapply(setdiff(spin_ids, except), function(s) shinyjs::show(id = s))
    }
    hide_spinner <- function(sid) shinyjs::hide(id = sid)
    rh <- function(expr_fn, sid) {
      on.exit(hide_spinner(sid), add = TRUE)
      expr_fn()
    }

    # ── Matrix Ingestion ─────────────────────────────────────────────────────
    # `raw_matrix_full()` is the uploaded matrix (first column = protein IDs,
    # all other columns = samples). Everything downstream uses `raw_matrix()`:
    # the same matrix minus the samples removed in the Metadata tab.
    raw_matrix_full <- reactive({
      req(input$matrix_file)
      # fread() only warns when it stops at a row with an unexpected number of
      # fields (e.g. an unquoted comma inside an ID of a comma-separated
      # file), returning the rows above it. A truncated matrix must not
      # reach the analysis, so that warning is turned into an error.
      read_warnings <- character(0)
      df <- withCallingHandlers(
        data.table::fread(
          input$matrix_file$datapath,
          header = TRUE,
          quote = ""
        ),
        warning = function(w) {
          read_warnings <<- c(read_warnings, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      )
      truncated <- grepl("Stopped early|Discarded", read_warnings)
      if (any(truncated)) {
        msg <- paste0(
          "The matrix file is malformed and was not loaded: only the first ",
          nrow(df),
          " rows could be read. A protein ID probably contains the column ",
          "separator. Re-export the matrix as tab-separated or fix the row. ",
          "Details: ",
          paste(read_warnings[truncated], collapse = " ")
        )
        message("PwrQuant matrix not loaded: ", msg)
        showNotification(msg, type = "error", duration = NULL)
        req(FALSE)
      }
      for (w in read_warnings[!truncated]) {
        warning(w, call. = FALSE)
      }

      # Drop rows without a protein ID.
      df <- df[!is.na(df[[1]]), ]

      # IDs become row names. Duplicated IDs are kept as separate rows and
      # disambiguated by make.unique() (suffixes .1, .2, ...); they are not
      # aggregated. quote = "" above disables fread's quote handling, so
      # literal leading/trailing double quotes are stripped from the IDs.
      df_clean <- df %>%
        dplyr::mutate(dplyr::across(
          1,
          ~ make.unique(gsub('^"|"$', "", as.character(.)))
        ))
      mtx <- df_clean %>%
        tibble::column_to_rownames(colnames(df_clean)[1]) %>%
        as.matrix()

      # Coerce to numeric; cells that are not numbers become NA (missing).
      mode(mtx) <- "numeric"
      return(mtx)
    })

    # Spinners are raised by explicit events, not from inside a data reactive
    # (whose first evaluation can be triggered by any consumer, at
    # unpredictable times). High priority: an overlay must be raised before
    # the render that lowers it.
    observeEvent(input$matrix_file, show_spinners(), priority = 1000)

    # ── Sample removal ───────────────────────────────────────────────────────
    # The selectize is in the static UI, not a renderUI: a dynamically created
    # input registers its value only after a UI round-trip, which would
    # invalidate `raw_matrix()` again and re-run all QC on every upload.
    # The selection is held in a reactiveVal written only when the *set*
    # changes, so a round-trip reporting the same selection invalidates
    # nothing.
    excluded_samples_rv <- reactiveVal(character(0))
    observeEvent(input$exclude_samples, ignoreNULL = FALSE, {
      sel <- as.character(input$exclude_samples)
      sel <- sort(unique(sel[!is.na(sel) & nzchar(sel)]))
      if (!identical(sel, excluded_samples_rv())) {
        excluded_samples_rv(sel)
      }
    })
    excluded_samples <- reactive(excluded_samples_rv())

    observeEvent(raw_matrix_full(), {
      samples <- colnames(raw_matrix_full())
      updateSelectizeInput(
        session,
        "exclude_samples",
        choices = samples,
        selected = intersect(isolate(excluded_samples()), samples),
        options = list(
          placeholder = "None removed \u2014 select samples to drop"
        )
      )
    })

    observeEvent(
      excluded_samples(),
      show_spinners(except = "sp_meta"),
      ignoreInit = TRUE,
      priority = 1000
    )

    raw_matrix <- reactive({
      mtx <- raw_matrix_full()
      keep <- !(colnames(mtx) %in% excluded_samples())
      # shiny::validate, fully qualified: the app attaches jsonlite, whose
      # validate() masks shiny's and rejects the NULL that need() returns on
      # success. That hard error, unhandled in an observer, would tear down
      # the session.
      shiny::validate(shiny::need(
        sum(keep) >= 2,
        "At least two samples must be kept. Deselect some samples in the Metadata tab."
      ))
      mtx[, keep, drop = FALSE]
    })

    # ── Log2 input matrix ────────────────────────────────────────────────────
    # Single entry point for the log2 decision: every consumer (QC plots,
    # limma / SAM pipeline, exports, heatmap) takes this reactive, so a
    # pre-logged upload is never transformed twice (which would compress every
    # fold change toward zero).
    # Raw intensities are transformed as log2(x + 1). The pseudo-count keeps
    # zeros finite: a raw 0 becomes the value 0, not NA, so it counts as an
    # observed (very low) abundance in the valid-value filter, imputation and
    # the tests. Only TMM treats it as a non-detect. Upload zeros as NA/empty
    # cells if they mean "not detected". Matrices flagged as already log2 are
    # used as they are.
    already_log2 <- reactive(isTRUE(input$already_log2))

    log2_input <- reactive({
      mtx <- raw_matrix()
      if (already_log2()) mtx else log2(mtx + 1)
    })

    # Heuristic check of the checkbox: a maximum above 100 looks like raw
    # intensities, one below 40 like log2 data. Mismatches are flagged, never
    # auto-corrected.
    observeEvent(
      list(raw_matrix_full(), input$already_log2),
      {
        mtx <- raw_matrix_full()
        req(mtx)
        mx <- suppressWarnings(max(mtx, na.rm = TRUE))
        if (!is.finite(mx)) {
          return()
        }
        if (isTRUE(input$already_log2) && mx > 100) {
          showNotification(
            sprintf(
              "'Already log2-transformed' is ticked, but the maximum value is %.3g. That looks like raw intensities - if so, untick the box.",
              mx
            ),
            type = "warning",
            duration = 12
          )
        } else if (!isTRUE(input$already_log2) && mx < 40) {
          showNotification(
            sprintf(
              "The maximum value in the matrix is %.3g, which looks like log2 data. If the matrix is already log-transformed, tick 'Matrix is already log2-transformed' to avoid transforming it twice.",
              mx
            ),
            type = "warning",
            duration = 12
          )
        }
      },
      ignoreInit = FALSE
    )

    # Replicates per condition among the retained samples. A condition needs
    # >= 2 to contribute to the within-group variance, so sample removal that
    # leaves a condition with one sample (or none) is surfaced.
    condition_replicates <- reactive({
      meta <- meta_edit_df()
      req(nrow(meta) > 0)
      tibble::tibble(Condition = meta$Condition) |>
        dplyr::count(Condition, name = "n")
    })

    thin_conditions <- reactive({
      condition_replicates() |> dplyr::filter(n < 2)
    })

    # Conditions that existed before removal but have no samples left.
    emptied_conditions <- reactive({
      all_meta <- meta_all()
      req(all_meta)
      setdiff(unique(all_meta$Condition), unique(meta_edit_df()$Condition))
    })

    output$sample_removal_status <- renderUI({
      req(raw_matrix_full())
      n_total <- ncol(raw_matrix_full())
      removed <- intersect(excluded_samples(), colnames(raw_matrix_full()))

      summary_txt <- if (length(removed) == 0) {
        sprintf("All %d samples are included in the analysis.", n_total)
      } else {
        sprintf(
          "%d of %d samples removed (%s). %d samples will be analysed.",
          length(removed),
          n_total,
          paste(removed, collapse = ", "),
          n_total - length(removed)
        )
      }

      thin <- thin_conditions()
      emptied <- emptied_conditions()

      warn_tags <- NULL
      if (length(emptied) > 0) {
        warn_tags <- c(
          warn_tags,
          list(tags$p(
            style = "color:#d9534f;font-weight:600;margin-bottom:4px;",
            sprintf(
              "No samples left in condition(s): %s. Any contrast using them cannot be fitted.",
              paste(emptied, collapse = ", ")
            )
          ))
        )
      }
      if (nrow(thin) > 0) {
        warn_tags <- c(
          warn_tags,
          list(tags$p(
            style = "color:#d9534f;font-weight:600;margin-bottom:4px;",
            sprintf(
              "Fewer than 2 replicates left in condition(s): %s. limma cannot estimate within-group variance for them \u2014 restore a sample or merge conditions.",
              paste(
                sprintf("%s (n = %d)", thin$Condition, thin$n),
                collapse = ", "
              )
            )
          ))
        )
      }

      tags$div(
        style = "margin-top:8px;",
        warn_tags,
        tags$p(style = "margin-bottom:0;", summary_txt)
      )
    })

    # Same check as a transient notification, so the warning is seen from
    # any tab.
    observeEvent(excluded_samples(), ignoreInit = TRUE, {
      thin <- thin_conditions()
      emptied <- emptied_conditions()
      msgs <- character(0)
      if (length(emptied) > 0) {
        msgs <- c(
          msgs,
          sprintf("no samples left in: %s", paste(emptied, collapse = ", "))
        )
      }
      if (nrow(thin) > 0) {
        msgs <- c(
          msgs,
          sprintf(
            "fewer than 2 replicates in: %s",
            paste(
              sprintf("%s (n = %d)", thin$Condition, thin$n),
              collapse = ", "
            )
          )
        )
      }
      if (length(msgs) > 0) {
        showNotification(
          paste0(
            "Sample removal left ",
            paste(msgs, collapse = "; "),
            ". limma needs at least 2 replicates per condition."
          ),
          type = "warning",
          duration = 12
        )
      }
    })

    # ── Metadata Mapping ─────────────────────────────────────────────────────
    metadata_base <- reactive({
      req(raw_matrix_full())
      samples <- colnames(raw_matrix_full())

      # Construct default data.frame for DT with an editable Display_Name column
      df <- data.frame(
        Sample = samples,
        Display_Name = samples,
        Condition = "Control",
        Batch = "1",
        stringsAsFactors = FALSE
      )
      df
    })

    output$metadata_table <- DT::renderDataTable({
      rh(
        function() {
          req(metadata_base())
          DT::datatable(
            metadata_base(),
            editable = list(
              target = "cell",
              disable = list(columns = c(0)) # Disable editing of the Sample (original ID) column
            ),
            rownames = FALSE,
            # Row selection is unused here, and its white-on-blue styling
            # blanks out the row and the cell editor on double-click.
            selection = "none",
            options = list(
              dom = "t",
              paging = FALSE,
              ordering = FALSE,
              autoWidth = FALSE,
              scrollX = TRUE
            ),
            class = "display compact"
          )
        },
        "sp_meta"
      )
    })

    # Reactive value to capture the edited table (all uploaded samples).
    meta_all <- reactiveVal()

    # Metadata restricted to the samples actually being analysed. Every
    # downstream consumer uses this, so removed samples cannot leak into a
    # condition list, a contrast, a colour mapping or a plot.
    meta_edit_df <- reactive({
      df <- meta_all()
      req(df)
      df[!(df$Sample %in% excluded_samples()), , drop = FALSE]
    })
    # Cached OrgDb object, keyed on the taxon ID: reloaded only when the
    # organism changes.
    go_background_cache <- reactiveVal(NULL)
    # Cached STRINGdb instance, keyed on (species, score_threshold): rebuilt
    # (and its metadata re-downloaded) only when either changes.
    string_db_cache <- reactiveVal(NULL)

    observeEvent(metadata_base(), {
      meta_all(metadata_base())
    })

    observeEvent(input$metadata_table_cell_edit, {
      info <- input$metadata_table_cell_edit
      df <- meta_all()
      df[info$row, info$col + 1] <- info$value # +1 because rownames=FALSE but column index is 0-based in JS
      meta_all(df)
    })

    # Helper: get display name lookup from metadata
    get_display_names <- reactive({
      req(meta_edit_df())
      meta <- meta_edit_df()
      setNames(meta$Display_Name, meta$Sample)
    })

    # Helper: named colour vector for conditions based on selected ggsci palette
    cond_colors <- reactive({
      req(meta_edit_df())
      conds <- unique(meta_edit_df()$Condition)
      n <- length(conds)
      pal <- input$cond_palette %||% "npg"
      cols <- get_palette_colors(pal, n)
      setNames(cols[seq_len(n)], conds)
    })

    # ── Contrast UI ──────────────────────────────────────────────────────────
    output$contrasts_ui <- renderUI({
      req(meta_edit_df())
      conds <- unique(meta_edit_df()$Condition)
      if (length(conds) < 2) {
        return(tags$p(
          "Define at least 2 distinct conditions in the table above to configure contrasts.",
          style = "color:orange;"
        ))
      }

      tagList(
        selectizeInput(
          ns("contrast_pairs"),
          "Select Contrasts (e.g. Treat vs Control)",
          choices = NULL,
          multiple = TRUE,
          options = list(create = TRUE, placeholder = "Treat vs Control")
        )
      )
    })

    observe({
      req(meta_edit_df())
      conds <- unique(meta_edit_df()$Condition)
      if (length(conds) >= 2) {
        suggs <- contrast_pair_labels(conds)$label
        updateSelectizeInput(
          session,
          "contrast_pairs",
          choices = suggs,
          selected = suggs[1],
          server = TRUE
        )
      }
    })

    # ── Sparsity Plot ────────────────────────────────────────────────────────
    output$sparsity_plot <- renderPlot({
      rh(
        function() {
          req(raw_matrix(), meta_edit_df())
          pm <- as.data.frame(raw_matrix())
          disp_names <- get_display_names()
          colnames(pm) <- disp_names[colnames(pm)]
          naniar::vis_miss(pm) +
            labs(x = NULL, y = "Number of proteins") +
            theme(
              text = element_text(size = 20),
              axis.text.y = element_text(
                color = "black",
                vjust = 1,
                face = "bold"
              ),
              axis.text.x = element_text(
                angle = 90,
                color = "black",
                face = "bold"
              ),
              axis.title = element_text(color = "black", face = "bold"),
              line = element_blank(),
              panel.background = element_blank()
            )
        },
        "sp_sparse"
      )
    })

    # ── Live Preprocessing Metrics ───────────────────────────────────────────
    cv_results_live <- reactive({
      req(raw_matrix(), meta_edit_df())
      raw <- raw_matrix()
      meta <- meta_edit_df()
      group_labels <- meta$Condition[match(colnames(raw), meta$Sample)]

      # CV on the linear scale (log2 input back-transformed; includes the +1
      # pseudo-count for raw uploads), before any filtering, imputation or
      # normalization.
      log2_matrix <- log2_input()
      cv <- compute_cv_mtx_fast(2^log2_matrix, group_labels) |>
        rownames_to_column("protein") |>
        pivot_longer(-protein, names_to = "condition", values_to = "CV") |>
        dplyr::mutate(condition = sub("^CV_", "", condition))
      cv
    })

    # ── Live Mean-Variance Metrics (per protein, faceted by condition) ─────────
    mv_results_live <- reactive({
      req(raw_matrix(), meta_edit_df())
      raw <- raw_matrix()
      meta <- meta_edit_df()
      group_labels <- meta$Condition[match(colnames(raw), meta$Sample)]
      log2_matrix <- log2_input()

      # Per condition: each protein's mean and variance of the log2 values
      # (NAs dropped; variance is NA with fewer than 2 values).
      mv_list <- lapply(unique(group_labels), function(g) {
        g_cols <- which(group_labels == g)
        g_mat <- log2_matrix[, g_cols, drop = FALSE]
        data.frame(
          protein = rownames(log2_matrix),
          condition = g,
          mean_abundance = rowMeans(g_mat, na.rm = TRUE),
          variance = apply(g_mat, 1, var, na.rm = TRUE),
          stringsAsFactors = FALSE
        )
      })
      mv_df <- do.call(rbind, mv_list)
      mv_df[!is.na(mv_df$mean_abundance) & !is.na(mv_df$variance), ]
    })

    # ── Master Analytical Engine ─────────────────────────────────────────────
    # Order of operations on the log2 matrix; each step feeds the next:
    #   1. groupwise valid-value filter
    #   2. imputation (limma robust mode, or SAM with imputation) + downshift
    #   3. ComBat batch correction (more than one batch)
    #   4. between-sample normalization
    #   5. design and contrasts
    #   6. limma (lmFit -> eBayes -> BH) or SAM (permutation FDR)
    #   7. conditional MDD (limma only)
    #   8. significance status
    # Imputation comes before batch correction and normalization: imputed
    # values are drawn on the un-normalized scale, then corrected and
    # normalized like observed ones.
    limma_results_ev <- eventReactive(input$run_limma, {
      req(raw_matrix(), meta_edit_df(), input$contrast_pairs)
      # "limma" when the selector is absent (e.g. inputs set programmatically).
      stat_method <- input$stat_method %||% "limma"
      stat_label <- if (stat_method == "sam") "SAM" else "limma"

      # Resolve the contrasts up front. Condition names are free text, so from
      # here on a contrast's groups are read from its weights, never recovered
      # by matching names inside its label.
      contrast_matrix <- tryCatch(
        build_contrast_matrix(
          input$contrast_pairs,
          levels(factor(meta_edit_df()$Condition[match(
            colnames(raw_matrix()),
            meta_edit_df()$Sample
          )]))
        ),
        error = function(e) {
          message("PwrQuant ", stat_label, " not run: ", conditionMessage(e))
          showNotification(
            paste0("Cannot run ", stat_label, ": ", conditionMessage(e)),
            type = "error",
            duration = 15
          )
          NULL
        }
      )
      req(contrast_matrix)

      # Refuse a contrast involving a condition with fewer than 2 replicates:
      # that condition contributes nothing to the variance estimate, and with
      # no replication at all the residual df would be zero.
      thin <- thin_conditions()
      if (nrow(thin) > 0) {
        thin_used <- intersect(
          thin$Condition,
          rownames(contrast_matrix)[rowSums(contrast_matrix != 0) > 0]
        )
        if (length(thin_used) > 0) {
          thin_msg <- sprintf(
            "condition(s) %s have fewer than 2 replicates after sample removal.",
            paste(
              sprintf(
                "%s (n = %d)",
                thin_used,
                thin$n[match(thin_used, thin$Condition)]
              ),
              collapse = ", "
            )
          )
          message("PwrQuant ", stat_label, " not run: ", thin_msg)
          showNotification(
            paste0("Cannot run ", stat_label, ": ", thin_msg),
            type = "error",
            duration = 15
          )
          req(FALSE)
        }
      }

      withProgress(
        message = sprintf("Executing %s pipeline...", stat_label),
        value = 0,
        {
          incProgress(0.1, detail = "Parsing matrix and metadata")
          # 1. Parse Data & Metadata
          raw <- raw_matrix()
          meta <- meta_edit_df()
          group_labels <- meta$Condition[match(colnames(raw), meta$Sample)]
          batch_labels <- meta$Batch[match(colnames(raw), meta$Sample)]
          log2_matrix <- log2_input()
          n_proteins_input <- nrow(log2_matrix)

          # 1b. Valid-value filter: a protein is kept only if EVERY condition
          # has at least min_valid_pct % observed values. All conditions of
          # the analysed samples count, including those in no selected
          # contrast. 0 disables the filter.
          min_pct <- input$min_valid_pct
          if (!is.null(min_pct) && min_pct > 0) {
            keep_protein <- rep(TRUE, nrow(log2_matrix))
            for (g in unique(group_labels)) {
              g_cols <- which(group_labels == g)
              valid_prop <- rowMeans(
                !is.na(log2_matrix[, g_cols, drop = FALSE])
              )
              keep_protein <- keep_protein & (valid_prop >= min_pct / 100)
            }
            log2_matrix <- log2_matrix[keep_protein, , drop = FALSE]
          }

          # 2. Imputation (see groupwise_imputation for the methods)
          reg_method <- ifelse(
            identical(input$limma_method, "robust"),
            "robust",
            "ls"
          )
          # limma: imputation only in robust mode; least squares is fitted on
          # the observed values. SAM has no regression method, so imputation
          # is its own choice there (default: none).
          sam_imputation <- input$sam_imputation %||% "none"
          do_impute <- if (stat_method == "sam") {
            sam_imputation != "none"
          } else {
            reg_method == "robust"
          }

          # Mask of "protein has no observed value in this condition", taken
          # before imputation and used in step 8 to flag imputation-driven
          # results. NULL without imputation: limma and SAM then work on the
          # observed values, so there is nothing to flag.
          group_na_mask <- NULL
          if (do_impute) {
            rn <- rownames(log2_matrix)
            if (is.null(rn)) {
              rn <- as.character(seq_len(nrow(log2_matrix)))
            }
            # Proteins x conditions. A matrix rather than a data frame, so a
            # condition name can never collide with an identifier column.
            group_na_mask <- vapply(
              unique(group_labels),
              function(g) {
                g_cols <- which(group_labels == g)
                rowSums(!is.na(log2_matrix[, g_cols, drop = FALSE])) == 0
              },
              logical(nrow(log2_matrix))
            )
            group_na_mask <- matrix(
              group_na_mask,
              nrow = nrow(log2_matrix),
              dimnames = list(rn, unique(group_labels))
            )
          }

          if (do_impute) {
            imp_method <- if (stat_method == "sam") {
              sam_imputation
            } else {
              input$imputation_method %||% "minprob"
            }
            imp_labels <- c(
              knn = "KNN imputation",
              minprob = "MinProb imputation",
              missforest = "missForest imputation",
              bpca = "Bayesian PCA imputation (global)"
            )
            incProgress(
              0.15,
              detail = paste0(
                if (stat_method == "sam") "SAM" else "Robust regression",
                ": performing ",
                imp_labels[imp_method]
              )
            )
            # Imputation and downshift share one fixed seed (123), so every
            # random fill (MinProb draws, downshift draws) is reproducible
            # for the same matrix, sample order and settings. The session's
            # RNG state is restored afterwards.
            with_local_seed(123L, {
              imputed_matrix <- groupwise_imputation_fast(
                log2_matrix,
                group_labels,
                method = imp_method
              )

              # Downshift for the cells imputation left NA (protein
              # unobserved in a whole condition; with bpca, in every
              # sample): draws from a normal with mean (global min - 1) and
              # SD 0.3 in log2 units, the global min being that of the
              # imputed matrix. Contrasts resting on such cells are flagged
              # imputation-driven in step 8.
              global_min <- min(imputed_matrix, na.rm = TRUE)
              imputed_matrix_shifted <- imputed_matrix
              for (i in seq_len(nrow(imputed_matrix_shifted))) {
                na_idx <- which(is.na(imputed_matrix_shifted[i, ]))
                if (length(na_idx) > 0) {
                  imputed_matrix_shifted[i, na_idx] <- rnorm(
                    length(na_idx),
                    mean = global_min - 1,
                    sd = 0.3
                  )
                }
              }
            })
          } else {
            incProgress(
              0.2,
              detail = "Skipping imputation (using observed values only)"
            )
            imputed_matrix_shifted <- log2_matrix
          }

          # 3. Batch correction: parametric empirical Bayes ComBat on the
          # Batch column, only with more than one batch.
          # mod = NULL: condition is not given as a covariate, so ComBat does
          # not protect condition differences. If conditions are unevenly
          # spread over batches, part of the biological effect can be removed
          # with the batch effect.
          # The design in step 5 has no batch term, so the residual df of the
          # tests do not account for the batch parameters estimated here.
          # On error the uncorrected matrix is used, with a warning.
          n_batches <- length(unique(batch_labels))
          combat_failed <- FALSE
          if (n_batches > 1) {
            incProgress(0.35, detail = "Calculating ComBat batch correction")
            batch_obj <- tryCatch(
              {
                sva::ComBat(
                  dat = imputed_matrix_shifted,
                  batch = as.character(batch_labels),
                  mod = NULL,
                  par.prior = TRUE,
                  prior.plots = FALSE
                )
              },
              error = function(e) {
                combat_failed <<- TRUE
                warning(
                  "ComBat failed or invalid NA structure: bypassing ComBat correction: ",
                  e$message
                )
                return(imputed_matrix_shifted)
              }
            )
          } else {
            incProgress(
              0.35,
              detail = "Single batch detected — skipping ComBat"
            )
            showNotification(
              "Only 1 batch detected: ComBat batch correction was skipped.",
              type = "warning",
              duration = 8
            )
            batch_obj <- imputed_matrix_shifted
          }
          mtx_batch_correct <- as.data.frame(batch_obj)

          # 4. Between-sample normalization of the (imputed, batch-corrected)
          # log2 matrix, via limma::normalizeBetweenArrays:
          #   "quantile" - identical distribution in every sample;
          #   "scale"    - equal sample medians (limma::normalizeMedianValues):
          #                each sample is DIVIDED by its median relative to
          #                the geometric mean of the medians. On log2 values
          #                this rescales the log intensities; it is not an
          #                additive median shift;
          #   "none"     - matrix unchanged;
          #   otherwise  - cyclic loess (also the fallback for unknown values).
          # TMM: see tmm_normalize_log2().
          incProgress(0.5, detail = "Normalizing Arrays")
          norm_meth <- input$norm_method
          if (norm_meth == "quantile") {
            limma_mtx <- limma::normalizeBetweenArrays(
              as.matrix(mtx_batch_correct),
              method = "quantile"
            ) %>%
              as.data.frame()
          } else if (norm_meth == "scale") {
            limma_mtx <- limma::normalizeBetweenArrays(
              as.matrix(mtx_batch_correct),
              method = "scale"
            ) %>%
              as.data.frame()
          } else if (norm_meth == "none") {
            limma_mtx <- limma::normalizeBetweenArrays(
              as.matrix(mtx_batch_correct),
              method = "none"
            ) %>%
              as.data.frame()
          } else if (norm_meth == "TMM") {
            incProgress(
              0,
              detail = "TMM: pairwise complete-case scaling factors"
            )
            tmm_mtx <- withCallingHandlers(
              tmm_normalize_log2(as.matrix(mtx_batch_correct)),
              warning = function(w) {
                showNotification(
                  conditionMessage(w),
                  type = "warning",
                  duration = 12
                )
                invokeRestart("muffleWarning")
              }
            )
            tmm_info <- attr(tmm_mtx, "tmm")
            showNotification(
              sprintf(
                "TMM: reference sample '%s'; scaling factors %.2f–%.2f; shared detected proteins per sample %d–%d.",
                tmm_info$sample[tmm_info$is_reference],
                min(tmm_info$scale_factor),
                max(tmm_info$scale_factor),
                min(tmm_info$n_shared[!tmm_info$is_reference]),
                max(tmm_info$n_shared[!tmm_info$is_reference])
              ),
              type = "message",
              duration = 12
            )
            limma_mtx <- as.data.frame(tmm_mtx)
          } else {
            limma_mtx <- limma::normalizeBetweenArrays(
              as.matrix(mtx_batch_correct),
              method = "cyclicloess"
            ) %>%
              as.data.frame()
          }

          # 5. Design and contrasts. Cell-means model ~ 0 + condition: one
          # coefficient (mean log2 abundance) per condition, no batch or other
          # covariate. Contrasts are weights over those coefficients.
          incProgress(0.65, detail = "Building Linear Models")
          design_groups <- factor(group_labels)
          design <- model.matrix(~ 0 + design_groups)
          colnames(design) <- levels(design_groups)

          contrast_matrix <- contrast_matrix[colnames(design), , drop = FALSE]
          clean_contrasts <- colnames(contrast_matrix)

          # Significance thresholds. Invalid inputs fall back to FDR 0.05 and
          # |log2FC| 0 (no effect-size cutoff).
          sig_fdr <- input$sig_fdr %||% 0.05
          if (!is.numeric(sig_fdr) || is.na(sig_fdr) || sig_fdr <= 0) {
            sig_fdr <- 0.05
          }
          sig_lfc <- input$sig_lfc %||% 0
          if (!is.numeric(sig_lfc) || is.na(sig_lfc) || sig_lfc < 0) {
            sig_lfc <- 0
          }

          use_trend <- NA
          n_trend_excluded <- 0L
          contrast_fit <- NULL
          sam_fit <- NULL
          sam_params <- NULL
          if (stat_method == "sam") {
            # 6. SAM on the normalized matrix: relative difference d(i) and
            # permutation FDR per contrast (see run_sam / sam_contrast).
            # Inputs below their lower bound fall back to the default:
            # permutations 1000 (minimum 10, capped at 5000), s0 percentile
            # 5 % (entered in percent), manual delta 1, seed 6143.
            incProgress(0.7, detail = "SAM: permuting sample labels")
            num_or <- function(x, default, lower) {
              if (is.numeric(x) && length(x) == 1 && !is.na(x) && x >= lower) {
                x
              } else {
                default
              }
            }
            sam_params <- list(
              n_perm = min(5000, round(num_or(input$sam_nperm, 1000, 10))),
              s0_mode = input$sam_s0_mode %||% "auto",
              s0_perc = min(1, num_or(input$sam_s0_perc, 5, 0) / 100),
              fdr_method = input$sam_fdr_method %||% "samr",
              # NULL = pick delta from the target FDR.
              delta = if (identical(input$sam_delta_mode, "manual")) {
                num_or(input$sam_delta, 1, 0)
              },
              seed = round(num_or(input$sam_seed, 6143, 1)),
              # Permute within batches when there is more than one batch,
              # unless switched off; NULL = unrestricted permutations. The
              # matrix itself was already batch-corrected in step 3.
              block = if (!isFALSE(input$sam_block_batch) && n_batches > 1) {
                as.character(batch_labels)
              }
            )
            sam_fit <- tryCatch(
              run_sam(
                as.matrix(limma_mtx),
                group_labels,
                contrast_matrix,
                s0_mode = sam_params$s0_mode,
                s0_perc = sam_params$s0_perc,
                seed = sam_params$seed,
                n_perm = sam_params$n_perm,
                block = sam_params$block,
                fdr_method = sam_params$fdr_method,
                fdr = sig_fdr,
                delta = sam_params$delta
              ),
              error = function(e) {
                message("PwrQuant SAM not run: ", conditionMessage(e))
                showNotification(
                  paste("Cannot run SAM:", conditionMessage(e)),
                  type = "error",
                  duration = 15
                )
                NULL
              }
            )
            req(sam_fit)
            unblocked <- sam_fit$summary$comparison[!sam_fit$summary$blocked]
            if (!is.null(sam_params$block) && length(unblocked) > 0) {
              showNotification(
                sprintf(
                  "SAM: balanced permutations were not possible for %s (its samples share one batch, or batch is confounded with condition); unrestricted permutations were used.",
                  paste(unblocked, collapse = ", ")
                ),
                type = "warning",
                duration = 12
              )
            }
            # Fewer than 50 usable labellings: the null distribution, and with
            # it the p-values and FDR, is coarse.
            coarse <- sam_fit$summary[
              sam_fit$summary$n_perm < 50,
              ,
              drop = FALSE
            ]
            if (nrow(coarse) > 0) {
              showNotification(
                sprintf(
                  "SAM: only %s distinct label permutations exist for %s. FDR and p-values are coarse with so few replicates.",
                  paste(unique(coarse$n_perm), collapse = "/"),
                  paste(coarse$comparison, collapse = ", ")
                ),
                type = "warning",
                duration = 12
              )
            }
            power_stats <- sam_fit$results
          } else {
            # 6. limma. One linear model per protein: least squares on the
            # observed values ("ls"), or robust M-estimation, which
            # down-weights outlying samples ("robust", on the imputed matrix).
            # eBayes then moderates each protein's variance towards a common
            # prior; with trend = TRUE the prior follows mean abundance
            # (limma-trend). eBayes' own robust option is not used. p-values
            # are BH-adjusted within each contrast (extract_power_stats).
            fit_model <- limma::lmFit(limma_mtx, design, method = reg_method)
            contrast_fit <- limma::contrasts.fit(fit_model, contrast_matrix)

            use_trend <- as.logical(input$trend_param)

            if (use_trend) {
              # eBayes(trend = TRUE) fails on NA sigma or Amean (e.g. no
              # residual df left after missing values). Those proteins are
              # dropped here and are absent from the results; their number
              # goes to the run log as n_trend_excluded.
              valid_idx <- which(
                !is.na(contrast_fit$sigma) & !is.na(contrast_fit$Amean)
              )
              n_trend_excluded <- nrow(contrast_fit) - length(valid_idx)
              contrast_fit <- contrast_fit[valid_idx, ]
            }

            contrast_fit <- limma::eBayes(contrast_fit, trend = use_trend)

            # 7. Conditional MDD at 80 % power: a descriptive diagnostic, not
            # a filter (see extract_power_stats).
            incProgress(0.8, detail = "Calculating conditional MDD")
            power_stats <- extract_power_stats_fast(
              contrast_fit,
              fdr = sig_fdr,
              target_power = 0.80
            )
          }

          # 8. Significance status
          incProgress(0.9, detail = "Isolating significance mappings")
          limma_results <- power_stats %>%
            left_join(contrast_group_table(contrast_matrix), by = "comparison")
          # FDR criterion per method. limma: BH-adjusted p <= sig_fdr. SAM: its
          # own call (q-value <= sig_fdr, or the manual delta). The
          # effect-size cutoff and the imputation rule below are shared.
          limma_results$fdr_pass <- if (stat_method == "sam") {
            limma_results$sam_called
          } else {
            limma_results$adj.P.Val <= sig_fdr
          }

          if (!is.null(group_na_mask)) {
            # Imputation-driven, proteins x contrasts: TRUE when any condition
            # with non-zero weight in the contrast had no observed value for
            # the protein, i.e. one side of the effect is entirely imputed.
            # Such results keep their statistics but are set to
            # "Not significant" below.
            driven <- (group_na_mask[,
              rownames(contrast_matrix),
              drop = FALSE
            ] %*%
              (contrast_matrix != 0)) >
              0
            limma_results$imputation_driven <- driven[cbind(
              match(limma_results$Protein, rownames(driven)),
              match(limma_results$comparison, colnames(driven))
            )]
          } else {
            # No imputation was performed: nothing can be imputation-driven.
            limma_results$imputation_driven <- FALSE
          }

          limma_results <- limma_results %>%
            dplyr::mutate(
              # Increased / Decreased = FDR criterion AND |logFC| >= sig_lfc AND
              # not imputation-driven. The |logFC| cutoff filters on the point
              # estimate after testing against zero; it is not a test against
              # the cutoff (cf. limma::treat). The conditional MDD is
              # deliberately left out: gating on it would add a second,
              # undisclosed threshold on the same moderated t statistic.
              status = case_when(
                imputation_driven %in% TRUE ~ "Not significant",
                logFC > 0 & fdr_pass & abs(logFC) >= sig_lfc ~
                  "Increased",
                logFC < 0 & fdr_pass & abs(logFC) >= sig_lfc ~
                  "Decreased",
                TRUE ~ "Not significant"
              ),
              status = factor(
                status,
                levels = c("Decreased", "Not significant", "Increased")
              )
            ) %>%
            dplyr::select(-fdr_pass)

          incProgress(1.0, detail = "Complete.")

          # Write the run's parameters and sample metadata to the session log
          # (included in "Download Log History").
          grp_n <- table(group_labels)
          message(paste(
            c(
              format_limma_params_log(
                method = stat_label,
                p = c(
                  list(
                    input_file = input$matrix_file$name,
                    already_log2 = already_log2(),
                    n_samples = ncol(log2_matrix),
                    samples_per_group = paste0(
                      names(grp_n),
                      " = ",
                      as.integer(grp_n)
                    ),
                    n_proteins_input = n_proteins_input,
                    min_valid_pct = input$min_valid_pct %||% 0,
                    n_proteins_filtered = nrow(log2_matrix),
                    regression_method = if (stat_method == "sam") {
                      "n/a (SAM)"
                    } else {
                      reg_method
                    },
                    imputation = if (do_impute) {
                      paste0(imp_labels[[imp_method]], " (groupwise)")
                    } else if (stat_method == "sam") {
                      "none (SAM on observed values)"
                    } else {
                      "none (NAs handled by lmFit)"
                    },
                    knn_k = if (do_impute) {
                      attr(imputed_matrix, "knn_k")
                    },
                    downshift = if (do_impute) {
                      sprintf(
                        "rnorm(mean = global min - 1 = %.3f, sd = 0.3), seed 123",
                        global_min - 1
                      )
                    },
                    batch_correction = if (n_batches <= 1) {
                      "none (single batch)"
                    } else if (combat_failed) {
                      sprintf(
                        "ComBat failed and was bypassed (%d batches)",
                        n_batches
                      )
                    } else {
                      sprintf(
                        "sva::ComBat, parametric prior, mod = NULL (%d batches)",
                        n_batches
                      )
                    },
                    normalization = norm_meth,
                    design = paste0(
                      "~ 0 + condition [",
                      paste(colnames(design), collapse = ", "),
                      "]"
                    ),
                    contrasts = clean_contrasts
                  ),
                  if (stat_method == "sam") {
                    list(
                      sam_permutations = sam_params$n_perm,
                      sam_permutations_used = paste0(
                        sam_fit$summary$n_perm,
                        ifelse(
                          sam_fit$summary$complete_enumeration,
                          " (complete enumeration)",
                          " (random)"
                        )
                      ),
                      sam_permutation_scheme = ifelse(
                        sam_fit$summary$blocked,
                        "balanced within batch",
                        "unrestricted"
                      ),
                      sam_s0_mode = if (sam_params$s0_mode == "percentile") {
                        sprintf("percentile (%g%%)", 100 * sam_params$s0_perc)
                      } else {
                        sam_params$s0_mode
                      },
                      sam_s0 = signif(sam_fit$summary$s0, 4),
                      sam_pi0 = signif(sam_fit$summary$pi0, 4),
                      sam_fdr_method = if (sam_params$fdr_method == "tusher") {
                        "mean false calls (Tusher 2001)"
                      } else {
                        "pi0 x median false calls"
                      },
                      sam_delta = paste0(
                        signif(sam_fit$summary$delta, 4),
                        if (is.null(sam_params$delta)) {
                          " (from target FDR)"
                        } else {
                          " (manual)"
                        }
                      ),
                      sam_seed = sam_params$seed
                    )
                  } else {
                    list(
                      ebayes_trend = use_trend,
                      n_trend_excluded = n_trend_excluded,
                      p_adjust = "BH",
                      mdd_target_power = 0.80
                    )
                  },
                  list(
                    sig_fdr = sig_fdr,
                    sig_lfc = sig_lfc,
                    limma_version = as.character(utils::packageVersion("limma"))
                  )
                )
              ),
              format_limma_metadata_log(
                meta[match(colnames(raw), meta$Sample), , drop = FALSE],
                intersect(excluded_samples(), colnames(raw_matrix_full()))
              )
            ),
            collapse = "\n"
          ))

          list(
            log2_mat = log2_matrix,
            batch_mat = mtx_batch_correct,
            norm_mat = limma_mtx,
            limma_results = limma_results,
            # "limma" or "sam": which statistics produced `limma_results`.
            stat_method = stat_method,
            # SAM only: per-contrast run summary and delta table.
            sam = if (stat_method == "sam") {
              sam_fit[c("summary", "delta_table")]
            },
            # Retained so the prospective MDD simulation can reuse the exact
            # design, contrasts and eBayes priors of this run. NULL for SAM.
            contrast_fit = contrast_fit,
            design = design,
            contrast_matrix = contrast_matrix,
            group_labels = group_labels,
            trend = use_trend,
            sig_fdr = sig_fdr,
            sig_lfc = sig_lfc,
            min_valid_pct = input$min_valid_pct %||% 0,
            # NULL when nothing was imputed (limma least squares, SAM "none").
            impute_method = if (do_impute) imp_method else NULL,
            # k selected on the real matrix, reused by the simulation.
            knn_k = if (do_impute) {
              attr(imputed_matrix, "knn_k")
            } else {
              NULL
            }
          )
        }
      )
    })

    # Which statistics produced the current results; drives the SAM / limma
    # conditional panels of the body. Not suspended, because the panels that
    # read it are the ones it hides.
    output$stat_method_run <- reactive({
      limma_results_ev()$stat_method
    })
    outputOptions(output, "stat_method_run", suspendWhenHidden = FALSE)

    # `limma_results_ev()` is lazy and would run only once a visible output
    # asks for it. Evaluating it here makes every press of the run button run,
    # and log, exactly once. Errors are caught because an unhandled error in
    # an observer tears down the session; the reactive caches them, so the
    # outputs still show the same failure.
    observeEvent(input$run_limma, {
      tryCatch(
        limma_results_ev(),
        error = function(e) {
          why <- conditionMessage(e)
          if (inherits(e, "shiny.silent.error") && !nzchar(why)) {
            # req() failure; a specific reason was logged where it was raised,
            # unless an input (matrix, metadata, contrasts) is simply missing.
            if (
              is.null(input$matrix_file) || length(input$contrast_pairs) == 0
            ) {
              message(
                "PwrQuant ",
                if (identical(input$stat_method, "sam")) "SAM" else "limma",
                " not run: matrix, metadata or contrasts missing."
              )
            }
          } else {
            message("PwrQuant limma not run: ", why)
          }
        }
      )
    })

    # ── Prospective MDD simulation ─────────────────────────────────────────

    # Abundance-dependent dropout, fitted once per run on the filtered log2
    # matrix (before imputation) and replayed onto every simulated matrix.
    missingness_model <- reactive({
      res <- limma_results_ev()
      req(res$log2_mat)
      estimate_missingness_model(as.matrix(res$log2_mat))
    })

    # Arguments shared by the single-design run and the replicate sweep. The
    # simulation reuses the run's FDR level, trend setting, imputation method
    # and KNN k. min_valid, the values a simulated protein keeps per group, is
    # min_valid_pct of the smallest group, rounded up, and at least 2.
    mdd_common_args <- function(res) {
      mm <- if (isTRUE(input$mdd_missing)) missingness_model() else NULL
      if (isTRUE(input$mdd_missing) && is.null(mm)) {
        showNotification(
          "No missing values detected: simulating complete data.",
          type = "message",
          duration = 6
        )
      }
      min_valid <- max(
        2L,
        ceiling((res$min_valid_pct %||% 0) / 100 * min(table(res$group_labels)))
      )
      list(
        trend = res$trend,
        pi1 = input$mdd_pi1 %||% 0.10,
        fdr_cutoff = res$sig_fdr,
        target_power = input$mdd_target_power %||% 0.80,
        n_sim = max(1L, as.integer(input$mdd_nsim %||% 5)),
        seed = input$mdd_seed %||% 4817,
        miss_model = mm,
        impute_method = res$impute_method,
        knn_k = res$knn_k,
        min_valid_per_group = min_valid
      )
    }

    mdd_lfc_grid <- function() {
      lfc_step <- input$mdd_lfc_step %||% 0.2
      if (!is.numeric(lfc_step) || is.na(lfc_step) || lfc_step <= 0) {
        lfc_step <- 0.2
      }
      seq(lfc_step, input$mdd_lfc_max %||% 2, by = lfc_step)
    }

    mdd_sim_ev <- eventReactive(input$run_mdd, {
      res <- limma_results_ev()
      if (identical(res$stat_method, "sam")) {
        showNotification(
          "The MDD simulation draws from limma's eBayes priors and is not available for a SAM run. Re-run the analysis with limma to use it.",
          type = "warning",
          duration = 12
        )
        req(FALSE)
      }
      req(res$contrast_fit, res$design, res$contrast_matrix)

      args <- mdd_common_args(res)
      lfc_grid <- mdd_lfc_grid()
      n_steps <- length(lfc_grid) * args$n_sim * ncol(res$contrast_matrix)

      withProgress(
        message = "Simulating power from eBayes priors...",
        value = 0,
        {
          done <- 0
          tick <- function() {
            done <<- done + 1
            if (done %% 5 == 0 || done == n_steps) {
              setProgress(
                value = done / n_steps,
                detail = sprintf("%d / %d simulations", done, n_steps)
              )
            }
          }
          do.call(
            simulate_pipeline_mdd,
            c(
              list(
                contrast_fit = res$contrast_fit,
                design = res$design,
                contrast_matrix = res$contrast_matrix,
                group_labels = res$group_labels,
                lfc_grid = lfc_grid,
                progress = tick
              ),
              args
            )
          )
        }
      )
    })

    # ── Replicate sweep for experimental design ────────────────────────────
    mdd_design_ev <- eventReactive(input$run_mdd_design, {
      res <- limma_results_ev()
      if (identical(res$stat_method, "sam")) {
        showNotification(
          "The MDD simulation draws from limma's eBayes priors and is not available for a SAM run. Re-run the analysis with limma to use it.",
          type = "warning",
          duration = 12
        )
        req(FALSE)
      }
      req(res$contrast_fit, res$design, res$contrast_matrix)

      n_grid <- suppressWarnings(as.integer(trimws(strsplit(
        as.character(input$mdd_n_grid %||% "3,4,5,6,8,10,12,15"),
        "[,;[:space:]]+"
      )[[1]])))
      n_grid <- sort(unique(n_grid[is.finite(n_grid) & n_grid >= 2]))
      # Fully qualified: the app attaches jsonlite, whose validate() masks
      # shiny's and rejects the NULL that need() returns on success.
      shiny::validate(shiny::need(
        length(n_grid) > 1,
        "Enter at least two replicate counts (>= 2), e.g. 3,4,6,8,12"
      ))

      args <- mdd_common_args(res)
      # The sweep needs only the crossing point, not the curve, so it bisects
      # over the bracket log2FC 0.05-3 (8 iterations) instead of scanning a
      # grid: a fixed number of evaluations per replicate count.
      bisect_iter <- 8L
      lfc_grid <- c(0.05, 3.0)
      n_steps <- length(n_grid) *
        (2L + bisect_iter) *
        args$n_sim *
        ncol(res$contrast_matrix)

      withProgress(
        message = "Sweeping replicate counts...",
        value = 0,
        {
          done <- 0
          tick <- function() {
            done <<- done + 1
            if (done %% 20 == 0 || done == n_steps) {
              setProgress(
                value = done / n_steps,
                detail = sprintf("%d / %d simulations", done, n_steps)
              )
            }
          }
          sweep <- do.call(
            simulate_mdd_by_replicates,
            c(
              list(
                contrast_fit = res$contrast_fit,
                design = res$design,
                contrast_matrix = res$contrast_matrix,
                n_grid = n_grid,
                lfc_grid = lfc_grid,
                search = "bisect",
                bisect_iter = bisect_iter,
                progress = tick
              ),
              args
            )
          )
          list(
            sweep = sweep,
            current_n = min(table(res$group_labels)),
            settings = args
          )
        }
      )
    })

    ora_results_ev <- eventReactive(input$run_ora, {
      req(limma_results_ev())

      withProgress(
        message = "Executing GO enrichment (enrichGO per contrast)...",
        value = 0.1,
        {
          lr <- limma_results_ev()$limma_results
          taxon_id <- trimws(input$uniprot_taxon %||% "")
          ont <- input$ora_ontology %||% "ALL"

          fdr_cutoff <- input$ora_fdr_cutoff %||% 0.2
          if (!is.numeric(fdr_cutoff) || is.na(fdr_cutoff) || fdr_cutoff <= 0) {
            fdr_cutoff <- 0.2
          }
          fdr_cutoff <- min(fdr_cutoff, 1)

          use_uniprot <- identical(input$go_source, "uniprot")
          all_ids <- unique(lr$Protein)
          go_sets <- NULL
          if (use_uniprot) {
            # 1-2 (UniProt source). GO annotations of the quantified accessions
            #    straight from UniProt; no OrgDb or organism needed.
            incProgress(0.2, detail = "Fetching GO annotations from UniProt")
            up <- prepare_uniprot_go(all_ids, ont)
            orgdb <- NULL
            go_sets <- up$go_sets
            id_res <- list(
              keytype = "UNIPROT",
              map = up$map,
              labels = go_sets$labels
            )
          } else {
            # 1. Resolve the OrgDb annotation package for this organism
            #    (installed on demand). Cached across runs unless the taxon
            #    changes.
            incProgress(0.2, detail = "Resolving organism annotation (OrgDb)")
            cached <- go_background_cache()
            if (!is.null(cached) && identical(cached$taxon, taxon_id)) {
              orgdb <- cached$orgdb
            } else {
              orgdb <- ensure_orgdb(taxon_id)
              go_background_cache(list(taxon = taxon_id, orgdb = orgdb))
            }

            # 2. Build the background universe (all quantified proteins) and
            #    pick the keyType from the resolved lookup IDs.
            incProgress(0.35, detail = "Resolving protein identifiers")
            id_res <- resolve_go_ids(extract_uniprot_lookup_id(all_ids), orgdb)
          }
          keytype <- id_res$keytype
          universe <- unique(unname(id_res$map[!is.na(id_res$map)]))

          # 3. One gene cluster per selected limma contrast: its significant &
          #    reliable proteins, mapped to the enrichment keyType. When no
          #    contrast is selected, fall back to all of them.
          selected_contrasts <- input$ora_contrasts
          sig_reliable <- lr %>%
            dplyr::filter(
              status %in% c("Increased", "Decreased")
            )
          if (!is.null(selected_contrasts) && length(selected_contrasts) > 0) {
            contrasts <- selected_contrasts
            sig_reliable <- sig_reliable %>%
              dplyr::filter(comparison %in% contrasts)
          } else {
            contrasts <- unique(lr$comparison)
          }
          # One gene set per contrast x direction, so enrichment is computed
          # separately for Increased and Decreased proteins. The list name
          # encodes contrast + direction (split back out after enrichment).
          grid <- expand.grid(
            comparison = contrasts,
            direction = c("Increased", "Decreased"),
            stringsAsFactors = FALSE
          )
          gene_clusters <- lapply(seq_len(nrow(grid)), function(i) {
            prots <- sig_reliable$Protein[
              sig_reliable$comparison == grid$comparison[i] &
                as.character(sig_reliable$status) == grid$direction[i]
            ]
            unique(extract_uniprot_lookup_id(prots))
          })
          # Keyed by grid row rather than by an encoded "contrast|direction"
          # string: contrast labels are free text and may contain any separator.
          grid$key <- sprintf("cluster_%d", seq_len(nrow(grid)))
          names(gene_clusters) <- grid$key
          gene_clusters <- gene_clusters[
            vapply(gene_clusters, length, integer(1)) > 0
          ]

          if (length(gene_clusters) == 0) {
            incProgress(1.0, detail = "No significant & reliable proteins")
            return(NULL)
          }

          # Coverage diagnostic: how many significant IDs are annotated in the
          # OrgDb under the chosen keyType.
          incProgress(0.5, detail = "Checking annotation coverage")
          query_ids <- unique(unlist(gene_clusters))
          query_ids <- query_ids[!is.na(query_ids) & nzchar(query_ids)]
          query_keys <- unname(id_res$map[query_ids])
          gene_clusters <- lapply(gene_clusters, to_go_keys, id_res = id_res)
          gene_clusters <- gene_clusters[
            vapply(gene_clusters, length, integer(1)) > 0
          ]
          if (length(gene_clusters) == 0) {
            if (use_uniprot) {
              stop(
                "None of the significant protein identifiers are UniProt ",
                "accessions, which the UniProt annotation source requires.",
                call. = FALSE
              )
            }
            stop(
              "None of the significant protein identifiers could be matched to ",
              "the selected organism's annotation package. Check that the ",
              "Organism (OrgDb) matches your samples.",
              call. = FALSE
            )
          }
          annotated <- if (use_uniprot) {
            unique(go_sets$term2gene$gene)
          } else {
            tryCatch(
              suppressWarnings(suppressMessages(
                AnnotationDbi::keys(orgdb, keytype = keytype)
              )),
              error = function(e) character(0)
            )
          }
          if (length(annotated) > 0) {
            n_ann <- sum(!is.na(query_keys) & query_keys %in% annotated)
            coverage_pct <- 100 * n_ann / length(query_ids)
            coverage_msg <- if (use_uniprot) {
              sprintf(
                "GO annotation coverage: %d of %d significant accessions (%.1f%%) have GO annotations in UniProt.",
                n_ann,
                length(query_ids),
                coverage_pct
              )
            } else {
              sprintf(
                "GO annotation coverage: %d of %d significant IDs (%.1f%%) map to the OrgDb (keyType = %s).",
                n_ann,
                length(query_ids),
                coverage_pct,
                keytype
              )
            }
            showNotification(
              coverage_msg,
              type = if (coverage_pct < 50) "warning" else "message",
              duration = 10
            )
          }

          # 4. Run enrichGO() once per selected contrast and stack the results.
          incProgress(0.7, detail = "Running enrichGO per contrast...")
          enrich_df <- tryCatch(
            run_per_contrast_enrichment(
              gene_clusters = gene_clusters,
              orgdb = orgdb,
              keytype = keytype,
              universe = universe,
              ont = ont,
              pvalue_cutoff = fdr_cutoff,
              qvalue_cutoff = fdr_cutoff,
              labels = id_res$labels,
              go_sets = go_sets
            ),
            error = function(e) {
              stop(
                "clusterProfiler enrichment failed (",
                conditionMessage(e),
                "). Verify the organism, protein identifiers, and that the ",
                "significant proteins map to the selected OrgDb keyType (",
                keytype,
                ").",
                call. = FALSE
              )
            }
          )

          if (is.null(enrich_df)) {
            incProgress(1.0, detail = "No enriched GO terms")
            stop(
              "enrichGO found no GO terms passing the adj. p-value ",
              "cutoff of ",
              fdr_cutoff,
              " for any selected contrast. Try raising the ",
              "cutoff, changing the GO category, or confirm the protein IDs ",
              "map to the selected organism.",
              call. = FALSE
            )
          }

          # Map each cluster key back to its Contrast + Direction.
          grid_row <- match(as.character(enrich_df$Group), grid$key)
          enrich_df$Contrast <- factor(
            grid$comparison[grid_row],
            levels = contrasts
          )
          enrich_df$Direction <- factor(
            grid$direction[grid_row],
            levels = c("Increased", "Decreased")
          )
          enrich_df$Group <- NULL

          incProgress(1.0, detail = "Rendering Outputs")
          list(df = enrich_df)
        }
      )
    })

    # ── STRINGdb Interaction Network ────────────────────────────────────────
    string_network_ev <- eventReactive(input$run_string, {
      req(limma_results_ev(), input$string_contrast)

      withProgress(
        message = "Building STRING interaction network...",
        value = 0.1,
        {
          lr <- limma_results_ev()$limma_results
          taxon_id <- trimws(input$uniprot_taxon %||% "")
          taxon_species <- string_taxon_for(taxon_id)
          score_threshold <- input$string_score_threshold %||% 400
          scope <- input$string_scope %||% "combined"

          incProgress(0.15, detail = "Checking STRING species coverage")
          species_check <- tryCatch(
            validate_string_species(taxon_species),
            error = function(e) NULL
          )
          if (!is.null(species_check) && isFALSE(species_check$valid)) {
            incProgress(1.0, detail = "Organism not covered by STRING")
            stop(format_unsupported_species_error(species_check), call. = FALSE)
          }

          incProgress(0.2, detail = "Filtering significant & reliable proteins")
          filtered <- lr %>%
            dplyr::filter(comparison == input$string_contrast) %>%
            dplyr::filter(status != "Not significant")
          if (scope != "combined") {
            filtered <- filtered %>% dplyr::filter(status == scope)
          }

          if (nrow(filtered) == 0) {
            incProgress(1.0, detail = "No significant & reliable proteins")
            stop(
              "No significant & reliable proteins found for contrast '",
              input$string_contrast,
              "' with scope '",
              scope,
              "'. Try a different contrast, scope, or re-check your limma settings.",
              call. = FALSE
            )
          }

          incProgress(0.35, detail = "Resolving lookup IDs")
          protein_df <- data.frame(
            Protein = filtered$Protein,
            status = filtered$status,
            logFC = filtered$logFC,
            Lookup_ID = extract_uniprot_lookup_id(filtered$Protein),
            stringsAsFactors = FALSE
          ) %>%
            dplyr::distinct(Protein, .keep_all = TRUE)

          # Reuse the cached STRINGdb instance unless species/score changed.
          cache_key <- list(species = taxon_species, score = score_threshold)
          cached <- string_db_cache()
          if (!is.null(cached) && identical(cached$key, cache_key)) {
            string_db <- cached$db
          } else {
            incProgress(
              0.5,
              detail = paste0(
                "Initializing STRINGdb (species ",
                taxon_species,
                ")... \u2601"
              )
            )
            string_db <- tryCatch(
              build_string_db(taxon_species, score_threshold),
              error = function(e) {
                stop(
                  "Could not initialize STRINGdb for species ",
                  taxon_species,
                  " (",
                  e$message,
                  "). The taxon passed STRING's species-coverage check, so this is ",
                  "likely a transient network issue \u2014 check your internet connection ",
                  "and try again.",
                  call. = FALSE
                )
              }
            )
            string_db_cache(list(key = cache_key, db = string_db))
          }

          incProgress(0.65, detail = "Mapping proteins to STRING identifiers")
          mapping <- map_proteins_to_string(string_db, protein_df, "Lookup_ID")

          n_total <- nrow(protein_df)
          n_mapped <- nrow(mapping$mapped)
          coverage_pct <- 100 * n_mapped / n_total
          coverage_msg <- sprintf(
            "STRING mapping coverage: %d of %d proteins (%.1f%%) mapped.",
            n_mapped,
            n_total,
            coverage_pct
          )
          incProgress(0.8, detail = coverage_msg)
          showNotification(
            coverage_msg,
            type = if (coverage_pct < 50) "warning" else "message",
            duration = 10
          )

          if (n_mapped == 0) {
            incProgress(1.0, detail = "No proteins mapped to STRING")
            stop(
              "None of the ",
              n_total,
              " protein identifier(s) in the selected set could be mapped to ",
              "STRING. This usually means the identifiers aren't recognized as ",
              "UniProt accessions/gene symbols, or the selected Organism (OrgDb) doesn't ",
              "match your samples.",
              call. = FALSE
            )
          }

          # Cap the network size defensively; STRING's plotting API can be slow
          # or fail outright on very large gene lists.
          max_hits <- 300L
          mapped <- mapping$mapped
          if (nrow(mapped) > max_hits) {
            showNotification(
              paste0(
                "Significant protein set (",
                nrow(mapped),
                ") exceeds ",
                max_hits,
                "; showing the top ",
                max_hits,
                " by |logFC| for readability."
              ),
              type = "warning",
              duration = 10
            )
            mapped <- mapped %>%
              dplyr::arrange(dplyr::desc(abs(logFC))) %>%
              dplyr::slice_head(n = max_hits)
          }

          incProgress(0.9, detail = "Requesting halo colors from STRING")
          payload_id <- tryCatch(
            string_db$post_payload(
              mapped$STRING_id,
              colors = string_halo_colors(mapped$status)
            ),
            error = function(e) {
              warning(
                "STRING payload (halo coloring) request failed, ",
                "rendering network without color highlighting: ",
                e$message
              )
              NULL
            }
          )

          incProgress(1.0, detail = "Rendering network")
          list(
            string_db = string_db,
            mapped = mapped,
            unmapped = mapping$unmapped,
            payload_id = payload_id
          )
        }
      )
    })

    # ── Render Visualizations ────────────────────────────────────────────────
    output$cv_plot <- renderPlot({
      rh(
        function() {
          cv <- cv_results_live()
          ggplot(cv, aes(y = condition, x = CV, fill = condition)) +
            geom_violin(linewidth = 0.2) +
            geom_boxplot(
              width = 0.2,
              fill = "white",
              linewidth = 0.2,
              outlier.alpha = 0.5
            ) +
            geom_vline(xintercept = 20, linetype = "dashed", color = "black") +
            scale_fill_manual(values = cond_colors()) +
            labs(y = NULL, x = "Coefficient of variation (%)", fill = NULL) +
            theme_linedraw() +
            theme(
              legend.position = "none",
              axis.title = element_text(
                size = 18,
                face = "bold",
                color = "black"
              ),
              axis.text = element_text(
                color = "black",
                size = 14,
                face = "bold"
              )
            )
        },
        "sp_cv"
      )
    })

    output$mv_plot <- renderPlot({
      rh(
        function() {
          mv <- mv_results_live()
          ggplot(mv, aes(x = mean_abundance, y = variance)) +
            geom_point(alpha = 0.3, color = "#2c3e50") +
            geom_smooth(
              method = "loess",
              se = TRUE,
              color = "firebrick",
              linewidth = 1
            ) +
            facet_wrap(~condition) +
            labs(
              x = "Mean log₂(abundance)",
              y = "Protein variance"
            ) +
            theme_bw() +
            theme(
              text = element_text(size = 16),
              strip.text = element_text(face = "bold"),
              strip.background = element_blank(),
              axis.title = element_markdown(face = "bold"),
              axis.text = element_text(color = "black", face = "bold")
            )
        },
        "sp_mv"
      )
    })

    # ── Raw Abundance Boxplots (pre-limma, visible on upload) ───────────────
    output$raw_boxplots <- renderPlot({
      rh(
        function() {
          req(raw_matrix(), meta_edit_df())
          disp_names <- get_display_names()
          raw_log2 <- log2_input()
          raw_df <- raw_log2 |>
            as.data.frame() |>
            tibble::rownames_to_column("protein") |>
            pivot_longer(
              -protein,
              names_to = "sample",
              values_to = "abundance"
            ) |>
            dplyr::mutate(
              condition = meta_edit_df()$Condition[match(
                sample,
                meta_edit_df()$Sample
              )],
              display_name = disp_names[sample]
            )

          ggplot(
            raw_df,
            aes(
              x = display_name,
              y = abundance,
              fill = condition
            )
          ) +
            geom_boxplot(outlier.alpha = 0.3) +
            scale_fill_manual(values = cond_colors()) +
            labs(
              x = NULL,
              y = "log₂(abundance)"
            ) +
            theme_bw() +
            theme(
              axis.text.x = element_text(
                angle = 45,
                hjust = 1,
                size = 14,
                face = "bold",
                color = "black"
              ),
              axis.text.y = element_text(
                size = 14,
                face = "bold",
                color = "black"
              ),
              axis.title = element_markdown(size = 16, face = "bold"),
              legend.position = "none",
              text = element_text(size = 16)
            )
        },
        "sp_raw"
      )
    })

    # ── Normalized Abundance Boxplots (post-normalization) ─────────────────────
    output$norm_boxplots <- renderPlot({
      rh(
        function() {
          res <- limma_results_ev()
          disp_names <- get_display_names()
          norm_mtx <- res$norm_mat |>
            as.data.frame() |>
            tibble::rownames_to_column("protein") |>
            pivot_longer(
              -protein,
              names_to = "sample",
              values_to = "abundance"
            ) |>
            dplyr::mutate(
              condition = meta_edit_df()$Condition[match(
                sample,
                meta_edit_df()$Sample
              )],
              display_name = disp_names[sample]
            )

          ggplot(
            norm_mtx,
            aes(
              x = display_name,
              y = abundance,
              fill = condition
            )
          ) +
            geom_boxplot(outlier.alpha = 0.3) +
            scale_fill_manual(values = cond_colors()) +
            labs(
              x = NULL,
              y = "log₂(abundance)"
            ) +
            theme_bw() +
            theme(
              axis.text.x = element_text(
                angle = 45,
                hjust = 1,
                size = 14,
                face = "bold",
                color = "black"
              ),
              axis.text.y = element_text(
                size = 14,
                face = "bold",
                color = "black"
              ),
              axis.title = element_markdown(size = 16, face = "bold"),
              legend.position = "none",
              text = element_text(size = 16)
            )
        },
        "sp_norm"
      )
    })

    # ── PCA & PLS-DA Helper Functions ──────────────────────────────────────
    # PCA of the samples on proteins without any missing value (complete
    # cases), each protein centred and scaled to unit variance. Ellipses:
    # 95 % data ellipses per condition (multivariate t), descriptive only.
    build_pca_plot <- function(mat, meta, cond_cols, disp_names, title) {
      complete_rows <- complete.cases(mat)
      mat_clean <- mat[complete_rows, , drop = FALSE]
      req(nrow(mat_clean) > 1, ncol(mat_clean) > 1)

      pca_res <- prcomp(t(mat_clean), center = TRUE, scale. = TRUE)
      var_explained <- summary(pca_res)$importance[2, ] * 100

      pca_df <- data.frame(
        PC1 = pca_res$x[, 1],
        PC2 = pca_res$x[, 2],
        Sample = colnames(mat_clean),
        stringsAsFactors = FALSE
      )
      pca_df$Condition <- meta$Condition[match(pca_df$Sample, meta$Sample)]
      pca_df$Display_Name <- disp_names[pca_df$Sample]

      ggplot(pca_df, aes(x = PC1, y = PC2, color = Condition)) +
        geom_point(size = 4, alpha = 0.8) +
        ggrepel::geom_text_repel(
          aes(label = Display_Name),
          size = 3.5,
          max.overlaps = 20,
          show.legend = FALSE
        ) +
        stat_ellipse(level = 0.95, linetype = "dashed", linewidth = 0.5) +
        scale_color_manual(values = cond_cols) +
        labs(
          title = title,
          x = sprintf("PC1 (%.1f%%)", var_explained[1]),
          y = sprintf("PC2 (%.1f%%)", var_explained[2]),
          color = "Condition"
        ) +
        theme_bw() +
        theme(
          text = element_text(size = 16),
          plot.title = element_text(face = "bold", hjust = 0.5),
          axis.title = element_text(face = "bold"),
          axis.text = element_text(color = "black", face = "bold"),
          legend.position = "bottom",
          legend.title = element_text(face = "bold", hjust = 0.5),
          legend.title.position = "top"
        )
    }

    # PLS-DA (mixOmics, 2 components) on complete-case proteins. Supervised:
    # the components are chosen to separate the conditions, so the separation
    # shown is optimistic. No cross-validation or permutation test is run.
    build_plsda_plot <- function(mat, meta, cond_cols, disp_names, title) {
      complete_rows <- complete.cases(mat)
      mat_clean <- mat[complete_rows, , drop = FALSE]
      req(nrow(mat_clean) > 1, ncol(mat_clean) > 1)

      conditions <- factor(
        meta$Condition[match(colnames(mat_clean), meta$Sample)]
      )
      req(length(unique(conditions)) >= 2)

      plsda_res <- mixOmics::plsda(
        X = t(mat_clean),
        Y = conditions,
        ncomp = 2
      )

      variates <- plsda_res$variates$X
      var_explained <- plsda_res$prop_expl_var$X * 100

      plsda_df <- data.frame(
        Comp1 = variates[, 1],
        Comp2 = variates[, 2],
        Sample = colnames(mat_clean),
        Condition = as.character(conditions),
        stringsAsFactors = FALSE
      )
      plsda_df$Display_Name <- disp_names[plsda_df$Sample]

      ggplot(plsda_df, aes(x = Comp1, y = Comp2, color = Condition)) +
        geom_point(size = 4, alpha = 0.8) +
        ggrepel::geom_text_repel(
          aes(label = Display_Name),
          size = 3.5,
          max.overlaps = 20,
          show.legend = FALSE
        ) +
        stat_ellipse(level = 0.95, linetype = "dashed", linewidth = 0.5) +
        scale_color_manual(values = cond_cols) +
        labs(
          title = title,
          x = sprintf("Component 1 (%.1f%%)", var_explained[1]),
          y = sprintf("Component 2 (%.1f%%)", var_explained[2]),
          color = "Condition"
        ) +
        theme_bw() +
        theme(
          text = element_text(size = 16),
          plot.title = element_text(face = "bold", hjust = 0.5),
          axis.title = element_text(face = "bold"),
          axis.text = element_text(color = "black", face = "bold"),
          legend.position = "bottom",
          legend.title = element_text(face = "bold", hjust = 0.5),
          legend.title.position = "top"
        )
    }

    # ── PCA Plots ────────────────────────────────────────────────────────────
    output$pca_raw_plot <- renderPlot({
      rh(
        function() {
          req(raw_matrix(), meta_edit_df())
          build_pca_plot(
            log2_input(),
            meta_edit_df(),
            cond_colors(),
            get_display_names(),
            "PCA \u2014 Raw Data"
          )
        },
        "sp_pca_raw"
      )
    })

    output$pca_processed_plot <- renderPlot({
      rh(
        function() {
          res <- limma_results_ev()
          req(res$norm_mat)
          build_pca_plot(
            as.matrix(res$norm_mat),
            meta_edit_df(),
            cond_colors(),
            get_display_names(),
            "PCA \u2014 Post-processed Data"
          )
        },
        "sp_pca_proc"
      )
    })

    # ── PLS-DA Plots ─────────────────────────────────────────────────────────
    output$plsda_raw_plot <- renderPlot({
      rh(
        function() {
          req(raw_matrix(), meta_edit_df())
          meta <- meta_edit_df()
          conds <- unique(meta$Condition)
          req(length(conds) >= 2)
          build_plsda_plot(
            log2_input(),
            meta,
            cond_colors(),
            get_display_names(),
            "PLS-DA \u2014 Raw Data"
          )
        },
        "sp_plsda_raw"
      )
    })

    output$plsda_processed_plot <- renderPlot({
      rh(
        function() {
          res <- limma_results_ev()
          req(res$norm_mat)
          meta <- meta_edit_df()
          conds <- unique(meta$Condition)
          req(length(conds) >= 2)
          build_plsda_plot(
            as.matrix(res$norm_mat),
            meta,
            cond_colors(),
            get_display_names(),
            "PLS-DA \u2014 Post-processed Data"
          )
        },
        "sp_plsda_proc"
      )
    })

    output$dap_plot <- renderPlot({
      rh(
        function() {
          lr <- limma_results_ev()$limma_results
          aes_cfg <- da_aesthetics()
          label_ids <- input$label_proteins
          lr <- lr %>%
            dplyr::mutate(
              label = ifelse(Protein %in% label_ids, Protein, NA_character_)
            )

          count_ann <- lr |>
            dplyr::filter(status != "Not significant") |>
            dplyr::count(comparison, status)

          ggplot(lr, aes(x = AveExpr, y = logFC, color = status)) +
            geom_point(alpha = 0.3) +
            geom_smooth(
              method = "gam",
              se = FALSE,
              color = "darkblue",
              linewidth = 1,
              linetype = "dashed"
            ) +
            ggrepel::geom_text_repel(
              aes(label = label),
              size = 3,
              max.overlaps = 20,
              show.legend = FALSE,
              color = "black"
            ) +
            geom_text(
              data = count_ann,
              aes(label = paste0(status, ": ", n), color = status),
              x = Inf,
              y = Inf,
              hjust = 1.1,
              vjust = ifelse(count_ann$status == "Increased", 1.5, 3),
              size = 4,
              fontface = "bold",
              inherit.aes = FALSE,
              show.legend = FALSE
            ) +
            scale_color_manual(
              values = c(
                "Decreased" = "steelblue",
                "Not significant" = "grey60",
                "Increased" = "firebrick"
              )
            ) +
            guides(
              color = guide_legend(override.aes = list(alpha = 1, size = 3))
            ) +
            facet_wrap(~comparison, ncol = aes_cfg$ncol) +
            aes_cfg$theme_obj +
            labs(
              x = "log₂ average abundance",
              y = "log₂FC"
            ) +
            theme(
              text = element_text(size = aes_cfg$font_size),
              strip.text = element_text(face = "bold"),
              strip.background = element_blank(),
              legend.position = "bottom",
              legend.title = element_blank(),
              axis.title = element_markdown(face = "bold"),
              axis.text = element_text(color = "black", face = "bold")
            )
        },
        "sp_dap"
      )
    })

    output$volcano_plot <- renderPlot({
      rh(
        function() {
          lr <- limma_results_ev()$limma_results
          aes_cfg <- da_aesthetics()
          label_ids <- input$label_proteins
          lr <- lr %>%
            dplyr::mutate(
              label = ifelse(Protein %in% label_ids, Protein, NA_character_)
            )

          count_ann <- lr |>
            dplyr::filter(status != "Not significant") |>
            dplyr::count(comparison, status)

          # limma: BH-adjusted p-value. SAM: permutation p-value, because its
          # q-values are heavily tied and often exactly zero.
          sc <- stat_result_columns(lr)
          ggplot(
            lr,
            aes(x = logFC, y = -log10(.data[[sc$volcano_y]]), color = status)
          ) +
            geom_point(alpha = 0.3) +
            # The 0.05 guide refers to the adjusted p-value only.
            (if (sc$method == "limma") {
              geom_hline(
                yintercept = -log10(0.05),
                linetype = "dashed",
                color = "grey40"
              )
            }) +
            geom_vline(
              xintercept = c(-1, 1),
              linetype = "dotted",
              color = "grey40"
            ) +
            ggrepel::geom_text_repel(
              aes(label = label),
              size = 3,
              max.overlaps = 20,
              min.segment.length = 0,
              show.legend = FALSE,
              color = "black"
            ) +
            geom_text(
              data = count_ann,
              aes(label = paste0(status, ": ", n), color = status),
              x = Inf,
              y = Inf,
              hjust = 1.1,
              vjust = ifelse(count_ann$status == "Increased", 1.5, 3),
              size = 4,
              fontface = "bold",
              inherit.aes = FALSE,
              show.legend = FALSE
            ) +
            scale_color_manual(
              values = c(
                "Decreased" = "steelblue",
                "Not significant" = "grey60",
                "Increased" = "firebrick"
              )
            ) +
            guides(
              color = guide_legend(override.aes = list(alpha = 1, size = 3))
            ) +
            facet_wrap(~comparison, ncol = aes_cfg$ncol) +
            aes_cfg$theme_obj +
            labs(
              x = "log<sub>2</sub>FC",
              y = paste0("-log<sub>10</sub>", sc$volcano_lab)
            ) +
            theme(
              text = element_text(size = aes_cfg$font_size),
              strip.text = element_text(face = "bold"),
              strip.background = element_blank(),
              legend.position = "bottom",
              legend.title = element_blank(),
              axis.title.x = element_markdown(face = "bold"),
              axis.title.y = element_markdown(face = "bold"),
              axis.text = element_text(color = "black", face = "bold")
            )
        },
        "sp_volcano"
      )
    })

    # Populate the protein label dropdown when limma results are available
    observe({
      lr <- tryCatch(limma_results_ev(), error = function(e) NULL)
      if (!is.null(lr)) {
        proteins <- unique(lr$limma_results$Protein)
        updateSelectizeInput(
          session,
          "label_proteins",
          choices = proteins,
          server = TRUE
        )
      }
    })

    # ── Top 20 Bar Mirror Plot ─────────────────────────────────────────────
    output$barmir_plot <- renderPlot({
      rh(
        function() {
          lr <- limma_results_ev()$limma_results
          aes_cfg <- da_aesthetics()
          sig <- lr %>%
            dplyr::filter(status != "Not significant")

          if (nrow(sig) == 0) {
            return(NULL)
          }

          top_up <- sig %>%
            dplyr::filter(status == "Increased") %>%
            group_by(comparison) %>%
            dplyr::slice_max(order_by = logFC, n = 20) %>%
            ungroup()

          top_down <- sig %>%
            dplyr::filter(status == "Decreased") %>%
            group_by(comparison) %>%
            dplyr::slice_min(order_by = logFC, n = 20) %>%
            ungroup()

          top_combined <- dplyr::bind_rows(top_up, top_down) %>%
            dplyr::mutate(
              short_name = ifelse(
                nchar(Protein) > 30,
                paste0(substr(Protein, 1, 27), "..."),
                Protein
              )
            )

          ggplot(
            top_combined,
            aes(
              x = reorder(short_name, logFC),
              y = logFC,
              fill = status
            )
          ) +
            geom_col() +
            coord_flip() +
            geom_hline(yintercept = 0, linewidth = 0.5) +
            scale_fill_manual(
              values = c("Decreased" = "steelblue", "Increased" = "firebrick")
            ) +
            facet_wrap(~comparison, scales = "free_y", ncol = aes_cfg$ncol) +
            labs(
              x = NULL,
              y = "log₂FC",
              fill = NULL
            ) +
            aes_cfg$theme_obj +
            theme(
              text = element_text(size = aes_cfg$font_size),
              strip.text = element_text(face = "bold"),
              strip.background = element_blank(),
              legend.position = "bottom",
              axis.title = element_markdown(face = "bold"),
              axis.text = element_text(color = "black"),
              axis.text.y = element_text(
                size = max(7, round(aes_cfg$font_size * 0.65))
              )
            )
        },
        "sp_barmir"
      )
    })

    # ── P-value distribution histogram ──────────────────────────────────────
    output$pval_histogram <- renderPlot({
      rh(
        function() {
          lr <- limma_results_ev()$limma_results
          aes_cfg <- da_aesthetics()
          ggplot(lr, aes(x = P.Value)) +
            geom_histogram(
              bins = 50,
              fill = "steelblue",
              color = "black",
              alpha = 0.8
            ) +
            geom_vline(
              xintercept = 0.05,
              linetype = "dashed",
              color = "red",
              linewidth = 0.7
            ) +
            annotate(
              "text",
              x = 0.05,
              y = Inf,
              label = "p = 0.05",
              vjust = 2,
              hjust = -0.1,
              color = "red",
              fontface = "bold",
              size = 3.5
            ) +
            facet_wrap(~comparison, ncol = aes_cfg$ncol) +
            labs(
              title = "Raw p-value distribution",
              x = "p-value",
              y = "Count"
            ) +
            aes_cfg$theme_obj +
            theme(
              text = element_text(size = aes_cfg$font_size),
              strip.text = element_text(face = "bold"),
              strip.background = element_blank(),
              axis.text = element_text(color = "black", face = "bold"),
              axis.title = element_text(face = "bold"),
              plot.title = element_text(face = "bold", hjust = 0.5)
            )
        },
        "sp_pval_hist"
      )
    })

    # ── Advanced Contrast Correlation ───────────────────────────────────────
    observe({
      lr <- tryCatch(limma_results_ev(), error = function(e) NULL)
      if (!is.null(lr)) {
        contrasts <- unique(lr$limma_results$comparison)
        updateSelectInput(
          session,
          "adv_corr_x",
          choices = contrasts,
          selected = contrasts[1]
        )
        updateSelectInput(
          session,
          "adv_corr_y",
          choices = contrasts,
          selected = if (length(contrasts) >= 2) contrasts[2] else contrasts[1]
        )
        updateSelectInput(
          session,
          "string_contrast",
          choices = contrasts,
          selected = contrasts[1]
        )
        updateSelectizeInput(
          session,
          "ora_contrasts",
          choices = contrasts,
          selected = contrasts
        )
      }
    })

    # Shared reactive: proteins merged across the selected contrast pair.
    # Both the correlation plot and the dynamic table consume this, so they
    # always stay in sync when the user changes the X/Y contrasts.
    adv_corr_data <- reactive({
      lr <- limma_results_ev()$limma_results
      req(
        input$adv_corr_x,
        input$adv_corr_y,
        input$adv_corr_x != input$adv_corr_y
      )

      dx <- lr |>
        dplyr::filter(comparison == input$adv_corr_x) |>
        dplyr::select(Protein, logFC, status) |>
        dplyr::rename(logFC_x = logFC, status_x = status)
      dy <- lr |>
        dplyr::filter(comparison == input$adv_corr_y) |>
        dplyr::select(Protein, logFC, status) |>
        dplyr::rename(logFC_y = logFC, status_y = status)

      dplyr::inner_join(dx, dy, by = "Protein") |>
        dplyr::mutate(
          class = dplyr::case_when(
            (status_x == status_y) &
              (status_x != "Not significant") ~ "Concordant",
            (status_x != "Not significant") &
              (status_y != "Not significant") &
              (status_x != status_y) ~ "Inverse",
            xor(
              status_x == "Not significant",
              status_y == "Not significant"
            ) ~ "Mismatch",
            TRUE ~ "Not significant"
          )
        )
    })

    output$adv_corr_table <- DT::renderDataTable({
      merged <- adv_corr_data()
      tbl <- merged |>
        dplyr::mutate(
          logFC_x = round(logFC_x, 3),
          logFC_y = round(logFC_y, 3),
          status_x = as.character(status_x),
          status_y = as.character(status_y)
        ) |>
        dplyr::select(
          Protein,
          logFC_x,
          logFC_y,
          status_x,
          status_y,
          class
        )

      col_names <- c(
        "Protein",
        paste0("logFC: ", input$adv_corr_x),
        paste0("logFC: ", input$adv_corr_y),
        paste0("status: ", input$adv_corr_x),
        paste0("status: ", input$adv_corr_y),
        "class"
      )
      DT::datatable(
        tbl,
        colnames = col_names,
        rownames = FALSE,
        filter = "top",
        options = list(
          pageLength = 15,
          scrollX = TRUE,
          order = list(list(5, "asc"))
        ),
        class = "display compact"
      )
    })

    output$adv_corr_plot <- renderPlot({
      rh(
        function() {
          merged <- adv_corr_data()

          # Spearman rho between the two contrasts' logFC, per class (at
          # least 3 proteins). The classes come from the significance calls,
          # so rho within a class is descriptive, not a test.
          rho_classes <- c("Concordant", "Inverse", "Mismatch")
          rho_ann <- do.call(
            rbind,
            lapply(rho_classes, function(cl) {
              sub <- merged[merged$class == cl, ]
              if (nrow(sub) >= 3) {
                r <- cor(
                  sub$logFC_x,
                  sub$logFC_y,
                  use = "complete.obs",
                  method = "spearman"
                )
                data.frame(
                  class = cl,
                  label = paste0(cl, ": \u03c1 = ", round(r, 3)),
                  stringsAsFactors = FALSE
                )
              } else {
                NULL
              }
            })
          )

          # ρ labels in data coordinates so they stay inside the panel:
          # top-left, left-aligned, one fixed fraction of the y-range apart.
          if (!is.null(rho_ann) && nrow(rho_ann) > 0) {
            x_rng <- range(merged$logFC_x, na.rm = TRUE)
            y_rng <- range(merged$logFC_y, na.rm = TRUE)
            x_span <- diff(x_rng)
            y_span <- diff(y_rng)
            if (!is.finite(x_span) || x_span == 0) {
              x_span <- 1
            }
            if (!is.finite(y_span) || y_span == 0) {
              y_span <- 1
            }
            rho_ann$x_pos <- x_rng[1] + 0.02 * x_span
            rho_ann$y_pos <- y_rng[2] -
              (seq_len(nrow(rho_ann)) - 1) * 0.07 * y_span
          }

          corr_colors <- c(
            "Concordant" = "#11d362",
            "Inverse" = "#00abf5",
            "Mismatch" = "#ff0000",
            "Not significant" = "#CCCCCCFE"
          )

          p_corr <- ggplot(
            merged,
            aes(x = logFC_x, y = logFC_y, color = class)
          ) +
            geom_point(alpha = 0.5) +
            geom_smooth(
              data = merged |> dplyr::filter(class == "Concordant"),
              method = "lm",
              se = FALSE,
              linewidth = 1,
              linetype = "solid"
            ) +
            geom_smooth(
              data = merged |> dplyr::filter(class == "Inverse"),
              method = "lm",
              se = FALSE,
              linewidth = 1,
              linetype = "solid"
            ) +
            geom_hline(yintercept = 0, color = "grey50", linewidth = 0.3) +
            geom_vline(xintercept = 0, color = "grey50", linewidth = 0.3) +
            scale_color_manual(values = corr_colors) +
            scale_y_continuous(
              expand = expansion(mult = c(0.05, 0.08))
            ) +
            coord_cartesian(clip = "off") +
            labs(
              title = paste(input$adv_corr_x, "vs", input$adv_corr_y),
              x = paste0("log\u2082FC: ", input$adv_corr_x),
              y = paste0("log\u2082FC: ", input$adv_corr_y),
              color = "Classification"
            ) +
            theme_bw() +
            theme(
              text = element_text(size = 14),
              plot.title = element_text(face = "bold", hjust = 0.5),
              axis.text = element_text(color = "black", face = "bold"),
              axis.title = element_markdown(face = "bold"),
              legend.position = "bottom",
              legend.title = element_text(face = "bold", hjust = 0.5),
              legend.title.position = "top"
            )

          if (!is.null(rho_ann) && nrow(rho_ann) > 0) {
            p_corr <- p_corr +
              geom_text(
                data = rho_ann,
                aes(x = x_pos, y = y_pos, label = label, color = class),
                hjust = 0,
                vjust = 1,
                size = 4,
                fontface = "bold",
                inherit.aes = FALSE,
                show.legend = FALSE
              )
          }
          p_corr
        },
        "sp_adv_corr"
      )
    })

    build_mdd_curve_plot <- function(sim) {
      st <- sim$settings

      ggplot(sim$curve, aes(x = True_LFC, y = Power)) +
        geom_hline(
          yintercept = st$target_power,
          linetype = "dashed",
          colour = "grey40"
        ) +
        geom_ribbon(
          aes(
            ymin = pmax(0, Power - 1.96 * Power_SE),
            ymax = pmin(1, Power + 1.96 * Power_SE)
          ),
          fill = "#0072B2",
          alpha = 0.18
        ) +
        geom_line(colour = "#0072B2", linewidth = 1) +
        geom_point(colour = "#0072B2", size = 2) +
        geom_vline(
          data = sim$mdd[!is.na(sim$mdd$MDD_Log2FC), ],
          aes(xintercept = MDD_Log2FC),
          linetype = "dashed",
          colour = "#D55E00",
          linewidth = 0.9
        ) +
        geom_text(
          data = sim$mdd[!is.na(sim$mdd$MDD_Log2FC), ],
          aes(
            x = MDD_Log2FC,
            y = 0.06,
            label = sprintf(
              "MDD = %.2f",
              MDD_Log2FC
            )
          ),
          hjust = -0.1,
          colour = "#D55E00",
          fontface = "bold",
          size = 4.5
        ) +
        scale_y_continuous(limits = c(0, 1)) +
        facet_wrap(~comparison, ncol = 2) +
        labs(
          title = "Prospective power curve from simulated data",
          subtitle = sprintf(
            paste0(
              "FDR = %.3g | target power = %.2f | \u03C0\u2081 = %.3g | ",
              "%d proteins \u00D7 %d samples | %d sims/point | ",
              "trend = %s | s\u00B2\u2080 (median) = %.3g, d\u2080 = %.1f\n%s"
            ),
            st$fdr_cutoff,
            st$target_power,
            st$pi1,
            st$n_proteins,
            st$n_samples,
            st$n_sim,
            st$trend,
            st$s2_prior_median,
            st$df_prior,
            if (!st$missingness) {
              "Complete data simulated (no missingness arm)"
            } else {
              sprintf(
                paste0(
                  "Missingness simulated: %.1f%% of cells dropped ",
                  "(observed %.1f%%), imputation = %s"
                ),
                100 * st$realised_missing,
                100 * st$target_missing,
                paste0(
                  st$impute_method %||% "none (NAs kept)",
                  if (!is.null(st$knn_k)) sprintf(" (k = %d)", st$knn_k) else ""
                )
              )
            }
          ),
          x = "True spiked-in log\u2082 fold change",
          y = "Power (proportion of true effects called at FDR)"
        ) +
        theme_bw(base_size = 15) +
        theme(
          plot.subtitle = element_text(size = 11, colour = "grey30"),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", colour = "black"),
          axis.text = element_text(face = "bold", color = "black"),
          axis.title = element_text(face = "bold", colour = "black")
        )
    }

    output$mdd_curve_plot <- renderPlot({
      rh(
        function() {
          sim <- mdd_sim_ev()
          req(sim)
          build_mdd_curve_plot(sim)
        },
        "sp_mdd"
      )
    })

    output$mdd_summary_table <- DT::renderDataTable({
      sim <- mdd_sim_ev()
      req(sim)
      # Mean realised false discovery proportion at the target power is a
      # sanity check that BH is calibrated under the simulated priors.
      fdp <- sim$curve |>
        dplyr::group_by(comparison) |>
        dplyr::summarise(Mean_FDP = mean(FDP), .groups = "drop")

      sim$mdd |>
        dplyr::left_join(fdp, by = "comparison") |>
        dplyr::mutate(
          `MDD (log2FC)` = round(MDD_Log2FC, 3),
          `MDD (fold change)` = round(2^MDD_Log2FC, 3),
          `Mean realised FDP` = round(Mean_FDP, 4)
        ) |>
        dplyr::select(
          Contrast = comparison,
          `MDD (log2FC)`,
          `MDD (fold change)`,
          `Mean realised FDP`,
          Note = note
        ) |>
        DT::datatable(
          rownames = FALSE,
          options = list(dom = "t", scrollX = TRUE)
        )
    })

    build_mdd_design_plot <- function(d, palette = "npg") {
      sweep <- d$sweep[!is.na(d$sweep$MDD_Log2FC), ]
      if (nrow(sweep) == 0) {
        return(NULL)
      }

      contrast_levels <- unique(sweep$comparison)
      contrast_cols <- setNames(
        get_palette_colors(palette, length(contrast_levels)),
        contrast_levels
      )

      ref <- sweep[sweep$n_per_group == d$current_n, ]

      p <- ggplot(
        sweep,
        aes(x = n_per_group, y = MDD_Log2FC, colour = comparison)
      ) +
        geom_line(linewidth = 0.9) +
        geom_point(size = 2.5)

      if (nrow(ref) > 0) {
        p <- p +
          geom_vline(
            xintercept = d$current_n,
            linetype = "dotted",
            colour = "grey40"
          ) +
          geom_hline(
            yintercept = mean(ref$MDD_Log2FC),
            linetype = "dotted",
            colour = "grey40"
          )
      }

      p +
        scale_colour_manual(values = contrast_cols) +
        scale_x_continuous(breaks = unique(sweep$n_per_group)) +
        scale_y_continuous(
          sec.axis = sec_axis(~ 2^., name = "MDD (linear fold change)")
        ) +
        labs(
          title = "Prospective MDD vs replicates per group",
          subtitle = sprintf(
            paste0(
              "%.0f%% power at BH FDR %.3g | \u03C0\u2081 = %.3g | ",
              "%d sims/point | missingness: %s\n",
              "Dotted lines mark the current design (n = %d)"
            ),
            100 * d$settings$target_power,
            d$settings$fdr_cutoff,
            d$settings$pi1,
            d$settings$n_sim,
            if (is.null(d$settings$miss_model)) {
              "not simulated"
            } else {
              paste0(
                "simulated, imputation = ",
                d$settings$impute_method %||% "none (NAs kept)"
              )
            },
            d$current_n
          ),
          x = "Replicates per group",
          y = "Minimum detectable difference (log\u2082FC)",
          colour = "Contrast"
        ) +
        theme_bw(base_size = 15) +
        theme(
          plot.subtitle = element_text(size = 10, colour = "grey30"),
          axis.title = element_text(size = 12, colour = "black"),
          axis.text = element_text(size = 10, colour = "black"),
          legend.title = element_text(size = 10, colour = "black"),
          legend.text = element_text(size = 10, colour = "black")
        )
    }

    output$mdd_design_plot <- renderPlot({
      rh(
        function() {
          d <- mdd_design_ev()
          req(d)
          p_design <- build_mdd_design_plot(d, input$cond_palette %||% "npg")
          # See note above: jsonlite::validate masks shiny::validate here.
          shiny::validate(shiny::need(
            !is.null(p_design),
            "No replicate count reached the target power within the tested range."
          ))
          p_design
        },
        "sp_mdd_design"
      )
    })

    output$mdd_design_table <- DT::renderDataTable({
      d <- mdd_design_ev()
      req(d)
      d$sweep |>
        dplyr::mutate(
          `MDD (log2FC)` = round(MDD_Log2FC, 3),
          `MDD (fold change)` = round(2^MDD_Log2FC, 3),
          `Simulated missing %` = round(100 * realised_missing, 1)
        ) |>
        dplyr::select(
          Contrast = comparison,
          `n per group` = n_per_group,
          `Total samples` = n_samples,
          `MDD (log2FC)`,
          `MDD (fold change)`,
          `Simulated missing %`,
          Note = note
        ) |>
        dplyr::arrange(Contrast, `n per group`) |>
        DT::datatable(
          rownames = FALSE,
          options = list(pageLength = 10, scrollX = TRUE)
        )
    })

    output$limma_power_plot <- renderPlot({
      rh(
        function() {
          pw <- limma_results_ev()$limma_results
          # eBayes posterior SD exists for limma runs only.
          req("Sigma" %in% names(pw))
          ggplot(pw, aes(x = Sigma, y = abs(logFC))) +
            geom_point(aes(color = status), alpha = 0.3) +
            labs(
              x = "eBayes posterior SD (√s2.post)",
              y = "Observed |log₂FC|",
              color = "Significance call (FDR + |log₂FC| cutoff)"
            ) +
            scale_color_brewer(palette = "Dark2") +
            guides(
              color = guide_legend(override.aes = list(alpha = 1, size = 3))
            ) +
            facet_wrap(~comparison, scales = "free", ncol = 2) +
            theme_bw() +
            theme(
              text = element_text(size = 16),
              legend.position = "bottom",
              legend.title = element_text(
                face = "bold",
                color = "black",
                hjust = 0.5
              ),
              legend.title.position = "top",
              axis.title = element_text(face = "bold", color = "black"),
              axis.text = element_text(face = "bold", color = "black"),
              strip.text = element_text(face = "bold"),
              strip.background = element_blank()
            )
        },
        "sp_pwr"
      )
    })

    output$ora_plot_ui <- renderUI({
      shinyjs::hide("sp_ora")
      ora_attempt <- tryCatch(
        ora_results_ev(),
        shiny.silent.error = function(e) "not_run",
        error = function(e) {
          showNotification(
            paste("ORA failed:", conditionMessage(e)),
            type = "error",
            duration = 10
          )
          "error"
        }
      )

      if (identical(ora_attempt, "not_run")) {
        return(tags$p(
          style = "color:#adb5bd;text-align:center;padding:20px;",
          "Click 'Start ORA' to run overrepresentation analysis."
        ))
      }
      if (identical(ora_attempt, "error")) {
        return(tags$p(
          style = "color:#e07070;text-align:center;padding:20px;",
          "ORA encountered an error. Check the notification for details."
        ))
      }
      if (
        is.null(ora_attempt) ||
          is.null(ora_attempt$df) ||
          nrow(ora_attempt$df) == 0
      ) {
        return(tags$p(
          style = "color:#adb5bd;text-align:center;padding:20px;",
          "No significant & reliable proteins found for ORA. Ensure limma has been run and significant proteins exist."
        ))
      }
      df <- ora_attempt$df
      ont <- input$ora_ontology %||% "ALL"
      show_category <- as.integer(input$ora_show_category %||% 5)
      if (is.na(show_category) || show_category < 1) {
        show_category <- 5
      }
      n_contrasts <- dplyr::n_distinct(df$Contrast)
      n_dir <- if ("Direction" %in% names(df)) {
        dplyr::n_distinct(df$Direction)
      } else {
        1L
      }
      n_terms <- min(
        dplyr::n_distinct(df$Description),
        show_category * n_contrasts * n_dir
      )
      n_facets <- if (identical(ont, "ALL") && "ONTOLOGY" %in% names(df)) {
        dplyr::n_distinct(df$ONTOLOGY)
      } else {
        1L
      }
      dynamic_h <- max(500, (n_terms * 26 + 120) * n_facets)
      tagList(
        tags$div(
          style = "font-weight:700;color:#cfd8dc;margin:4px 0 2px;",
          "Dotplot \u2014 top terms per contrast"
        ),
        plotOutput(ns("ora_plot"), height = paste0(dynamic_h, "px")),
        tags$hr(style = "border-color:#2d3741;"),
        tags$div(
          style = "font-weight:700;color:#cfd8dc;margin:10px 0 2px;",
          "Manhattan plot \u2014 enriched terms per contrast"
        ),
        plotOutput(
          ns("ora_manhattan"),
          height = paste0(max(360, n_contrasts * 240), "px")
        )
      )
    })

    ora_empty_plot <- function(msg) {
      ggplot() +
        annotate(
          "text",
          x = 0.5,
          y = 0.5,
          label = msg,
          size = 5,
          color = "grey40",
          hjust = 0.5
        ) +
        theme_void()
    }

    # Dotplot built from the stacked per-contrast enrichGO results: contrasts on
    # the x-axis, top terms (per contrast x direction) on the y-axis, dot size =
    # GeneRatio, colour = adjusted p-value. Increased / Decreased proteins are
    # split into column facets; ontologies into row facets when ont = "ALL".
    build_ora_dotplot <- function(df, show_category = 5, ont = "ALL") {
      df <- df |>
        dplyr::mutate(GeneRatioNum = parse_ratio_fraction(GeneRatio))
      keep <- df |>
        dplyr::group_by(Contrast, Direction) |>
        dplyr::slice_min(p.adjust, n = show_category, with_ties = FALSE) |>
        dplyr::ungroup() |>
        dplyr::distinct(Description)
      d <- df |> dplyr::filter(Description %in% keep$Description)
      lev <- d |>
        dplyr::group_by(Description) |>
        dplyr::summarise(
          m = mean(GeneRatioNum, na.rm = TRUE),
          .groups = "drop"
        ) |>
        dplyr::arrange(m) |>
        dplyr::pull(Description)
      d$Description <- factor(d$Description, levels = lev)
      p <- ggplot(
        d,
        aes(
          x = Contrast,
          y = Description,
          size = GeneRatioNum,
          color = p.adjust
        )
      ) +
        geom_point() +
        scale_color_gradient(low = "#d7191c", high = "#2c7bb6") +
        scale_size_continuous(range = c(2, 8)) +
        labs(x = NULL, y = NULL, size = "GeneRatio", color = "p.adjust") +
        theme_bw(base_size = 13) +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
      if (identical(ont, "ALL") && "ONTOLOGY" %in% names(d)) {
        p <- p +
          facet_grid(ONTOLOGY ~ Direction, scales = "free_y", space = "free_y")
      } else {
        p <- p + facet_grid(. ~ Direction)
      }
      p
    }

    # gProfiler-style Manhattan plot: one point per enriched term, ordered along
    # the x-axis (grouped by ontology), height = -log10(adjusted p-value),
    # coloured by ontology. Rows = contrast, columns = direction.
    build_ora_manhattan <- function(df, ont = "ALL", label_n = 3) {
      d <- df |> dplyr::mutate(neglog10 = -log10(p.adjust))
      if (!"ONTOLOGY" %in% names(d)) {
        d$ONTOLOGY <- ont
      }
      d <- d |>
        dplyr::group_by(Contrast, Direction) |>
        dplyr::arrange(ONTOLOGY, p.adjust, .by_group = TRUE) |>
        dplyr::mutate(term_pos = dplyr::row_number()) |>
        dplyr::ungroup()
      labels <- d |>
        dplyr::group_by(Contrast, Direction) |>
        dplyr::slice_min(p.adjust, n = label_n, with_ties = FALSE) |>
        dplyr::ungroup() |>
        dplyr::mutate(term_label = stringr::str_wrap(Description, 30))
      ggplot(d, aes(x = term_pos, y = neglog10, color = ONTOLOGY)) +
        geom_point(aes(size = Count), alpha = 0.8) +
        ggrepel::geom_text_repel(
          data = labels,
          aes(label = term_label),
          size = 3,
          fontface = "italic",
          min.segment.length = 0,
          box.padding = 0.4,
          max.overlaps = Inf,
          show.legend = FALSE
        ) +
        scale_size_continuous(range = c(1.5, 6)) +
        labs(
          x = "Enriched GO terms (grouped by ontology)",
          y = "-log10(adjusted p-value)",
          color = "Ontology",
          size = "Count"
        ) +
        facet_grid(Contrast ~ Direction, scales = "free_x", space = "free_x") +
        theme_bw(base_size = 13) +
        theme(
          axis.text.x = element_blank(),
          axis.ticks.x = element_blank(),
          panel.grid.major.x = element_blank(),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold"),
          strip.text.y = element_text(angle = 0, face = "bold")
        )
    }

    output$ora_plot <- renderPlot({
      rh(
        function() {
          res <- ora_results_ev()
          if (is.null(res) || is.null(res$df) || nrow(res$df) == 0) {
            return(ora_empty_plot(
              "No significant & reliable proteins found for ORA.\nRun limma first and ensure significant proteins exist."
            ))
          }
          show_category <- as.integer(input$ora_show_category %||% 5)
          if (is.na(show_category) || show_category < 1) {
            show_category <- 5
          }
          ont <- input$ora_ontology %||% "ALL"
          tryCatch(
            build_ora_dotplot(res$df, show_category, ont),
            error = function(e) {
              ora_empty_plot(paste0("Dotplot rendering failed:\n", e$message))
            }
          )
        },
        "sp_ora"
      )
    })

    output$ora_manhattan <- renderPlot({
      res <- ora_results_ev()
      if (is.null(res) || is.null(res$df) || nrow(res$df) == 0) {
        return(ora_empty_plot("No enriched GO terms to display."))
      }
      ont <- input$ora_ontology %||% "ALL"
      tryCatch(
        build_ora_manhattan(res$df, ont),
        error = function(e) {
          ora_empty_plot(paste0("Manhattan rendering failed:\n", e$message))
        }
      )
    })

    # ── STRING Network Rendering ─────────────────────────────────────────────
    output$string_network_plot <- renderPlot({
      rh(
        function() {
          res <- string_network_ev()
          hits <- res$mapped$STRING_id
          req(length(hits) > 0)
          res$string_db$plot_network(hits, payload_id = res$payload_id)
        },
        "sp_string"
      )
    })

    output$string_unmapped_table <- DT::renderDataTable({
      res <- string_network_ev()
      tbl <- res$unmapped %>%
        dplyr::select(Protein, Lookup_ID, status) %>%
        dplyr::distinct()
      DT::datatable(
        tbl,
        colnames = c("Protein", "Lookup ID used for mapping", "Status"),
        rownames = FALSE,
        options = list(
          dom = "t",
          paging = FALSE,
          scrollX = TRUE
        ),
        class = "display compact"
      )
    })

    # ── Downloads ────────────────────────────────────────────────────────────
    output$download_limma <- downloadHandler(
      filename = function() {
        paste0(
          limma_results_ev()$stat_method %||% "limma",
          "_results_",
          Sys.Date(),
          ".tsv"
        )
      },
      content = function(file) {
        data.table::fwrite(
          limma_results_ev()$limma_results,
          file = file,
          sep = "\t",
          na = "NA"
        )
      }
    )

    output$download_ora <- downloadHandler(
      filename = function() {
        paste0("GO_enrichment_enrichGO_", Sys.Date(), ".tsv")
      },
      content = function(file) {
        res <- ora_results_ev()
        req(!is.null(res), !is.null(res$df))
        # The Contrast column identifies which contrast each row came from.
        data.table::fwrite(res$df, file = file, sep = "\t", na = "NA")
      }
    )

    output$download_ora_plots <- downloadHandler(
      filename = function() {
        paste0("ORA_plots_", Sys.Date(), ".zip")
      },
      content = function(file) {
        res <- ora_results_ev()
        req(!is.null(res), !is.null(res$df), nrow(res$df) > 0)
        show_category <- as.integer(input$ora_show_category %||% 5)
        if (is.na(show_category) || show_category < 1) {
          show_category <- 5
        }
        ont <- input$ora_ontology %||% "ALL"
        plot_dir <- file.path(tempdir(), "ORA_plots")
        unlink(plot_dir, recursive = TRUE)
        dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)
        ggplot2::ggsave(
          file.path(plot_dir, "go_enrichment_dotplot.png"),
          plot = build_ora_dotplot(res$df, show_category, ont),
          width = 14,
          height = 10,
          dpi = 300,
          bg = "white"
        )
        ggplot2::ggsave(
          file.path(plot_dir, "go_enrichment_manhattan.png"),
          plot = build_ora_manhattan(res$df, ont),
          width = 14,
          height = 10,
          dpi = 300,
          bg = "white"
        )
        png_files <- list.files(
          plot_dir,
          pattern = "\\.png$",
          full.names = TRUE
        )
        if (length(png_files) > 0) {
          zip::zipr(file, png_files)
        } else {
          showNotification(
            "No ORA plots available to download.",
            type = "warning"
          )
        }
      }
    )

    output$download_string_network <- downloadHandler(
      filename = function() {
        paste0(
          "STRING_network_",
          input$string_contrast,
          "_",
          Sys.Date(),
          ".png"
        )
      },
      content = function(file) {
        res <- string_network_ev()
        hits <- res$mapped$STRING_id
        req(length(hits) > 0)
        grDevices::png(file, width = 1600, height = 1600, res = 200)
        res$string_db$plot_network(hits, payload_id = res$payload_id)
        grDevices::dev.off()
      }
    )
    # ── Download All Plots ──────────────────────────────────────────────────
    output$download_all_plots <- downloadHandler(
      filename = function() {
        paste0("PwrQuant_plots_", Sys.Date(), ".zip")
      },
      content = function(file) {
        temp_dir <- tempdir()
        plot_dir <- file.path(temp_dir, "PwrQuant_plots")
        dir.create(plot_dir, showWarnings = FALSE, recursive = TRUE)

        disp_names <- get_display_names()
        meta <- meta_edit_df()

        # Helper to safely save a ggplot
        safe_save <- function(filename, plot_expr, w = 12, h = 8) {
          tryCatch(
            {
              p <- plot_expr()
              if (!is.null(p)) {
                ggplot2::ggsave(
                  file.path(plot_dir, filename),
                  plot = p,
                  width = w,
                  height = h,
                  dpi = 300,
                  bg = "white"
                )
              }
            },
            error = function(e) {
              warning("Could not save ", filename, ": ", e$message)
            }
          )
        }

        # Helper to safely save a base R plot
        safe_save_base <- function(filename, plot_expr, w = 12, h = 8) {
          tryCatch(
            {
              grDevices::png(
                file.path(plot_dir, filename),
                width = w,
                height = h,
                units = "in",
                res = 300
              )
              plot_expr()
              grDevices::dev.off()
            },
            error = function(e) {
              tryCatch(grDevices::dev.off(), error = function(e2) NULL)
              warning("Could not save ", filename, ": ", e$message)
            }
          )
        }

        # 1. Sparsity plot
        safe_save_base("sparsity_plot.png", function() {
          pm <- as.data.frame(raw_matrix())
          colnames(pm) <- disp_names[colnames(pm)]
          p <- naniar::vis_miss(pm) +
            labs(x = NULL, y = "Number of proteins") +
            theme(
              text = element_text(size = 20),
              axis.text.y = element_text(
                color = "black",
                vjust = 1,
                face = "bold"
              ),
              axis.text.x = element_text(
                angle = 90,
                color = "black",
                face = "bold"
              ),
              axis.title = element_text(color = "black", face = "bold"),
              line = element_blank(),
              panel.background = element_blank()
            )
          print(p)
        })

        # 2. CV plot
        safe_save("cv_plot.png", function() {
          cv <- cv_results_live()
          ggplot(cv, aes(y = condition, x = CV, fill = condition)) +
            geom_violin(linewidth = 0.2) +
            geom_boxplot(
              width = 0.2,
              fill = "white",
              linewidth = 0.2,
              outlier.alpha = 0.5
            ) +
            geom_vline(xintercept = 20, linetype = "dashed", color = "black") +
            scale_fill_manual(values = cond_colors()) +
            labs(y = NULL, x = "Coefficient of variation (%)", fill = NULL) +
            theme_linedraw() +
            theme(
              legend.position = "none",
              axis.title = element_text(
                size = 18,
                face = "bold",
                color = "black"
              ),
              axis.text = element_text(
                color = "black",
                size = 14,
                face = "bold"
              )
            )
        })

        # 3. Mean-Variance plot
        safe_save("mv_plot.png", function() {
          mv <- mv_results_live()
          ggplot(mv, aes(x = mean_abundance, y = variance)) +
            geom_point(alpha = 0.3, color = "#2c3e50") +
            geom_smooth(
              method = "loess",
              se = TRUE,
              color = "firebrick",
              linewidth = 1
            ) +
            facet_wrap(~condition) +
            labs(
              x = "Mean log₂(abundance)",
              y = "Protein variance"
            ) +
            theme_bw() +
            theme(
              text = element_text(size = 16),
              strip.text = element_text(face = "bold", size = 14),
              strip.background = element_blank(),
              axis.title = element_markdown(face = "bold", size = 16),
              axis.text = element_text(
                color = "black",
                face = "bold",
                size = 14
              )
            )
        })

        # 4. Raw boxplots
        safe_save("raw_boxplots.png", function() {
          raw_log2 <- log2_input()
          raw_df <- raw_log2 |>
            as.data.frame() |>
            tibble::rownames_to_column("protein") |>
            tidyr::pivot_longer(
              -protein,
              names_to = "sample",
              values_to = "abundance"
            ) |>
            dplyr::mutate(
              condition = meta$Condition[match(sample, meta$Sample)],
              display_name = disp_names[sample]
            )
          ggplot(
            raw_df,
            aes(x = display_name, y = abundance, fill = condition)
          ) +
            geom_boxplot(outlier.alpha = 0.3) +
            scale_fill_manual(values = cond_colors()) +
            labs(x = NULL, y = "log₂(abundance)") +
            theme_bw() +
            theme(
              axis.text.x = element_text(
                angle = 45,
                hjust = 1,
                size = 14,
                face = "bold",
                color = "black"
              ),
              axis.text.y = element_text(
                size = 14,
                face = "bold",
                color = "black"
              ),
              axis.title = element_markdown(size = 16, face = "bold"),
              legend.position = "none",
              text = element_text(size = 16)
            )
        })

        # 5-11. Plots that need a limma / SAM run
        tryCatch(
          {
            res <- limma_results_ev()
            lr <- res$limma_results
            aes_cfg <- da_aesthetics()

            # 5. Normalized boxplots
            safe_save("norm_boxplots.png", function() {
              batch_mtx <- res$norm_mat |>
                as.data.frame() |>
                tibble::rownames_to_column("protein") |>
                tidyr::pivot_longer(
                  -protein,
                  names_to = "sample",
                  values_to = "abundance"
                ) |>
                dplyr::mutate(
                  condition = meta$Condition[match(sample, meta$Sample)],
                  display_name = disp_names[sample]
                )
              ggplot(
                batch_mtx,
                aes(x = display_name, y = abundance, fill = condition)
              ) +
                geom_boxplot(outlier.alpha = 0.3) +
                scale_fill_manual(values = cond_colors()) +
                labs(x = NULL, y = "log₂(abundance)") +
                theme_bw() +
                theme(
                  axis.text.x = element_text(
                    angle = 45,
                    hjust = 1,
                    size = 14,
                    face = "bold",
                    color = "black"
                  ),
                  axis.text.y = element_text(
                    size = 14,
                    face = "bold",
                    color = "black"
                  ),
                  axis.title = element_markdown(size = 16, face = "bold"),
                  legend.position = "none",
                  text = element_text(size = 16)
                )
            })

            # 6. MA plot
            safe_save(
              "ma_plot.png",
              function() {
                label_ids <- input$label_proteins
                lr_ma <- lr %>%
                  dplyr::mutate(
                    label = ifelse(
                      Protein %in% label_ids,
                      Protein,
                      NA_character_
                    )
                  )
                count_ann_ma <- lr_ma |>
                  dplyr::filter(status != "Not significant") |>
                  dplyr::count(comparison, status)
                ggplot(lr_ma, aes(x = AveExpr, y = logFC, color = status)) +
                  geom_point(alpha = 0.3) +
                  geom_smooth(
                    method = "gam",
                    se = FALSE,
                    color = "darkblue",
                    linewidth = 1,
                    linetype = "dashed"
                  ) +
                  ggrepel::geom_text_repel(
                    aes(label = label),
                    size = 3,
                    max.overlaps = 20,
                    show.legend = FALSE,
                    color = "black"
                  ) +
                  geom_text(
                    data = count_ann_ma,
                    aes(label = paste0(status, ": ", n), color = status),
                    x = Inf,
                    y = Inf,
                    hjust = 1.1,
                    vjust = ifelse(count_ann_ma$status == "Increased", 1.5, 3),
                    size = 4,
                    fontface = "bold",
                    inherit.aes = FALSE,
                    show.legend = FALSE
                  ) +
                  guides(
                    color = guide_legend(
                      override.aes = list(alpha = 1, size = 3)
                    )
                  ) +
                  scale_color_manual(
                    values = c(
                      "Decreased" = "steelblue",
                      "Not significant" = "grey60",
                      "Increased" = "firebrick"
                    )
                  ) +
                  facet_wrap(~comparison, ncol = aes_cfg$ncol) +
                  aes_cfg$theme_obj +
                  labs(x = "log\u2082 average abundance", y = "log\u2082FC") +
                  theme(
                    text = element_text(size = aes_cfg$font_size),
                    strip.text = element_text(face = "bold", size = 14),
                    strip.background = element_blank(),
                    legend.position = "bottom",
                    legend.title = element_blank(),
                    axis.title = element_markdown(face = "bold", size = 16),
                    axis.text = element_text(
                      color = "black",
                      face = "bold",
                      size = 14
                    )
                  )
              },
              w = 14,
              h = 10
            )

            # 7. Volcano plot
            safe_save(
              "volcano_plot.png",
              function() {
                label_ids <- input$label_proteins
                lr_vol <- lr %>%
                  dplyr::mutate(
                    label = ifelse(
                      Protein %in% label_ids,
                      Protein,
                      NA_character_
                    )
                  )
                count_ann_vol <- lr_vol |>
                  dplyr::filter(status != "Not significant") |>
                  dplyr::count(comparison, status)
                sc <- stat_result_columns(lr_vol)
                ggplot(
                  lr_vol,
                  aes(
                    x = logFC,
                    y = -log10(.data[[sc$volcano_y]]),
                    color = status
                  )
                ) +
                  geom_point(alpha = 0.3) +
                  (if (sc$method == "limma") {
                    geom_hline(
                      yintercept = -log10(0.05),
                      linetype = "dashed",
                      color = "grey40"
                    )
                  }) +
                  geom_vline(
                    xintercept = c(-1, 1),
                    linetype = "dotted",
                    color = "grey40"
                  ) +
                  ggrepel::geom_text_repel(
                    aes(label = label),
                    size = 3,
                    max.overlaps = 20,
                    min.segment.length = 0,
                    show.legend = FALSE,
                    color = "black"
                  ) +
                  geom_text(
                    data = count_ann_vol,
                    aes(label = paste0(status, ": ", n), color = status),
                    x = Inf,
                    y = Inf,
                    hjust = 1.1,
                    vjust = ifelse(count_ann_vol$status == "Increased", 1.5, 3),
                    size = 4,
                    fontface = "bold",
                    inherit.aes = FALSE,
                    show.legend = FALSE
                  ) +
                  guides(
                    color = guide_legend(
                      override.aes = list(alpha = 1, size = 3)
                    )
                  ) +
                  scale_color_manual(
                    values = c(
                      "Decreased" = "steelblue",
                      "Not significant" = "grey60",
                      "Increased" = "firebrick"
                    )
                  ) +
                  facet_wrap(~comparison, ncol = aes_cfg$ncol) +
                  aes_cfg$theme_obj +
                  labs(
                    x = "log\u2082FC",
                    y = paste0("-log\u2081\u2080", sc$volcano_lab)
                  ) +
                  theme(
                    text = element_text(size = aes_cfg$font_size),
                    strip.text = element_text(face = "bold", size = 14),
                    strip.background = element_blank(),
                    legend.position = "bottom",
                    legend.title = element_blank(),
                    axis.title = element_markdown(face = "bold", size = 16),
                    axis.text = element_text(
                      color = "black",
                      face = "bold",
                      size = 14
                    )
                  )
              },
              w = 14,
              h = 10
            )

            # 8. Bar mirror plot
            safe_save(
              "barmir_plot.png",
              function() {
                sig <- lr %>%
                  dplyr::filter(
                    status != "Not significant"
                  )
                if (nrow(sig) == 0) {
                  return(NULL)
                }
                top_up <- sig %>%
                  dplyr::filter(status == "Increased") %>%
                  dplyr::group_by(comparison) %>%
                  dplyr::slice_max(order_by = logFC, n = 20) %>%
                  dplyr::ungroup()
                top_down <- sig %>%
                  dplyr::filter(status == "Decreased") %>%
                  dplyr::group_by(comparison) %>%
                  dplyr::slice_min(order_by = logFC, n = 20) %>%
                  dplyr::ungroup()
                top_combined <- dplyr::bind_rows(top_up, top_down) %>%
                  dplyr::mutate(
                    short_name = ifelse(
                      nchar(Protein) > 30,
                      paste0(substr(Protein, 1, 27), "..."),
                      Protein
                    )
                  )
                ggplot(
                  top_combined,
                  aes(x = reorder(short_name, logFC), y = logFC, fill = status)
                ) +
                  geom_col() +
                  coord_flip() +
                  geom_hline(yintercept = 0, linewidth = 0.5) +
                  scale_fill_manual(
                    values = c(
                      "Decreased" = "steelblue",
                      "Increased" = "firebrick"
                    )
                  ) +
                  facet_wrap(
                    ~comparison,
                    scales = "free_y",
                    ncol = aes_cfg$ncol
                  ) +
                  labs(x = NULL, y = "log₂FC", fill = NULL) +
                  aes_cfg$theme_obj +
                  theme(
                    text = element_text(size = aes_cfg$font_size),
                    strip.text = element_text(face = "bold", size = 14),
                    strip.background = element_blank(),
                    legend.position = "bottom",
                    axis.title = element_markdown(face = "bold", size = 14),
                    axis.text = element_text(color = "black", size = 12),
                    axis.text.y = element_text(
                      size = max(7, round(aes_cfg$font_size * 0.65))
                    )
                  )
              },
              w = 14,
              h = 10
            )

            # 9. SAM plot (SAM run) or power plot (limma run)
            if (identical(res$stat_method, "sam")) {
              safe_save(
                "sam_plot.png",
                function() {
                  sam_qq_plot(
                    lr,
                    res$sam$summary,
                    ncol = aes_cfg$ncol,
                    font_size = aes_cfg$font_size,
                    base_theme = aes_cfg$theme_obj
                  )
                },
                w = 14,
                h = 10
              )
              safe_save(
                "sam_d_vs_s_plot.png",
                function() sam_scatter_plot(lr),
                w = 14,
                h = 10
              )
            }
            if ("Sigma" %in% names(lr)) {
              safe_save("power_plot.png", function() {
                ggplot(lr, aes(x = Sigma, y = abs(logFC))) +
                  geom_point(aes(color = status), alpha = 0.3) +
                  guides(
                    color = guide_legend(
                      override.aes = list(alpha = 1, size = 3)
                    )
                  ) +
                  labs(
                    x = "eBayes posterior SD (√s2.post)",
                    y = "Observed |log₂FC|",
                    color = "Significance call"
                  ) +
                  scale_color_brewer(palette = "Dark2") +
                  facet_wrap(~comparison, scales = "free", ncol = 2) +
                  theme_bw() +
                  theme(
                    text = element_text(size = 16),
                    legend.position = "bottom",
                    legend.title = element_text(
                      face = "bold",
                      color = "black",
                      hjust = 0.5
                    ),
                    legend.title.position = "top",
                    axis.title = element_text(face = "bold", color = "black"),
                    axis.text = element_text(face = "bold", color = "black"),
                    strip.text = element_text(face = "bold"),
                    strip.background = element_blank()
                  )
              })
            }

            # 10. P-value distribution
            safe_save(
              "pval_histogram.png",
              function() {
                ggplot(lr, aes(x = P.Value)) +
                  geom_histogram(
                    bins = 50,
                    fill = "steelblue",
                    color = "black",
                    alpha = 0.8
                  ) +
                  geom_vline(
                    xintercept = 0.05,
                    linetype = "dashed",
                    color = "red",
                    linewidth = 0.7
                  ) +
                  annotate(
                    "text",
                    x = 0.05,
                    y = Inf,
                    label = "p = 0.05",
                    vjust = 2,
                    hjust = -0.1,
                    color = "red",
                    fontface = "bold",
                    size = 3.5
                  ) +
                  facet_wrap(~comparison, ncol = aes_cfg$ncol) +
                  labs(
                    title = "Raw p-value distribution",
                    x = "p-value",
                    y = "Count"
                  ) +
                  aes_cfg$theme_obj +
                  theme(
                    text = element_text(size = aes_cfg$font_size),
                    strip.text = element_text(face = "bold", size = 14),
                    strip.background = element_blank(),
                    axis.text = element_text(color = "black", face = "bold"),
                    axis.title = element_text(face = "bold"),
                    plot.title = element_text(face = "bold", hjust = 0.5)
                  )
              },
              w = 14,
              h = 10
            )

            # 11. Contrast correlation
            contrasts_avail <- unique(lr$comparison)
            if (length(contrasts_avail) >= 2) {
              cx <- contrasts_avail[1]
              cy <- contrasts_avail[2]
              safe_save(
                "contrast_correlation.png",
                function() {
                  dx <- lr |>
                    dplyr::filter(comparison == cx) |>
                    dplyr::select(Protein, logFC, status) |>
                    dplyr::rename(logFC_x = logFC, status_x = status)
                  dy <- lr |>
                    dplyr::filter(comparison == cy) |>
                    dplyr::select(Protein, logFC, status) |>
                    dplyr::rename(logFC_y = logFC, status_y = status)
                  merged <- dplyr::inner_join(dx, dy, by = "Protein") |>
                    dplyr::mutate(
                      class = dplyr::case_when(
                        (status_x == status_y) &
                          (status_x != "Not significant") ~ "Concordant",
                        (status_x != "Not significant") &
                          (status_y != "Not significant") &
                          (status_x != status_y) ~ "Inverse",
                        xor(
                          status_x == "Not significant",
                          status_y == "Not significant"
                        ) ~ "Mismatch",
                        TRUE ~ "Not significant"
                      )
                    )
                  rho_classes_dl <- c("Concordant", "Inverse", "Mismatch")
                  rho_ann_dl <- do.call(
                    rbind,
                    lapply(seq_along(rho_classes_dl), function(i) {
                      cl <- rho_classes_dl[i]
                      sub <- merged[merged$class == cl, ]
                      if (nrow(sub) >= 3) {
                        r <- cor(
                          sub$logFC_x,
                          sub$logFC_y,
                          use = "complete.obs",
                          method = "spearman"
                        )
                        data.frame(
                          class = cl,
                          label = paste0(cl, ": \u03c1 = ", round(r, 3)),
                          stringsAsFactors = FALSE
                        )
                      } else {
                        NULL
                      }
                    })
                  )

                  # ρ labels in data coordinates, as in the on-screen plot.
                  if (!is.null(rho_ann_dl) && nrow(rho_ann_dl) > 0) {
                    x_rng_dl <- range(merged$logFC_x, na.rm = TRUE)
                    y_rng_dl <- range(merged$logFC_y, na.rm = TRUE)
                    x_span_dl <- diff(x_rng_dl)
                    y_span_dl <- diff(y_rng_dl)
                    if (!is.finite(x_span_dl) || x_span_dl == 0) {
                      x_span_dl <- 1
                    }
                    if (!is.finite(y_span_dl) || y_span_dl == 0) {
                      y_span_dl <- 1
                    }
                    rho_ann_dl$x_pos <- x_rng_dl[1] + 0.02 * x_span_dl
                    rho_ann_dl$y_pos <- y_rng_dl[2] -
                      (seq_len(nrow(rho_ann_dl)) - 1) * 0.07 * y_span_dl
                  }

                  corr_colors_dl <- c(
                    "Concordant" = "#1ca957",
                    "Inverse" = "#00B3FF",
                    "Mismatch" = "#E02121",
                    "Not significant" = "#CCCCCCFE"
                  )

                  p_dl <- ggplot(
                    merged,
                    aes(x = logFC_x, y = logFC_y, color = class)
                  ) +
                    geom_point(alpha = 0.5) +
                    geom_smooth(
                      data = merged |> dplyr::filter(class == "Concordant"),
                      method = "lm",
                      se = FALSE,
                      linewidth = 1,
                      linetype = "solid"
                    ) +
                    geom_smooth(
                      data = merged |> dplyr::filter(class == "Inverse"),
                      method = "lm",
                      se = FALSE,
                      linewidth = 1,
                      linetype = "solid"
                    ) +
                    geom_hline(
                      yintercept = 0,
                      color = "grey50",
                      linewidth = 0.3
                    ) +
                    geom_vline(
                      xintercept = 0,
                      color = "grey50",
                      linewidth = 0.3
                    ) +
                    scale_color_manual(values = corr_colors_dl) +
                    scale_y_continuous(
                      expand = expansion(mult = c(0.05, 0.08))
                    ) +
                    coord_cartesian(clip = "off") +
                    labs(
                      title = paste(cx, "vs", cy),
                      x = paste0("log\u2082FC: ", cx),
                      y = paste0("log\u2082FC: ", cy),
                      color = "Classification"
                    ) +
                    theme_bw() +
                    theme(
                      text = element_text(size = 14),
                      plot.title = element_text(face = "bold", hjust = 0.5),
                      axis.text = element_text(color = "black", face = "bold"),
                      axis.title = element_text(face = "bold"),
                      legend.position = "bottom",
                      panel.grid = element_blank()
                    )

                  if (!is.null(rho_ann_dl) && nrow(rho_ann_dl) > 0) {
                    p_dl <- p_dl +
                      geom_text(
                        data = rho_ann_dl,
                        aes(x = x_pos, y = y_pos, label = label, color = class),
                        hjust = 0,
                        vjust = 1,
                        size = 4.5,
                        fontface = "bold",
                        inherit.aes = FALSE,
                        show.legend = FALSE
                      )
                  }
                  p_dl
                },
                w = 10,
                h = 8
              )
            }
          },
          error = function(e) {
            warning("limma results not available for plot export: ", e$message)
          }
        )

        # 12. GO enrichment plots (enrichGO per contrast): dotplot + Manhattan
        tryCatch(
          {
            res <- ora_results_ev()
            if (!is.null(res) && !is.null(res$df) && nrow(res$df) > 0) {
              show_category <- as.integer(input$ora_show_category %||% 5)
              if (is.na(show_category) || show_category < 1) {
                show_category <- 5
              }
              ont <- input$ora_ontology %||% "ALL"
              ggplot2::ggsave(
                file.path(plot_dir, "go_enrichment_dotplot.png"),
                plot = build_ora_dotplot(res$df, show_category, ont),
                width = 14,
                height = 10,
                dpi = 300,
                bg = "white"
              )
              ggplot2::ggsave(
                file.path(plot_dir, "go_enrichment_manhattan.png"),
                plot = build_ora_manhattan(res$df, ont),
                width = 14,
                height = 10,
                dpi = 300,
                bg = "white"
              )
            }
          },
          error = function(e) {
            warning("ORA results not available for plot export: ", e$message)
          }
        )

        # UpSet plot
        tryCatch(
          {
            sets <- upset_sets()
            if (length(sets) >= 2) {
              safe_save_base("upset_plot.png", function() {
                m <- ComplexHeatmap::make_comb_mat(sets)
                ComplexHeatmap::draw(
                  ComplexHeatmap::UpSet(
                    m,
                    comb_order = order(
                      ComplexHeatmap::comb_size(m),
                      decreasing = TRUE
                    ),
                    top_annotation = ComplexHeatmap::upset_top_annotation(
                      m,
                      add_numbers = TRUE,
                      annotation_name_rot = 0,
                      annotation_name_gp = grid::gpar(
                        fontsize = 12,
                        fontface = "bold"
                      ),
                      gp = grid::gpar(fill = "#1B4965")
                    ),
                    right_annotation = ComplexHeatmap::upset_right_annotation(
                      m,
                      add_numbers = TRUE,
                      annotation_name_gp = grid::gpar(
                        fontsize = 12,
                        fontface = "bold"
                      ),
                      gp = grid::gpar(fill = "#5FA8D3")
                    ),
                    row_names_gp = grid::gpar(fontsize = 11, fontface = "bold"),
                    column_title = "Proteins detected per condition",
                    column_title_gp = grid::gpar(
                      fontsize = 14,
                      fontface = "bold"
                    )
                  )
                )
              })
            }
          },
          error = function(e) {
            warning("UpSet plot not available for export: ", e$message)
          }
        )

        # PCA plots
        safe_save("pca_raw.png", function() {
          build_pca_plot(
            log2_input(),
            meta,
            cond_colors(),
            disp_names,
            "PCA \u2014 Raw Data"
          )
        })

        tryCatch(
          {
            res <- limma_results_ev()
            safe_save("pca_processed.png", function() {
              build_pca_plot(
                as.matrix(res$norm_mat),
                meta,
                cond_colors(),
                disp_names,
                "PCA \u2014 Post-processed Data"
              )
            })
          },
          error = function(e) {
            warning("Post-processed PCA not available for export: ", e$message)
          }
        )

        # PLS-DA plots
        tryCatch(
          {
            conds_dl <- unique(meta$Condition)
            if (length(conds_dl) >= 2) {
              safe_save("plsda_raw.png", function() {
                build_plsda_plot(
                  log2_input(),
                  meta,
                  cond_colors(),
                  disp_names,
                  "PLS-DA \u2014 Raw Data"
                )
              })
            }
          },
          error = function(e) {
            warning("Raw PLS-DA not available for export: ", e$message)
          }
        )

        tryCatch(
          {
            res <- limma_results_ev()
            conds_dl <- unique(meta$Condition)
            if (length(conds_dl) >= 2) {
              safe_save("plsda_processed.png", function() {
                build_plsda_plot(
                  as.matrix(res$norm_mat),
                  meta,
                  cond_colors(),
                  disp_names,
                  "PLS-DA \u2014 Post-processed Data"
                )
              })
            }
          },
          error = function(e) {
            warning(
              "Post-processed PLS-DA not available for export: ",
              e$message
            )
          }
        )

        # Z-Score Heatmap
        tryCatch(
          {
            mat_z <- zscore_heatmap_data()
            if (!is.null(mat_z) && nrow(mat_z) > 0) {
              safe_save_base(
                "zscore_heatmap.png",
                function() {
                  meta_dl <- meta
                  col_order <- order(factor(
                    meta_dl$Condition[match(colnames(mat_z), meta_dl$Sample)]
                  ))
                  mat_z_ord <- mat_z[, col_order, drop = FALSE]
                  col_labels <- disp_names[colnames(mat_z_ord)]
                  cond_vec <- meta_dl$Condition[match(
                    colnames(mat_z_ord),
                    meta_dl$Sample
                  )]
                  col_ha <- ComplexHeatmap::HeatmapAnnotation(
                    Condition = cond_vec,
                    col = list(Condition = cond_colors()),
                    annotation_name_gp = grid::gpar(
                      fontsize = 11,
                      fontface = "bold"
                    )
                  )
                  col_fun <- circlize::colorRamp2(
                    c(-2, 0, 2),
                    c("#2166AC", "white", "#B2182B")
                  )
                  cl_dl <- if (isTRUE(input$heatmap_show_clusters)) {
                    zscore_clusters()
                  } else {
                    NULL
                  }
                  left_ha_dl <- if (is.null(cl_dl)) {
                    NULL
                  } else {
                    ComplexHeatmap::rowAnnotation(
                      Cluster = cl_dl$cluster[rownames(mat_z_ord)],
                      col = list(Cluster = zscore_cluster_colors()),
                      annotation_name_gp = grid::gpar(
                        fontsize = 11,
                        fontface = "bold"
                      )
                    )
                  }
                  ComplexHeatmap::draw(
                    ComplexHeatmap::Heatmap(
                      mat_z_ord,
                      name = "Z-score",
                      col = col_fun,
                      na_col = "grey",
                      cluster_rows = if (is.null(cl_dl)) {
                        function(m) hclust(dist(replace(m, is.na(m), 0)))
                      } else {
                        cl_dl$hc
                      },
                      row_split = if (is.null(cl_dl)) NULL else cl_dl$k,
                      cluster_row_slices = FALSE,
                      row_title = if (is.null(cl_dl)) NULL else "Cluster %s",
                      row_gap = grid::unit(2, "mm"),
                      cluster_columns = FALSE,
                      top_annotation = col_ha,
                      left_annotation = left_ha_dl,
                      column_labels = col_labels,
                      column_names_rot = 45,
                      column_names_gp = grid::gpar(
                        fontsize = 10,
                        fontface = "bold"
                      ),
                      row_names_gp = grid::gpar(fontsize = 8),
                      show_row_names = nrow(mat_z_ord) <= 80,
                      column_title = "Z-Score Protein Abundance",
                      column_title_gp = grid::gpar(
                        fontsize = 14,
                        fontface = "bold"
                      )
                    )
                  )
                },
                w = 14,
                h = 10
              )
            }
          },
          error = function(e) {
            warning("Z-score heatmap not available for export: ", e$message)
          }
        )

        # Cluster abundance profiles (skipped when clustering is unavailable)
        tryCatch(
          {
            cl_prof <- zscore_clusters()
            if (!is.null(cl_prof)) {
              safe_save(
                "cluster_abundance_profiles.png",
                build_cluster_profile_plot,
                w = 12,
                h = max(5, ceiling(cl_prof$k / 3) * 3.2)
              )
            }
          },
          error = function(e) {
            warning(
              "Cluster abundance profiles not available for export: ",
              e$message
            )
          }
        )

        # GO enrichment of selected clusters: in the zip only if it was run.
        # Otherwise the eventReactive is unevaluated and the tryCatch absorbs
        # its silent error.
        tryCatch(
          {
            cl_ora <- cluster_ora_top()
            if (!is.null(cl_ora) && nrow(cl_ora) > 0) {
              safe_save(
                "cluster_GO_enrichment.png",
                build_cluster_ora_plot,
                w = 12,
                h = max(6, nrow(cl_ora) * 0.3 + 1.5)
              )
            }
          },
          error = function(e) {
            warning(
              "Cluster GO enrichment not available for export: ",
              e$message
            )
          }
        )

        # Selected proteins plot
        tryCatch(
          {
            sel <- input$sel_proteins
            if (!is.null(sel) && length(sel) > 0) {
              df_sel <- sel_prot_plot_data()
              ncol_val <- max(1L, as.integer(input$sel_proteins_ncol %||% 3))
              n_rows <- ceiling(length(sel) / ncol_val)
              h_sel <- max(4, n_rows * 3.5)
              safe_save(
                "selected_proteins.png",
                function() {
                  ggplot(
                    df_sel,
                    aes(x = condition, y = log2_abundance, fill = condition)
                  ) +
                    geom_boxplot(outlier.alpha = 0.4, linewidth = 0.4) +
                    geom_jitter(width = 0.15, alpha = 0.4, size = 1.5) +
                    scale_fill_manual(values = cond_colors()) +
                    facet_wrap(~Protein, ncol = ncol_val, scales = "free_y") +
                    labs(
                      x = NULL,
                      y = "log\u2082(abundance)",
                      fill = "Condition"
                    ) +
                    theme_bw() +
                    theme(
                      text = element_text(size = 14),
                      strip.text = element_text(face = "bold", size = 12),
                      strip.background = element_blank(),
                      axis.text.x = element_text(
                        angle = 45,
                        hjust = 1,
                        face = "bold",
                        color = "black"
                      ),
                      axis.text.y = element_text(
                        face = "bold",
                        color = "black"
                      ),
                      axis.title = element_markdown(face = "bold"),
                      legend.position = "bottom",
                      legend.title = element_text(face = "bold", hjust = 0.5),
                      legend.title.position = "top"
                    )
                },
                w = max(8, ncol_val * 3.5),
                h = h_sel
              )
            }
          },
          error = function(e) {
            warning(
              "Selected proteins plot not available for export: ",
              e$message
            )
          }
        )

        # Prospective MDD simulation plots: present only once the (slow)
        # simulations were run, so a missing result is expected, not an error.
        tryCatch(
          {
            sim <- mdd_sim_ev()
            if (!is.null(sim)) {
              safe_save(
                "mdd_power_curve.png",
                function() build_mdd_curve_plot(sim),
                w = 14,
                h = 10
              )
            }
          },
          error = function(e) {
            warning(
              "Prospective MDD power curve not available for export: ",
              e$message
            )
          }
        )

        tryCatch(
          {
            d_mdd <- mdd_design_ev()
            if (!is.null(d_mdd)) {
              safe_save(
                "mdd_experiment_design.png",
                function() {
                  build_mdd_design_plot(d_mdd, input$cond_palette %||% "npg")
                },
                w = 12,
                h = 8
              )
            }
          },
          error = function(e) {
            warning(
              "MDD replicate-sweep plot not available for export: ",
              e$message
            )
          }
        )

        # Zip all generated PNGs
        png_files <- list.files(
          plot_dir,
          pattern = "\\.png$",
          full.names = TRUE
        )
        if (length(png_files) > 0) {
          zip::zipr(file, png_files)
        } else {
          showNotification("No plots available to download.", type = "warning")
        }
      }
    )

    # ── Z-Score Heatmap ──────────────────────────────────────────────────────
    zscore_heatmap_data <- reactive({
      filter_mode <- input$heatmap_filter %||% "top_n"

      if (filter_mode == "sig_reliable") {
        res <- limma_results_ev()
        req(res$norm_mat, res$limma_results)
        lr <- res$limma_results
        sig_proteins <- unique(lr$Protein[
          lr$status != "Not significant"
        ])
        mat <- as.matrix(res$norm_mat)
        mat <- mat[rownames(mat) %in% sig_proteins, , drop = FALSE]
        req(nrow(mat) > 1)
      } else {
        req(raw_matrix())
        mat <- log2_input()
        # Top-N most variable proteins: variance of the log2 input values
        # across all samples (NAs dropped), before imputation, batch
        # correction or normalization.
        top_n <- input$heatmap_top_n %||% 50
        top_n <- min(top_n, nrow(mat))
        row_vars <- apply(mat, 1, var, na.rm = TRUE)
        top_idx <- order(row_vars, decreasing = TRUE)[seq_len(top_n)]
        mat <- mat[top_idx, , drop = FALSE]
      }

      # Row z-score: each protein centred and scaled by its SD over the
      # samples shown. Zero-variance proteins (NaN) are set to 0.
      mat_z <- t(scale(t(mat)))
      mat_z[is.nan(mat_z)] <- 0

      keep <- rowSums(!is.na(mat_z)) > 0
      mat_z[keep, , drop = FALSE]
    })

    zscore_clusters <- reactive({
      mat_z <- zscore_heatmap_data()
      req(nrow(mat_z) > 0)
      cluster_heatmap_rows(mat_z, input$heatmap_k %||% 4)
    })

    zscore_cluster_colors <- reactive({
      cl <- zscore_clusters()
      req(cl)
      setNames(
        get_palette_colors(input$heatmap_cluster_palette %||% "d3", cl$k),
        levels(cl$cluster)
      )
    })

    output$zscore_heatmap <- renderPlot({
      shinyjs::show(id = "sp_heatmap")
      on.exit(shinyjs::hide(id = "sp_heatmap"), add = TRUE)

      mat_z <- zscore_heatmap_data()
      req(nrow(mat_z) > 0, ncol(mat_z) > 0)

      meta <- meta_edit_df()
      disp_names <- get_display_names()

      col_order <- order(factor(
        meta$Condition[match(colnames(mat_z), meta$Sample)]
      ))
      mat_z <- mat_z[, col_order, drop = FALSE]

      col_labels <- disp_names[colnames(mat_z)]

      cond_vec <- meta$Condition[match(colnames(mat_z), meta$Sample)]
      col_ha <- ComplexHeatmap::HeatmapAnnotation(
        Condition = cond_vec,
        col = list(Condition = cond_colors()),
        annotation_name_gp = grid::gpar(fontsize = 11, fontface = "bold"),
        annotation_legend_param = list(
          Condition = list(
            title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
            labels_gp = grid::gpar(fontsize = 10)
          )
        )
      )

      col_fun <- circlize::colorRamp2(
        c(-2, 0, 2),
        c("#2166AC", "white", "#B2182B")
      )

      cl <- if (isTRUE(input$heatmap_show_clusters)) zscore_clusters() else NULL

      row_clust <- if (is.null(cl)) {
        function(m) hclust(dist(replace(m, is.na(m), 0)))
      } else {
        cl$hc
      }
      row_split <- if (is.null(cl)) NULL else cl$k
      left_ha <- if (is.null(cl)) {
        NULL
      } else {
        ComplexHeatmap::rowAnnotation(
          Cluster = cl$cluster[rownames(mat_z)],
          col = list(Cluster = zscore_cluster_colors()),
          annotation_name_gp = grid::gpar(fontsize = 11, fontface = "bold"),
          annotation_legend_param = list(
            Cluster = list(
              title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
              labels_gp = grid::gpar(fontsize = 10)
            )
          )
        )
      }

      ComplexHeatmap::Heatmap(
        mat_z,
        name = "Z-score",
        col = col_fun,
        na_col = "grey",
        cluster_rows = row_clust,
        row_split = row_split,
        cluster_row_slices = FALSE,
        row_title = if (is.null(cl)) NULL else "Cluster %s",
        row_title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
        row_gap = grid::unit(2, "mm"),
        cluster_columns = FALSE,
        show_row_dend = TRUE,
        show_column_dend = FALSE,
        top_annotation = col_ha,
        left_annotation = left_ha,
        column_labels = col_labels,
        column_names_rot = 45,
        column_names_gp = grid::gpar(fontsize = 10, fontface = "bold"),
        row_names_gp = grid::gpar(fontsize = 8),
        show_row_names = nrow(mat_z) <= 80,
        heatmap_legend_param = list(
          title = "Z-score",
          title_gp = grid::gpar(fontsize = 11, fontface = "bold"),
          labels_gp = grid::gpar(fontsize = 10)
        ),
        column_title = "Z-Score Protein Abundance",
        column_title_gp = grid::gpar(fontsize = 14, fontface = "bold")
      )
    })

    zscore_cond_means <- reactive({
      mat_z <- zscore_heatmap_data()
      meta <- meta_edit_df()
      cond_vec <- meta$Condition[match(colnames(mat_z), meta$Sample)]
      conditions <- unique(cond_vec[!is.na(cond_vec)])
      req(length(conditions) > 0)

      cond_means <- vapply(
        conditions,
        function(g) {
          rowMeans(mat_z[, which(cond_vec == g), drop = FALSE], na.rm = TRUE)
        },
        numeric(nrow(mat_z))
      )
      cond_means <- matrix(
        cond_means,
        nrow = nrow(mat_z),
        dimnames = list(rownames(mat_z), conditions)
      )
      # A protein missing in every sample of a group yields NaN from rowMeans.
      cond_means[!is.finite(cond_means)] <- NA_real_
      cond_means
    })

    # ── Cluster membership table ─────────────────────────────────────────────
    zscore_cluster_table <- reactive({
      mat_z <- zscore_heatmap_data()
      cl <- zscore_clusters()
      req(cl)

      cond_means <- zscore_cond_means()
      conditions <- colnames(cond_means)
      cluster <- cl$cluster[rownames(mat_z)]
      df <- data.frame(
        Protein = rownames(mat_z),
        Cluster = as.integer(cluster),
        Cluster_Size = as.integer(table(cluster)[as.character(cluster)]),
        Peak_Condition = colnames(cond_means)[max.col(
          replace(cond_means, is.na(cond_means), -Inf),
          ties.method = "first"
        )],
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      df <- cbind(
        df,
        as.data.frame(
          round(cond_means, 3),
          check.names = FALSE
        ) |>
          setNames(paste0("mean_z_", conditions))
      )

      lr <- tryCatch(limma_results_ev()$limma_results, error = function(e) NULL)
      # adj.P.Val (limma) or q.value (SAM)
      fdr_col <- if (is.null(lr)) NULL else stat_result_columns(lr)$fdr
      if (!is.null(lr) && all(c("Protein", fdr_col) %in% names(lr))) {
        best <- lr |>
          dplyr::mutate(adj.P.Val = .data[[fdr_col]]) |>
          dplyr::filter(Protein %in% df$Protein, !is.na(adj.P.Val)) |>
          dplyr::group_by(Protein) |>
          dplyr::slice_min(adj.P.Val, n = 1, with_ties = FALSE) |>
          dplyr::ungroup() |>
          dplyr::transmute(
            Protein,
            Best_Contrast = comparison,
            Best_logFC = round(logFC, 3),
            Best_adj_P = signif(adj.P.Val, 3),
            Status = status
          )
        df <- dplyr::left_join(df, best, by = "Protein")
      }

      df[order(df$Cluster, df$Protein), ] |>
        `rownames<-`(NULL)
    })

    output$heatmap_cluster_table <- DT::renderDataTable({
      req(zscore_cluster_table())
      DT::datatable(
        zscore_cluster_table(),
        rownames = FALSE,
        filter = "top",
        extensions = "Buttons",
        options = list(
          pageLength = 15,
          scrollX = TRUE,
          dom = "Blfrtip",
          buttons = list(
            list(
              extend = "csv",
              text = "Download filtered (CSV)",
              exportOptions = list(modifier = list(search = "applied"))
            )
          )
        ),
        class = "display compact"
      )
    })

    output$download_cluster_table <- downloadHandler(
      filename = function() {
        paste0("zscore_protein_clusters_", Sys.Date(), ".tsv")
      },
      content = function(file) {
        data.table::fwrite(
          zscore_cluster_table(),
          file = file,
          sep = "\t",
          na = "NA"
        )
      }
    )

    # ── Per-cluster abundance profiles ───────────────────────────────────────
    cluster_profile_data <- reactive({
      cm <- zscore_cond_means()
      cl <- zscore_clusters()
      req(cl)

      df <- data.frame(
        Protein = rep(rownames(cm), times = ncol(cm)),
        Condition = factor(
          rep(colnames(cm), each = nrow(cm)),
          levels = colnames(cm)
        ),
        Mean_Z = as.vector(cm),
        stringsAsFactors = FALSE
      )
      df$Cluster <- cl$cluster[df$Protein]
      sizes <- table(cl$cluster)
      df$Cluster_Label <- factor(
        sprintf(
          "Cluster %s (n = %d)",
          df$Cluster,
          sizes[as.character(df$Cluster)]
        ),
        levels = sprintf(
          "Cluster %s (n = %d)",
          levels(cl$cluster),
          as.integer(sizes)
        )
      )
      df
    })

    output$cluster_profile_ui <- renderUI({
      cl <- zscore_clusters()
      req(cl)
      n_rows <- ceiling(cl$k / 3)
      plotOutput(
        ns("cluster_profile_plot"),
        height = paste0(max(320L, n_rows * 260L), "px")
      )
    })

    build_cluster_profile_plot <- function() {
      df <- cluster_profile_data()
      if (is.null(df) || nrow(df) == 0) {
        return(NULL)
      }

      summ <- df |>
        dplyr::group_by(Cluster, Cluster_Label, Condition) |>
        dplyr::summarise(
          Mean = mean(Mean_Z, na.rm = TRUE),
          SD = stats::sd(Mean_Z, na.rm = TRUE),
          .groups = "drop"
        ) |>
        dplyr::mutate(SD = dplyr::coalesce(SD, 0))

      ggplot(summ, aes(x = Condition, group = Cluster)) +
        geom_hline(yintercept = 0, linetype = "dashed", colour = "grey60") +
        geom_line(
          data = df,
          aes(y = Mean_Z, group = Protein),
          colour = "grey70",
          alpha = 0.35,
          linewidth = 0.3
        ) +
        geom_ribbon(
          aes(ymin = Mean - SD, ymax = Mean + SD, fill = Cluster),
          alpha = 0.25
        ) +
        geom_line(aes(y = Mean, colour = Cluster), linewidth = 1.2) +
        geom_point(aes(y = Mean, colour = Cluster), size = 2.5) +
        facet_wrap(~Cluster_Label, ncol = 3) +
        scale_colour_manual(values = zscore_cluster_colors()) +
        scale_fill_manual(values = zscore_cluster_colors()) +
        labs(x = NULL, y = "Mean Z-score") +
        theme_bw() +
        theme(
          text = element_text(size = 14),
          strip.text = element_text(face = "bold", size = 12),
          strip.background = element_blank(),
          axis.text.x = element_text(
            angle = 45,
            hjust = 1,
            face = "bold",
            colour = "black"
          ),
          axis.text.y = element_text(face = "bold", colour = "black"),
          axis.title = element_text(face = "bold"),
          legend.position = "none"
        )
    }

    output$cluster_profile_plot <- renderPlot({
      shinyjs::show(id = "sp_cluster_profile")
      on.exit(shinyjs::hide(id = "sp_cluster_profile"), add = TRUE)
      p <- build_cluster_profile_plot()
      req(!is.null(p))
      p
    })

    # ── GO enrichment on heatmap clusters ────────────────────────────────────
    observe({
      cl <- zscore_clusters()
      req(cl)
      sizes <- as.integer(table(cl$cluster))
      choices <- setNames(
        levels(cl$cluster),
        sprintf("Cluster %s (n = %d)", levels(cl$cluster), sizes)
      )
      keep <- intersect(isolate(input$cluster_ora_clusters), choices)
      updateSelectizeInput(
        session,
        "cluster_ora_clusters",
        choices = choices,
        selected = if (length(keep) > 0) keep else choices
      )
    })

    cluster_ora_ev <- eventReactive(input$run_cluster_ora, {
      cl <- zscore_clusters()
      req(cl)
      selected <- input$cluster_ora_clusters
      if (is.null(selected) || length(selected) == 0) {
        stop("Select at least one cluster to enrich.", call. = FALSE)
      }

      withProgress(
        message = "GO enrichment on protein clusters...",
        value = 0.1,
        {
          taxon_id <- trimws(input$uniprot_taxon %||% "")
          ont <- input$cluster_ora_ontology %||% "BP"
          fdr_cutoff <- input$cluster_ora_fdr %||% 0.2
          if (!is.numeric(fdr_cutoff) || is.na(fdr_cutoff) || fdr_cutoff <= 0) {
            fdr_cutoff <- 0.2
          }
          fdr_cutoff <- min(fdr_cutoff, 1)

          use_uniprot <- identical(input$go_source, "uniprot")
          go_sets <- NULL
          if (use_uniprot) {
            incProgress(0.2, detail = "Fetching GO annotations from UniProt")
            up <- prepare_uniprot_go(rownames(raw_matrix()), ont)
            orgdb <- NULL
            go_sets <- up$go_sets
            id_res <- list(
              keytype = "UNIPROT",
              map = up$map,
              labels = go_sets$labels
            )
          } else {
            incProgress(0.2, detail = "Resolving organism annotation (OrgDb)")
            cached <- go_background_cache()
            if (!is.null(cached) && identical(cached$taxon, taxon_id)) {
              orgdb <- cached$orgdb
            } else {
              orgdb <- ensure_orgdb(taxon_id)
              go_background_cache(list(taxon = taxon_id, orgdb = orgdb))
            }

            incProgress(0.35, detail = "Resolving protein identifiers")
            id_res <- resolve_go_ids(
              extract_uniprot_lookup_id(rownames(raw_matrix())),
              orgdb
            )
          }
          keytype <- id_res$keytype
          universe <- unique(unname(id_res$map[!is.na(id_res$map)]))

          gene_clusters <- lapply(selected, function(k) {
            to_go_keys(
              id_res,
              extract_uniprot_lookup_id(
                names(cl$cluster)[as.character(cl$cluster) == k]
              )
            )
          })
          names(gene_clusters) <- paste("Cluster", selected)
          gene_clusters <- gene_clusters[
            vapply(gene_clusters, length, integer(1)) > 0
          ]
          if (length(gene_clusters) == 0) {
            stop("The selected clusters contain no proteins.", call. = FALSE)
          }

          if (use_uniprot) {
            cluster_keys <- unique(unlist(gene_clusters))
            n_ann <- sum(cluster_keys %in% go_sets$term2gene$gene)
            coverage_pct <- 100 * n_ann / length(cluster_keys)
            showNotification(
              sprintf(
                "GO annotation coverage: %d of %d cluster accessions (%.1f%%) have GO annotations in UniProt.",
                n_ann,
                length(cluster_keys),
                coverage_pct
              ),
              type = if (coverage_pct < 50) "warning" else "message",
              duration = 10
            )
          }

          incProgress(0.6, detail = "Running enrichGO per cluster...")
          enrich_df <- tryCatch(
            run_per_contrast_enrichment(
              gene_clusters = gene_clusters,
              orgdb = orgdb,
              keytype = keytype,
              universe = universe,
              ont = ont,
              pvalue_cutoff = fdr_cutoff,
              qvalue_cutoff = fdr_cutoff,
              labels = id_res$labels,
              go_sets = go_sets
            ),
            error = function(e) {
              stop(
                "clusterProfiler enrichment failed (",
                conditionMessage(e),
                "). Verify the organism and that the protein IDs map to the ",
                "selected OrgDb keyType (",
                keytype,
                ").",
                call. = FALSE
              )
            }
          )

          if (is.null(enrich_df)) {
            stop(
              "enrichGO found no GO terms passing the adj. p-value cutoff of ",
              fdr_cutoff,
              " for any selected cluster. Try raising the cutoff, changing the ",
              "GO category, or using fewer/larger clusters.",
              call. = FALSE
            )
          }

          enrich_df$Cluster <- factor(
            as.character(enrich_df$Group),
            levels = names(gene_clusters)
          )
          enrich_df$Group <- NULL
          enrich_df$GeneRatio_num <- parse_ratio_fraction(enrich_df$GeneRatio)

          incProgress(1.0, detail = "Rendering outputs")
          enrich_df
        }
      )
    })

    cluster_ora_top <- reactive({
      df <- cluster_ora_ev()
      req(!is.null(df))
      top_n <- as.integer(input$cluster_ora_top_n %||% 8)
      if (is.na(top_n) || top_n < 1) {
        top_n <- 8L
      }
      df |>
        dplyr::group_by(Cluster) |>
        dplyr::slice_min(p.adjust, n = top_n, with_ties = FALSE) |>
        dplyr::ungroup()
    })

    output$cluster_ora_plot_ui <- renderUI({
      attempt <- tryCatch(
        cluster_ora_ev(),
        shiny.silent.error = function(e) "not_run",
        error = function(e) {
          showNotification(
            paste("Cluster GO enrichment failed:", conditionMessage(e)),
            type = "error",
            duration = 10
          )
          "error"
        }
      )
      if (identical(attempt, "not_run")) {
        return(tags$p(
          style = "color:#adb5bd;text-align:center;padding:20px;",
          "Select clusters and click 'Run GO enrichment on clusters'."
        ))
      }
      if (identical(attempt, "error")) {
        return(tags$p(
          style = "color:#e07070;text-align:center;padding:20px;",
          "Cluster GO enrichment encountered an error. Check the notification for details."
        ))
      }
      n_terms <- nrow(tryCatch(cluster_ora_top(), error = function(e) attempt))
      plotOutput(
        ns("cluster_ora_plot"),
        height = paste0(max(400L, as.integer(n_terms) * 26L + 140L), "px")
      )
    })

    build_cluster_ora_plot <- function() {
      df <- cluster_ora_top()
      if (is.null(df) || nrow(df) == 0) {
        return(NULL)
      }

      df <- df |>
        dplyr::mutate(
          Description = tidytext::reorder_within(
            Description,
            GeneRatio_num,
            Cluster
          )
        )

      ggplot(
        df,
        aes(x = GeneRatio_num, y = Description, size = Count, colour = p.adjust)
      ) +
        geom_point() +
        tidytext::scale_y_reordered() +
        facet_wrap(~Cluster, scales = "free_y", ncol = 1) +
        scale_colour_viridis_c(option = "plasma", direction = -1) +
        labs(
          x = "Gene ratio",
          y = NULL,
          colour = "adj. p-value",
          size = "Count"
        ) +
        theme_bw() +
        theme(
          text = element_text(size = 13),
          strip.text = element_text(face = "bold", size = 12),
          strip.background = element_blank(),
          axis.text.y = element_text(colour = "black"),
          axis.title = element_text(face = "bold")
        )
    }

    output$cluster_ora_plot <- renderPlot({
      shinyjs::show(id = "sp_cluster_ora")
      on.exit(shinyjs::hide(id = "sp_cluster_ora"), add = TRUE)
      p <- build_cluster_ora_plot()
      req(!is.null(p))
      p
    })

    output$cluster_ora_table <- DT::renderDataTable({
      df <- tryCatch(
        cluster_ora_ev(),
        shiny.silent.error = function(e) NULL,
        error = function(e) NULL
      )
      req(!is.null(df), nrow(df) > 0)
      keep <- intersect(
        c(
          "Cluster",
          "ONTOLOGY",
          "ID",
          "Description",
          "GeneRatio",
          "BgRatio",
          "pvalue",
          "p.adjust",
          "qvalue",
          "Count",
          "geneID"
        ),
        names(df)
      )
      out <- df[, keep, drop = FALSE]
      for (col in intersect(c("pvalue", "p.adjust", "qvalue"), names(out))) {
        out[[col]] <- signif(out[[col]], 3)
      }
      DT::datatable(
        out,
        rownames = FALSE,
        filter = "top",
        options = list(pageLength = 10, scrollX = TRUE),
        class = "display compact"
      )
    })

    output$download_cluster_ora <- downloadHandler(
      filename = function() {
        paste0("cluster_GO_enrichment_", Sys.Date(), ".tsv")
      },
      content = function(file) {
        data.table::fwrite(
          cluster_ora_ev(),
          file = file,
          sep = "\t",
          na = "NA"
        )
      }
    )

    # ── UpSet — Proteins by Condition ──────────────────────────────────────────────
    upset_sets <- reactive({
      req(raw_matrix(), meta_edit_df())
      mat <- raw_matrix()
      meta <- meta_edit_df()
      conditions <- unique(meta$Condition)
      sets <- lapply(conditions, function(cond) {
        samples <- meta$Sample[meta$Condition == cond]
        samples <- intersect(samples, colnames(mat))
        if (length(samples) == 0) {
          return(character(0))
        }
        sub <- mat[, samples, drop = FALSE]
        rownames(sub)[apply(sub, 1, function(x) any(!is.na(x)))]
      })
      names(sets) <- conditions
      sets[vapply(sets, length, integer(1)) > 0]
    })

    upset_table_data <- reactive({
      sets <- upset_sets()
      req(length(sets) >= 1)

      all_proteins <- sort(unique(unlist(sets, use.names = FALSE)))
      cond_names <- names(sets)

      presence <- vapply(
        sets,
        function(members) all_proteins %in% members,
        logical(length(all_proteins))
      )
      presence <- matrix(
        presence,
        nrow = length(all_proteins),
        dimnames = list(all_proteins, cond_names)
      )

      intersection <- apply(presence, 1, function(row) {
        paste(cond_names[row], collapse = " & ")
      })
      degree <- rowSums(presence)

      df <- data.frame(
        Protein = all_proteins,
        Intersection = intersection,
        Degree = as.integer(degree),
        stringsAsFactors = FALSE,
        check.names = FALSE
      )
      ind <- as.data.frame(presence + 0L, check.names = FALSE)
      df <- cbind(df, ind)
      set_sizes <- table(df$Intersection)
      df$.size <- as.integer(set_sizes[df$Intersection])
      df <- df[order(-df$.size, df$Intersection, df$Protein), ]
      df$.size <- NULL
      rownames(df) <- NULL
      df
    })

    output$upset_table <- DT::renderDataTable({
      req(upset_table_data())
      DT::datatable(
        upset_table_data(),
        rownames = FALSE,
        filter = "top",
        options = list(
          pageLength = 15,
          scrollX = TRUE,
          order = list(list(2, "desc"))
        ),
        class = "display compact"
      )
    })

    output$download_upset_table <- downloadHandler(
      filename = function() {
        paste0("upset_intersections_", Sys.Date(), ".tsv")
      },
      content = function(file) {
        data.table::fwrite(
          upset_table_data(),
          file = file,
          sep = "\t",
          na = "NA"
        )
      }
    )

    output$upset_plot_ui <- renderUI({
      req(upset_sets())
      n_cond <- length(upset_sets())
      h <- max(500, 300 + n_cond * 40)
      plotOutput(ns("upset_plot"), height = paste0(h, "px"))
    })

    output$upset_plot <- renderPlot({
      shinyjs::show(id = "sp_upset")
      on.exit(shinyjs::hide(id = "sp_upset"), add = TRUE)
      sets <- upset_sets()
      req(length(sets) >= 2)

      m <- ComplexHeatmap::make_comb_mat(sets)
      ComplexHeatmap::UpSet(
        m,
        comb_order = order(ComplexHeatmap::comb_size(m), decreasing = TRUE),
        top_annotation = ComplexHeatmap::upset_top_annotation(
          m,
          add_numbers = TRUE,
          annotation_name_rot = 0,
          annotation_name_gp = grid::gpar(fontsize = 12, fontface = "bold"),
          gp = grid::gpar(fill = "#1B4965")
        ),
        right_annotation = ComplexHeatmap::upset_right_annotation(
          m,
          add_numbers = TRUE,
          annotation_name_gp = grid::gpar(fontsize = 12, fontface = "bold"),
          gp = grid::gpar(fill = "#5FA8D3")
        ),
        row_names_gp = grid::gpar(fontsize = 11, fontface = "bold"),
        column_title = "Proteins detected per condition",
        column_title_gp = grid::gpar(fontsize = 14, fontface = "bold")
      )
    })

    # ── SAM-only outputs (hidden by the body unless the run was SAM) ───────
    sam_run <- reactive({
      res <- limma_results_ev()
      req(identical(res$stat_method, "sam"), res$sam)
      res
    })

    output$sam_plot <- renderPlot({
      res <- sam_run()
      aes_cfg <- da_aesthetics()
      sam_qq_plot(
        res$limma_results,
        res$sam$summary,
        ncol = aes_cfg$ncol,
        font_size = aes_cfg$font_size,
        base_theme = aes_cfg$theme_obj
      )
    })

    output$sam_scatter_plot <- renderPlot({
      sam_scatter_plot(sam_run()$limma_results)
    })

    output$sam_summary_table <- DT::renderDataTable({
      res <- sam_run()
      # Calls after the |log2FC| cutoff and the imputation rule, next to the
      # raw SAM calls the FDR estimate refers to.
      final <- table(
        res$limma_results$comparison[
          res$limma_results$status != "Not significant"
        ]
      )
      sm <- res$sam$summary
      data.frame(
        Contrast = sm$comparison,
        `Proteins tested` = sm$n_tested,
        Permutations = paste0(
          sm$n_perm,
          ifelse(sm$complete_enumeration, " (all", " (random"),
          ifelse(sm$blocked, ", within batch)", ")")
        ),
        s0 = signif(sm$s0, 3),
        pi0 = round(sm$pi0, 3),
        Delta = signif(sm$delta, 3),
        `Cutoff up` = signif(sm$cut_up, 3),
        `Cutoff down` = signif(sm$cut_down, 3),
        `Called by SAM` = sm$n_called,
        `Falsely called (est.)` = round(sm$n_false, 1),
        `FDR (est.)` = signif(sm$FDR, 3),
        `Significant after cutoffs` = as.integer(final[sm$comparison]),
        check.names = FALSE
      ) |>
        DT::datatable(
          rownames = FALSE,
          options = list(dom = "t", scrollX = TRUE)
        )
    })

    output$sam_delta_table <- DT::renderDataTable({
      dt <- sam_run()$sam$delta_table
      data.frame(
        Contrast = factor(dt$comparison),
        Delta = signif(dt$delta, 4),
        `Cutoff up` = signif(dt$cut_up, 4),
        `Cutoff down` = signif(dt$cut_down, 4),
        `Called` = dt$n_called,
        `Falsely called (est.)` = round(dt$n_false, 2),
        `FDR (est.)` = signif(dt$FDR, 3),
        check.names = FALSE
      ) |>
        DT::datatable(
          rownames = FALSE,
          filter = "top",
          options = list(pageLength = 15, scrollX = TRUE)
        )
    })

    # ── limma / SAM results table ──────────────────────────────────────────
    output$limma_table_comparison_ui <- renderUI({
      res <- limma_results_ev()
      req(res$limma_results)
      comps <- unique(res$limma_results$comparison)
      selectInput(
        ns("limma_table_comparison"),
        "Comparison",
        choices = c("All", comps),
        selected = "All"
      )
    })

    limma_table_data <- reactive({
      res <- limma_results_ev()
      req(res$limma_results)
      df <- res$limma_results

      comp <- input$limma_table_comparison %||% "All"
      if (comp != "All") {
        df <- df[df$comparison == comp, , drop = FALSE]
      }

      st <- input$limma_table_status %||% "All"
      if (st == "Significant only") {
        df <- df[df$status != "Not significant", , drop = FALSE]
      } else if (st != "All") {
        df <- df[df$status == st, , drop = FALSE]
      }

      keep_cols <- intersect(
        c(
          "Protein",
          "comparison",
          "status",
          "logFC",
          "AveExpr",
          # limma: t, adj.P.Val, B, MDD columns. SAM: d, d_expected, s0,
          # q.value, sam_delta. Whichever set the run produced is shown.
          "t",
          "d",
          "d_expected",
          "P.Value",
          "adj.P.Val",
          "q.value",
          "B",
          "SE",
          "s0",
          "sam_delta",
          "Conditional_MDD_Log2FC",
          "Above_MDD",
          "imputation_driven"
        ),
        names(df)
      )
      df <- df[, keep_cols, drop = FALSE]
      fdr_col <- stat_result_columns(df)$fdr
      df <- df[order(df[[fdr_col]], -abs(df$logFC)), , drop = FALSE]
      rownames(df) <- NULL
      df
    })

    output$limma_results_table <- DT::renderDataTable({
      df <- limma_table_data()
      req(nrow(df) > 0)

      round_cols <- intersect(
        c(
          "logFC",
          "AveExpr",
          "t",
          "d",
          "d_expected",
          "B",
          "SE",
          "s0",
          "sam_delta",
          "Conditional_MDD_Log2FC"
        ),
        names(df)
      )
      sci_cols <- intersect(c("P.Value", "adj.P.Val", "q.value"), names(df))

      DT::datatable(
        df,
        rownames = FALSE,
        filter = "top",
        options = list(
          pageLength = 25,
          scrollX = TRUE,
          order = list()
        ),
        class = "display compact"
      ) |>
        DT::formatRound(columns = round_cols, digits = 3) |>
        DT::formatSignif(columns = sci_cols, digits = 3)
    })

    output$download_limma_table <- downloadHandler(
      filename = function() {
        comp <- input$limma_table_comparison %||% "All"
        tag <- if (comp == "All") {
          "all_contrasts"
        } else {
          gsub("[^A-Za-z0-9]+", "_", comp)
        }
        paste0(
          limma_results_ev()$stat_method %||% "limma",
          "_table_",
          tag,
          "_",
          Sys.Date(),
          ".tsv"
        )
      },
      content = function(file) {
        data.table::fwrite(
          limma_table_data(),
          file = file,
          sep = "\t",
          na = "NA"
        )
      }
    )
  })
}
