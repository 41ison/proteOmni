# A 400-protein slice keeps the KNN / BPCA / missForest runs fast.
imp_input <- pq_log2_67[seq_len(400), ]
observed <- !is.na(imp_input)

test_that("complete data is returned untouched", {
  expect_identical(
    groupwise_imputation_fast(
      pq_log2_complete[1:50, ],
      pq_groups,
      verbose = FALSE
    ),
    pq_log2_complete[1:50, ]
  )
})

test_that("MinProb fills every gap, keeps observed values, and draws low", {
  set.seed(7310)
  out <- groupwise_imputation_fast(
    imp_input,
    pq_groups,
    method = "minprob",
    verbose = FALSE
  )
  expect_false(anyNA(out))
  expect_identical(out[observed], imp_input[observed])

  # Sample-wise: draws come from N(mean - 1.8 SD, 0.3 SD) of each sample's own
  # observed values, so they sit well below that sample's mean.
  for (j in seq_len(ncol(imp_input))) {
    col_obs <- imp_input[observed[, j], j]
    draws <- out[!observed[, j], j]
    if (!length(draws)) {
      next
    }
    expect_true(all(draws < mean(col_obs)))
    expect_lt(
      abs(mean(draws) - (mean(col_obs) - 1.8 * sd(col_obs))),
      0.5 * sd(col_obs)
    )
  }
})

test_that("MinProb draws do not depend on the protein's own values", {
  # Shifting one protein's observed values must not move its imputed draws.
  row <- which(rowSums(!observed) > 0)[1]
  shifted <- imp_input
  shifted[row, ] <- shifted[row, ] + 5
  set.seed(5108)
  a <- groupwise_imputation_fast(
    imp_input,
    pq_groups,
    "minprob",
    verbose = FALSE
  )
  set.seed(5108)
  b <- groupwise_imputation_fast(
    shifted,
    pq_groups,
    "minprob",
    verbose = FALSE
  )
  miss <- !observed[row, ]
  expect_equal(a[row, miss], b[row, miss], tolerance = 0.05)
})

test_that("MinProb is reproducible under a seed", {
  set.seed(1904)
  a <- groupwise_imputation_fast(
    imp_input,
    pq_groups,
    method = "minprob",
    verbose = FALSE
  )
  set.seed(1904)
  b <- groupwise_imputation_fast(
    imp_input,
    pq_groups,
    method = "minprob",
    verbose = FALSE
  )
  expect_identical(a, b)
})

test_that("MinProb leaves rows that are all-NA within a group as NA", {
  x <- pq_log2[c("A0A0U1RRL7", "P02769"), ] # first is missing in all of m0
  set.seed(2266)
  out <- suppressWarnings(
    groupwise_imputation_fast(x, pq_groups, method = "minprob", verbose = FALSE)
  )
  expect_true(all(is.na(out["A0A0U1RRL7", pq_groups == "m0"])))
  expect_false(anyNA(out["A0A0U1RRL7", pq_groups == "m1"]))
})

test_that("KNN and missForest also leave all-NA-within-group rows as NA", {
  skip_if_not_installed("impute")
  skip_if_not_installed("missForest")
  x <- rbind(pq_log2["A0A0U1RRL7", , drop = FALSE], imp_input[1:60, ])
  set.seed(6620)
  for (m in c("knn", "missforest")) {
    out <- suppressWarnings(
      groupwise_imputation_fast(x, pq_groups, method = m, verbose = FALSE)
    )
    expect_true(all(is.na(out["A0A0U1RRL7", pq_groups == "m0"])))
    expect_false(anyNA(out[-1, ]))
  }
})

test_that("KNN imputation fills gaps and keeps observed values", {
  skip_if_not_installed("impute")
  out <- groupwise_imputation_fast(
    imp_input,
    pq_groups,
    method = "knn",
    verbose = FALSE
  )
  expect_false(anyNA(out))
  expect_equal(out[observed], imp_input[observed])
  expect_equal(dimnames(out), dimnames(imp_input))
})

test_that("KNN fills proteins observed once in a group from neighbours, not the sample mean", {
  skip_if_not_installed("impute")
  cols <- which(pq_groups == "m0")
  n_obs <- rowSums(!is.na(pq_log2[, cols]))
  once <- n_obs == 1
  expect_gt(sum(once), 50)

  # impute.knn's default rowmax would warn and mean-impute these rows.
  expect_no_warning(
    out <- groupwise_imputation_fast(
      pq_log2,
      pq_groups,
      method = "knn",
      verbose = FALSE,
      knn_k = 10
    )
  )
  expect_false(anyNA(out[n_obs > 0, cols]))

  own_value <- rowMeans(pq_log2[once, cols], na.rm = TRUE)
  for (j in cols) {
    gap <- once & is.na(pq_log2[, j])
    fills <- out[gap, j]
    sample_mean <- mean(pq_log2[, j], na.rm = TRUE)
    # Mean imputation would give every such protein the same value.
    expect_gt(length(unique(round(fills, 6))), length(fills) / 2)
    # These proteins are low-abundance; their fills should sit near their own
    # level, well below the sample mean.
    expect_lt(mean(fills), sample_mean - 1)
    expect_lt(abs(mean(fills) - mean(own_value)), 0.5)
    expect_gt(cor(fills, own_value[rownames(pq_log2)[gap]]), 0.5)
  }
})

test_that("KNN k is chosen by cross-validation, reproducibly, without touching the RNG", {
  skip_if_not_installed("impute")
  set.seed(2207)
  before <- .Random.seed
  k1 <- select_knn_k(imp_input, pq_groups)
  expect_identical(.Random.seed, before)
  expect_identical(select_knn_k(imp_input, pq_groups), k1)
  expect_true(k1 %in% c(3L, 5L, 8L, 10L, 15L, 20L))

  out <- groupwise_imputation_fast(imp_input, pq_groups, "knn", verbose = FALSE)
  expect_identical(attr(out, "knn_k"), k1)
  fixed <- groupwise_imputation_fast(
    imp_input,
    pq_groups,
    "knn",
    verbose = FALSE,
    knn_k = 7
  )
  expect_identical(attr(fixed, "knn_k"), 7L)
})

test_that("KNN k is bounded by the number of proteins, not samples", {
  skip_if_not_installed("impute")
  expect_identical(select_knn_k(imp_input[1:4, ], pq_groups), 3L)
})

test_that("BPCA imputation fills gaps and keeps observed values", {
  skip_if_not_installed("pcaMethods")
  set.seed(3390)
  out <- groupwise_imputation_fast(
    imp_input,
    pq_groups,
    method = "bpca",
    verbose = FALSE
  )
  expect_false(anyNA(out))
  expect_equal(out[observed], imp_input[observed], tolerance = 1e-8)
  expect_equal(dimnames(out), dimnames(imp_input))
})

test_that("missForest imputation fills gaps and keeps observed values", {
  skip_if_not_installed("missForest")
  set.seed(8127)
  sub <- imp_input[1:60, ]
  out <- groupwise_imputation_fast(
    sub,
    pq_groups,
    method = "missforest",
    verbose = FALSE
  )
  expect_false(anyNA(out))
  expect_equal(out[!is.na(sub)], sub[!is.na(sub)])
})

test_that("missForest is reproducible without a caller seed and leaves the RNG untouched", {
  skip_if_not_installed("missForest")
  sub <- imp_input[1:60, ]

  # Different caller seeds: identical output must come from the internal seed.
  set.seed(4471)
  before <- .Random.seed
  a <- groupwise_imputation_fast(sub, pq_groups, "missforest", verbose = FALSE)
  expect_identical(.Random.seed, before)

  set.seed(9056)
  before <- .Random.seed
  b <- groupwise_imputation_fast(sub, pq_groups, "missforest", verbose = FALSE)
  expect_identical(.Random.seed, before)

  expect_identical(a, b)
})

test_that("compiled groupwise_imputation_fast matches groupwise_imputation for every strategy", {
  sub <- imp_input[1:60, ]

  set.seed(991)
  mp_fast <- groupwise_imputation_fast(
    sub,
    pq_groups,
    method = "minprob",
    verbose = FALSE
  )
  set.seed(991)
  mp_interp <- groupwise_imputation(
    sub,
    pq_groups,
    method = "minprob",
    verbose = FALSE
  )
  expect_identical(mp_fast, mp_interp)

  if (requireNamespace("impute", quietly = TRUE)) {
    expect_identical(
      groupwise_imputation_fast(sub, pq_groups, method = "knn", verbose = FALSE),
      groupwise_imputation(sub, pq_groups, method = "knn", verbose = FALSE)
    )
  }

  if (requireNamespace("pcaMethods", quietly = TRUE)) {
    set.seed(992)
    bp_fast <- groupwise_imputation_fast(
      sub,
      pq_groups,
      method = "bpca",
      verbose = FALSE
    )
    set.seed(992)
    bp_interp <- groupwise_imputation(
      sub,
      pq_groups,
      method = "bpca",
      verbose = FALSE
    )
    expect_identical(bp_fast, bp_interp)
  }

  if (requireNamespace("missForest", quietly = TRUE)) {
    expect_identical(
      groupwise_imputation_fast(
        sub,
        pq_groups,
        method = "missforest",
        verbose = FALSE
      ),
      groupwise_imputation(
        sub,
        pq_groups,
        method = "missforest",
        verbose = FALSE
      )
    )
  }
})

test_that("missForest, KNN and BPCA fallbacks trigger cleanly on degenerate inputs", {
  skip_if_not_installed("missForest")
  skip_if_not_installed("impute")

  # 1. KNN -> MinProb fallback when a sample exceeds impute.knn's colmax (80% missing).
  sub_colmax <- pq_log2_complete[1:40, 1:6]
  sub_colmax[1:36, 1] <- NA # 90% missing in sample 1, observed in samples 2-3
  set.seed(42)
  expect_warning(
    knn_fb <- groupwise_imputation_fast(
      sub_colmax,
      pq_groups[1:6],
      method = "knn",
      verbose = FALSE,
      knn_k = 5
    ),
    "KNN imputation failed, falling back to MinProb"
  )
  expect_false(anyNA(knn_fb))
  expect_identical(knn_fb[!is.na(sub_colmax)], sub_colmax[!is.na(sub_colmax)])

  # 2. BPCA -> KNN fallback when only 1 observed protein row exists.
  if (requireNamespace("pcaMethods", quietly = TRUE)) {
    sub_1row <- pq_log2_complete[1, 1:6, drop = FALSE]
    sub_1row[1, 1] <- NA
    expect_warning(
      bp_fb <- groupwise_imputation_fast(
        sub_1row,
        pq_groups[1:6],
        method = "bpca",
        verbose = FALSE,
        knn_k = 1
      ),
      "Bayesian PCA imputation failed, falling back to KNN"
    )
    expect_false(anyNA(bp_fb))
    expect_equal(bp_fb[1, -1], sub_1row[1, -1])
  }

  # 3. All-NA sample column inside a 3-sample and 4-sample group: missForest's
  # internal column drop must NOT crash or recycle columns across samples.
  for (n_g1 in c(3L, 4L)) {
    cols <- if (n_g1 == 3L) 1:6 else c(1:3, 3L, 4:6)
    sub_empty <- imp_input[1:40, cols]
    colnames(sub_empty) <- paste0("s", seq_along(cols))
    grp_empty <- c(rep("g1", n_g1), rep("g2", 3))
    sub_empty[, n_g1] <- NA # last sample of g1 is completely empty

    expect_warning(
      mf_empty <- groupwise_imputation_fast(
        sub_empty,
        grp_empty,
        method = "missforest",
        verbose = FALSE
      ),
      "missForest imputation failed for group 'g1'"
    )
    expect_equal(dim(mf_empty), dim(sub_empty))
    expect_false(anyNA(mf_empty))
    # Observed values in g1's other samples and g2 must stay untouched (never recycled).
    obs_mask <- !is.na(sub_empty)
    expect_identical(mf_empty[obs_mask], sub_empty[obs_mask])
    expect_false(identical(unname(mf_empty[, 1]), unname(mf_empty[, n_g1])))
  }
})

test_that("unknown method is rejected", {
  expect_error(
    groupwise_imputation_fast(
      imp_input,
      pq_groups,
      method = "zero",
      verbose = FALSE
    ),
    "Unknown imputation method"
  )
})
