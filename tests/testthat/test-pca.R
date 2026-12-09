# Principal component step: conformance, the two selection rules, failures, reuse.

cases <- load_cases("pca")

test_that("the PCA step agrees with the conformance data", {
  for (case in cases) {
    x <- as_matrix(case$X)
    ex <- case$expected
    std <- isTRUE(case$standardize)
    perms <- lapply(case$permutations, function(p) matrix(as.integer(as_matrix(p)), ncol = ncol(x)))
    par <- quiet(pca_select(x, "parallel", standardize = std, permutations = perms))
    expect_identical(par$rank, as.integer(ex$rank), info = case$name)
    expect_lt(max(abs(par$eigenvalues / unlist(ex$eigenvalues) - 1)), 1e-10, label = case$name)
    expect_lt(max(abs(par$explained_variance_ratio / unlist(ex$explained_variance_ratio) - 1)), 1e-10)
    expect_lt(max(abs(par$null_quantiles / unlist(ex$null_quantiles) - 1)), 1e-10, label = case$name)
    expect_identical(par$status, ex$parallel$status, info = case$name)
    expect_identical(par$n_components, if (is.null(ex$parallel$n_components)) NULL else
      as.integer(ex$parallel$n_components), info = case$name)
    mle <- quiet(pca_select(x, "mle", standardize = std))
    expect_identical(mle$status, ex$mle$status, info = case$name)
    expect_identical(mle$n_components, if (is.null(ex$mle$n_components)) NULL else as.integer(ex$mle$n_components),
                     info = case$name)
    if (!is.null(ex$mle$log_evidence)) {
      expect_lt(max(abs(mle$log_evidence / unlist(ex$mle$log_evidence) - 1)), 1e-9, label = case$name)
    }
    man <- pca_select(x, "manual", n_components = ex$manual$n_components, standardize = std)
    tol <- 1e-8 * sqrt(par$eigenvalues[1])
    first <- as_matrix(ex$manual$scores_first_rows)
    expect_lt(max(abs(man$scores[1:8, , drop = FALSE] - first)), tol, label = case$name)
    expect_lt(max(abs(predict(man, x[1:8, , drop = FALSE]) - as_matrix(ex$manual$transform_first_rows))), tol)
    d <- as.matrix(dist(man$scores[1:8, , drop = FALSE]))
    expect_lt(max(abs(unname(d) - as_matrix(ex$manual$distances_first_rows))), tol, label = case$name)
  }
})

signal <- function(seed, n = 600L, d = 10L, q = 3L) {
  withr::with_seed(seed, {
    W <- qr.Q(qr(matrix(rnorm(d * d), d)))[, seq_len(q), drop = FALSE] %*% diag(c(6, 4, 3)[seq_len(q)], q)
    matrix(rnorm(n * q), n) %*% t(W) + matrix(rnorm(n * d), n)
  })
}

test_that("scores and eigenvalues are those of prcomp up to sign", {
  x <- signal(5)
  res <- pca_select(x, "manual", n_components = 4)
  ref <- prcomp(x)
  expect_equal(res$eigenvalues, ref$sdev^2, tolerance = 1e-10)
  expect_equal(abs(res$scores), abs(unname(ref$x[, 1:4])), tolerance = 1e-8)
  pivot <- apply(abs(res$components), 2, which.max)
  expect_true(all(res$components[cbind(pivot, 1:4)] > 0))                 # sign rule
  expect_equal(sum(res$explained_variance_ratio), 1)
  expect_identical(names(as.data.frame(res))[1:4], c("component", "eigenvalue", "explained_variance_ratio",
                                                     "cumulative_variance_ratio"))
})

test_that("parallel analysis follows its rule and its seed", {
  x <- signal(7, n = 800L)
  res <- pca_select(x, "parallel", standardize = TRUE, seed = 0)
  expect_identical(res$status, "ok")
  expect_identical(res$n_components, 3L)
  expect_identical(res$n_permutations, 20L)
  expect_identical(res$quantile, 0.95)
  expect_identical(res$null_quantiles, pca_select(x, "parallel", standardize = TRUE, seed = 0)$null_quantiles)
  expect_false(identical(res$null_quantiles, pca_select(x, "parallel", standardize = TRUE, seed = 1)$null_quantiles))
  q <- res$n_components
  expect_true(all(res$eigenvalues[1:q] > res$null_quantiles[1:q]))
  expect_lte(res$eigenvalues[q + 1], res$null_quantiles[q + 1])
  null <- parallel_analysis(scale(x), 5)
  expect_identical(dim(null), c(5L, 10L))
  expect_equal(rowSums(null), rep(10, 5))                                  # permutation keeps the variances
  before <- .Random.seed
  pca_select(x, "parallel", seed = 3)
  expect_identical(.Random.seed, before)                                   # the session generator is restored
})

test_that("a selection that fails is reported, not invented", {
  x <- withr::with_seed(0, matrix(rnorm(3000), 500) %*% diag(1:6))
  expect_warning(res <- pca_select(x, "parallel", seed = 0), "could not select", class = "atdc_warning")
  expect_identical(res$status, "failed")
  expect_null(res$n_components)
  expect_null(res$scores)
  expect_match(res$reason, "no eigenvalue")
  expect_false(is.null(res$null_quantiles))
  err <- tryCatch(atdc(x, pca = "parallel", seed = 0), atdc_pca_selection_error = function(e) e)
  expect_s3_class(err, "atdc_pca_selection_error")
  expect_identical(err$code, "pca_selection_failed")
  expect_identical(err$result$status, "failed")
  expect_code(predict(res, x), "pca_selection_failed")
  scores <- pca_select(signal(2), "manual", n_components = 6)$scores
  expect_identical(quiet(pca_select(scores, "parallel", seed = 0))$status, "failed")
})

test_that("the evidence is refused when its conditions do not hold", {
  bad <- withr::with_seed(0, list(matrix(rnorm(1000), 25), cbind(matrix(rnorm(300), 100), 0), matrix(rnorm(100), 100)))
  for (x in bad) {
    expect_warning(res <- pca_select(x, "mle"), class = "atdc_warning")
    expect_identical(res$status, "failed")
    expect_null(res$n_components)
    expect_error(atdc(x, pca = "mle"), class = "atdc_pca_selection_error")
  }
  x <- signal(3)
  res <- pca_select(x, "mle")
  expect_true(res$n_components >= 1L && res$n_components <= ncol(x) - 1L)
  expect_identical(which.max(minka_log_evidence(res$eigenvalues, nrow(x))), res$n_components)
})

test_that("the argument rules are enforced", {
  x <- signal(1)
  expect_code(atdc(x, pca = "manual"), "n_components_required")
  expect_code(atdc(x, pca = "parallel", n_components = 2), "n_components_not_allowed")
  expect_code(atdc(x, pca = "mle", n_components = 2), "n_components_not_allowed")
  expect_code(atdc(x, n_components = 2), "n_components_not_allowed")
  expect_code(atdc(x, pca = "stability"), "bad_pca")
  expect_code(atdc(x, pca = "manual", n_components = 0), "bad_n_components")
  expect_code(atdc(x, pca = "manual", n_components = 11), "bad_n_components")
  expect_code(atdc(x, pca = "manual", n_components = 2.5), "bad_n_components")
  expect_code(atdc(x, standardize = "yes"), "bad_standardize")
  expect_code(pca_select(x, "none"), "bad_pca")
})

test_that("nothing is reduced or rescaled by default", {
  x <- blobs(1, list(c(0, 0), c(600, 6)), c(200, 200)) %*% diag(c(100, 1))
  fit <- atdc(x, seed = 0)
  expect_null(fit$pca)
  expect_identical(fit$n_features, 2L)
  expect_identical(fit$features, unname(x))
  expect_true("scale_ratio" %in% codes(fit))
})

test_that("the estimator records and reuses the transformation", {
  ex <- load_example("noisy", return_labels = TRUE)
  fit <- atdc(ex$x, pca = "mle", seed = 0)
  p <- fit$pca
  expect_identical(c(p$n_components, p$n_features_in, fit$n_features_in, fit$n_features), c(2L, 12L, 12L, 2L))
  expect_length(p$eigenvalues, 12L)
  expect_equal(unname(predict(p, ex$x)), unname(fit$features), tolerance = 1e-10)
  expect_identical(predict(fit, ex$x), fit$labels)
  expect_identical(fit$n_clusters, 5L)
  manual <- atdc(ex$x, pca = "manual", n_components = 2, seed = 0)
  expect_identical(manual$labels, fit$labels)
  std <- atdc(ex$x, pca = "manual", n_components = 2, standardize = TRUE, seed = 0)
  expect_equal(sum(std$pca$eigenvalues), 12)
  expect_output(print(p), "PCA \\(mle\\): 2 of 12 components")
})

test_that("more columns than rows are handled", {
  x <- withr::with_seed(0, {
    low <- rbind(matrix(rnorm(60), 30), matrix(rnorm(60), 30) + 8)
    low %*% matrix(rnorm(200), 2) + 0.05 * matrix(rnorm(6000), 60)
  })
  res <- pca_select(x, "manual", n_components = 2)
  expect_lte(res$rank, 59L)
  expect_identical(dim(res$scores), c(60L, 2L))
  expect_identical(atdc(x, pca = "manual", n_components = 2, seed = 0)$n_clusters, 2L)
})
