# Centring, standardising and principal components (specification, section 4).
# Four modes: none, parallel (parallel analysis, permutation form), mle
# (evidence of probabilistic PCA, Minka 2000) and manual. Both automatic
# rules are existing methods; neither estimates the number of components
# that is best for a density cluster tree.

PCA_QUANTILE <- 0.95
RANK_TOLERANCE <- 1e-12

col_sds <- function(x) sqrt(colSums(sweep(x, 2L, colMeans(x))^2) / (nrow(x) - 1))

col_ranges_equal <- function(x) apply(x, 2L, max) == apply(x, 2L, min)

# Column means, scales (1 unless `standardize`) and the number of constant columns.
center_scale <- function(x, standardize) {
  mean <- colMeans(x)
  if (!standardize) return(list(mean = mean, scale = rep(1, ncol(x)), constant = 0L))
  constant <- col_ranges_equal(x)
  scale <- col_sds(x)
  scale[constant] <- 1
  list(mean = mean, scale = scale, constant = sum(constant))
}

center_matrix <- function(x, mean, scale) sweep(sweep(x, 2L, mean), 2L, scale, "/")

# Eigenvalues of the covariance matrix of the centred matrix z, decreasing.
cov_eigenvalues <- function(z) {
  n <- nrow(z)
  d <- ncol(z)
  M <- (if (d <= n) crossprod(z) else tcrossprod(z)) / (n - 1)
  ev <- eigen(M, symmetric = TRUE, only.values = TRUE)$values
  pmax(ev[seq_len(min(n, d))], 0)
}

# Eigenvalues, eigenvectors (columns) and rank of the covariance of z. Sign
# rule: the entry of largest absolute value of every eigenvector is positive.
decompose <- function(z) {
  n <- nrow(z)
  d <- ncol(z)
  if (d <= n) {
    eg <- eigen(crossprod(z) / (n - 1), symmetric = TRUE)
    ev <- pmax(eg$values, 0)
    vec <- eg$vectors
  } else {
    eg <- eigen(tcrossprod(z) / (n - 1), symmetric = TRUE)
    ev <- pmax(eg$values, 0)
    vec <- suppressWarnings(sweep(crossprod(z, eg$vectors), 2L, sqrt((n - 1) * ev), "/"))
  }
  rank <- if (ev[1L] > 0) sum(ev > RANK_TOLERANCE * ev[1L]) else 0L
  keep <- seq_len(rank)
  ev <- ev[keep]
  vec <- vec[, keep, drop = FALSE]
  if (rank > 0L) {
    pivot <- apply(abs(vec), 2L, which.max)
    vec <- sweep(vec, 2L, sign(vec[cbind(pivot, keep)]), "*")
  }
  list(eigenvalues = ev, vectors = vec, rank = as.integer(rank))
}

#' Null eigenvalues of parallel analysis (permutation form)
#'
#' Every column of the centred matrix is permuted independently and the
#' eigenvalues of the covariance matrix of the permuted matrix are computed.
#' This is the null distribution used by `pca = "parallel"` in [atdc()] and
#' [pca_select()]: the columns keep their distributions and lose every
#' dependence on one another (Buja and Eyuboglu 1992).
#'
#' @param z Numeric matrix, centred (and scaled if the analysis is to be done
#'   on the correlation matrix).
#' @param n_permutations Number of permuted matrices.
#' @param permutations Optional list of integer matrices with the dimensions
#'   of `z`: explicit permutations (column `j` of the permuted matrix is
#'   `z[permutations[[b]][, j], j]`), for tests of agreement between
#'   implementations.
#' @return A matrix with one row per draw and one column per rank.
#' @references Buja, Eyuboglu (1992). Remarks on parallel analysis.
#'   *Multivariate Behavioral Research* 27(4).
#' @examples
#' z <- scale(matrix(rnorm(600), ncol = 3), scale = FALSE)
#' parallel_analysis(z, n_permutations = 5)
#' @export
parallel_analysis <- function(z, n_permutations = 20L, permutations = NULL) {
  z <- as.matrix(z)
  n <- nrow(z)
  d <- ncol(z)
  one <- function(perm) {
    y <- z
    for (j in seq_len(d)) y[, j] <- z[if (is.null(perm)) sample.int(n) else perm[, j], j]
    cov_eigenvalues(y)
  }
  draws <- if (is.null(permutations)) lapply(seq_len(n_permutations), function(b) one(NULL)) else
    lapply(permutations, one)
  do.call(rbind, draws)
}

#' Log evidence of probabilistic PCA (Minka 2000)
#'
#' Laplace approximation of the log evidence of probabilistic principal
#' component analysis with `k = 1, ..., d - 1` components (Minka 2000,
#' equation 30; the expression used by `PCA(n_components = "mle")` in
#' scikit-learn). `pca = "mle"` keeps the `k` with the largest value.
#'
#' The model is `k` directions of larger variance plus isotropic Gaussian
#' noise. On data without such a noise subspace the maximum is not
#' meaningful.
#'
#' @param eigenvalues All `d` eigenvalues of the covariance matrix,
#'   decreasing, positive and distinct.
#' @param n Number of rows of the data.
#' @return Numeric vector of length `d - 1`.
#' @references Minka (2000). Automatic choice of dimensionality for PCA.
#'   *Advances in Neural Information Processing Systems* 13.
#' @examples
#' x <- matrix(rnorm(2000), ncol = 4) %*% diag(c(5, 3, 1, 1))
#' ev <- eigen(cov(x), symmetric = TRUE)$values
#' which.max(minka_log_evidence(ev, nrow(x)))
#' @export
minka_log_evidence <- function(eigenvalues, n) {
  ev <- as.numeric(eigenvalues)
  d <- length(ev)
  ks <- seq_len(d - 1L)
  i <- seq_len(d)
  log_pu <- -ks * log(2) + cumsum(lgamma((d - i + 1) / 2) - log(pi) * (d - i + 1) / 2)[ks]
  log_pl <- -0.5 * n * cumsum(log(ev))[ks]
  v <- rev(cumsum(rev(ev)))[-1L] / (d - ks)           # mean of the eigenvalues after the k-th
  log_pv <- -0.5 * n * (d - ks) * log(v)
  m <- d * ks - ks * (ks + 1) / 2
  log_pp <- log(2 * pi) * (m + ks) / 2
  upper <- upper.tri(matrix(0, d, d))
  diff <- suppressWarnings(log(outer(ev, ev, "-")))    # [i, j]: log(l_i - l_j)
  diff[!upper] <- 0
  inv <- suppressWarnings(log(outer(1 / ev, 1 / ev, function(a, b) b - a)))   # [i, j]: log(1/l_j - 1/l_i)
  inv[!upper] <- 0
  a1 <- cumsum(rowSums(diff))[ks]
  a2 <- cumsum(colSums(inv))[ks]
  a3 <- vapply(ks, function(k) (d - k) * sum(log(1 / v[k] - 1 / ev[seq_len(k)])), 0)
  log_az <- a1 + a2 + a3 + m * log(n)
  log_pu + log_pl + log_pv + log_pp - 0.5 * log_az - 0.5 * ks * log(n)
}

# Section 4 for `method` in parallel / mle / manual. Never stops for a failed
# selection: the result has status "failed".
run_pca <- function(x, method, n_components = NULL, standardize = FALSE, n_permutations = 20L, seed = NULL,
                    permutations = NULL, keep_scores = TRUE) {
  t0 <- proc.time()[["elapsed"]]
  n <- nrow(x)
  d <- ncol(x)
  cs <- center_scale(x, standardize)
  z <- center_matrix(x, cs$mean, cs$scale)
  dec <- decompose(z)
  ev <- dec$eigenvalues
  rank <- dec$rank
  total <- sum(ev)
  ratio <- if (total > 0) ev / total else numeric(length(ev))
  res <- list(method = method, standardize = isTRUE(standardize), n_features_in = d, n_samples = n,
              n_components = NULL, rank = rank, mean = cs$mean, scale = cs$scale, components = NULL,
              eigenvalues = ev, explained_variance_ratio = ratio, cumulative_variance_ratio = cumsum(ratio),
              status = "ok", reason = NULL, null_quantiles = NULL, n_permutations = NULL, quantile = NULL,
              log_evidence = NULL, seed = seed, elapsed = 0, scores = NULL)
  q <- NULL
  if (method == "manual") {
    if (!is_whole(n_components) || n_components < 1 || n_components > rank) {
      atdc_abort("bad_n_components", max = rank, value = describe(n_components))
    }
    q <- as.integer(n_components)
  } else if (method == "parallel") {
    null <- if (is.null(permutations) && !is.null(seed)) {
      withr::with_seed(seed, parallel_analysis(z, n_permutations))
    } else {
      parallel_analysis(z, n_permutations, permutations)
    }
    thresholds <- apply(null, 2L, stats::quantile, probs = PCA_QUANTILE, names = FALSE, type = 7L)
    thresholds <- thresholds[seq_len(rank)]            # one per reported eigenvalue
    res$null_quantiles <- thresholds
    res$n_permutations <- nrow(null)
    res$quantile <- PCA_QUANTILE
    above <- ev > thresholds
    q <- if (all(above)) rank else which.min(above) - 1L
    if (q == 0L) {
      res$status <- "failed"
      res$reason <- msg_text("reasons", "pca_parallel_none", ev = if (rank) ev[1L] else 0,
                             null = if (rank) thresholds[1L] else 0)
      q <- NULL
    }
  } else if (method == "mle") {
    if (d < 2L) {
      res$status <- "failed"
      res$reason <- msg_text("reasons", "pca_mle_dim")
    } else if (rank < d) {
      res$status <- "failed"
      res$reason <- msg_text("reasons", "pca_mle_rank", rank = rank, d = d, n = n)
    } else if (any(diff(ev) >= 0)) {
      res$status <- "failed"
      res$reason <- msg_text("reasons", "pca_mle_ties")
    } else {
      res$log_evidence <- minka_log_evidence(ev, n)
      q <- which.max(res$log_evidence)
    }
  } else {
    atdc_abort("bad_pca", value = describe(method))
  }
  if (!is.null(q)) {
    res$n_components <- as.integer(q)
    res$components <- dec$vectors[, seq_len(q), drop = FALSE]
    if (keep_scores) res$scores <- z %*% res$components
  }
  res$elapsed <- proc.time()[["elapsed"]] - t0
  structure(res, class = "atdc_pca")
}

#' Principal component step of ATDC on its own
#'
#' Centres the columns (and divides them by their standard deviations if
#' `standardize` is set), computes the principal components and chooses how
#' many to keep. This is the step that [atdc()] runs when its argument `pca`
#' is not `"none"`.
#'
#' * `"parallel"`: parallel analysis in its permutation form (Buja and
#'   Eyuboglu 1992). The eigenvalue of every rank is compared with the 95 %
#'   quantile (Glorfeld 1995) of the eigenvalues of the same rank after every
#'   column has been permuted independently; components are kept up to the
#'   first one that does not exceed its quantile. The null hypothesis is that
#'   the columns are independent. The rule therefore detects dependence
#'   between columns, not variance: uncorrelated columns (for example
#'   principal component scores computed elsewhere) give no component, and
#'   the rule is conservative after a dominant first component and, on the
#'   covariance scale, when the columns have unequal variances.
#' * `"mle"`: the number of components with the largest evidence under
#'   probabilistic PCA, i.e. a few directions of larger variance plus
#'   isotropic Gaussian noise (Minka 2000). It needs more rows than columns
#'   and a covariance matrix of full rank, and it always returns between 1
#'   and `d - 1` components.
#' * `"manual"`: `n_components` as given.
#'
#' Neither automatic rule estimates the number of components that is best
#' for clustering, and principal components discard structure in directions
#' of small variance. When an automatic rule cannot select a number, the
#' result has `status = "failed"` with the reason and the diagnostics, and a
#' warning is signalled; no number is made up.
#'
#' @param x Numeric matrix or data frame, at least 20 rows.
#' @param method `"parallel"`, `"mle"` or `"manual"`.
#' @param n_components Number of components; required with, and only allowed
#'   with, `method = "manual"`.
#' @param standardize Divide every column by its standard deviation
#'   (principal components of the correlation matrix).
#' @param n_permutations Null draws of the parallel analysis.
#' @param seed Integer seed, or `NULL` to draw one from the session generator.
#' @param permutations Optional explicit permutations; see
#'   [parallel_analysis()].
#' @return An object of class `"atdc_pca"`: a list with `method`,
#'   `standardize`, `n_features_in`, `n_components`, `rank`, `mean`, `scale`,
#'   `components`, `eigenvalues`, `explained_variance_ratio`,
#'   `cumulative_variance_ratio`, `status`, `reason`, `null_quantiles`,
#'   `n_permutations`, `quantile`, `log_evidence`, `seed`, `elapsed` and
#'   `scores`. `predict()` applies the transformation to new rows,
#'   `as.data.frame()` gives one row per component, `plot()` draws the
#'   eigenvalues with the selection rule.
#' @references Buja, Eyuboglu (1992) *Multivariate Behavioral Research*
#'   27(4). Glorfeld (1995) *Educational and Psychological Measurement*
#'   55(3). Minka (2000) *Advances in Neural Information Processing Systems*
#'   13.
#' @examples
#' x <- load_example("noisy")            # 12 columns, structure in 2 directions
#' p <- pca_select(x, method = "mle")
#' p$n_components
#' head(as.data.frame(p), 4)
#' dim(predict(p, x[1:5, ]))
#' @export
pca_select <- function(x, method = "parallel", n_components = NULL, standardize = FALSE, n_permutations = 20L,
                       seed = NULL, permutations = NULL) {
  x <- check_x(x)
  check_pca_arguments(method, n_components, standalone = TRUE)
  n_permutations <- check_count("n_permutations", n_permutations)
  if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize)) {
    atdc_abort("bad_standardize", value = describe(standardize))
  }
  seeds <- stage_seeds(seed)
  res <- run_pca(x, method, n_components, standardize, n_permutations, seeds$stages[2L], permutations)
  res$seed <- seeds$seed
  if (res$status != "ok") {
    diag_warn(NULL, "pca_selection_failed", method = method, reason = res$reason)
  } else if (method == "mle" && res$n_components == res$n_features_in - 1L) {
    diag_warn(NULL, "pca_mle_boundary", q = res$n_components, d = res$n_features_in)
  }
  res
}

#' @export
print.atdc_pca <- function(x, ...) {
  if (x$status != "ok") {
    cat(sprintf("PCA (%s): failed - %s\n", x$method, x$reason))
  } else {
    cat(sprintf("PCA (%s%s): %d of %d components, %.1f %% of the variance\n", x$method,
                if (x$standardize) ", standardized" else "", x$n_components, x$n_features_in,
                100 * x$cumulative_variance_ratio[x$n_components]))
  }
  invisible(x)
}

#' @export
predict.atdc_pca <- function(object, newdata, ...) {
  if (is.null(object$components)) {
    atdc_abort("pca_selection_failed", method = object$method, reason = object$reason)
  }
  newdata <- check_x(newdata, min_rows = 1L)
  if (ncol(newdata) != object$n_features_in) {
    atdc_abort("bad_new_data", d = object$n_features_in, value = ncol(newdata))
  }
  center_matrix(newdata, object$mean, object$scale) %*% object$components
}

#' @export
as.data.frame.atdc_pca <- function(x, ...) {
  r <- length(x$eigenvalues)
  out <- data.frame(component = seq_len(r), eigenvalue = x$eigenvalues,
                    explained_variance_ratio = x$explained_variance_ratio,
                    cumulative_variance_ratio = x$cumulative_variance_ratio)
  if (!is.null(x$null_quantiles)) out$null_quantile <- x$null_quantiles[seq_len(r)]
  if (!is.null(x$log_evidence)) out$log_evidence <- c(x$log_evidence, rep(NA_real_, r - length(x$log_evidence)))
  out
}
