# Stability under resampling and comparison of partitions (specification,
# section 13). Resampling stability is an existing idea (Ben-Hur et al. 2002;
# Hennig 2007). A stable partition is not a complete one.

MIN_STABILITY <- 0.8

label_codes <- function(v) match(v, sort(unique(v)))

contingency <- function(a, b) {
  ka <- max(a)
  matrix(tabulate((b - 1L) * ka + a, nbins = ka * max(b)), nrow = ka)
}

# Adjusted Rand index (Hubert and Arabie 1985) of two integer label vectors (from 1).
adjusted_rand <- function(a, b) {
  tab <- contingency(a, b)
  pairs <- function(v) sum(v * (v - 1) / 2)
  n <- length(a)
  total <- n * (n - 1) / 2
  nij <- pairs(as.numeric(tab))
  ai <- pairs(as.numeric(rowSums(tab)))
  bj <- pairs(as.numeric(colSums(tab)))
  expected <- ai * bj / total
  top <- (ai + bj) / 2
  if (top == expected) 1 else (nij - expected) / (top - expected)
}

# Normalised mutual information, arithmetic normalisation.
normalized_mutual_information <- function(a, b) {
  tab <- contingency(a, b)
  if (nrow(tab) == 1L && ncol(tab) == 1L) return(1)
  n <- sum(tab)
  pa <- rowSums(tab) / n
  pb <- colSums(tab) / n
  pij <- tab / n
  nz <- pij > 0
  mi <- sum(pij[nz] * log(pij[nz] / outer(pa, pb)[nz]))
  if (mi <= 0) return(0)
  entropy <- function(p) -sum(p[p > 0] * log(p[p > 0]))
  mi / ((entropy(pa) + entropy(pb)) / 2)
}

default_thresholds <- function(fit, n_grid = 25L) {
  tau0 <- fit$noise_floor
  finite <- fit$tree$prominence[is.finite(fit$tree$prominence)]
  top <- max(if (length(finite)) max(finite) else 0, 2 * tau0)
  sort(unique(c(exp(seq(log(tau0 / 2), log(top), length.out = n_grid)), fit$threshold)))
}

#' Stability of the partitions under resampling of the rows
#'
#' Each replicate draws `ceiling(fraction * n)` rows without replacement,
#' draws vertices among them, fits the tree in the same feature matrix with
#' the settings of `fit`, and labels all rows by their nearest vertex. For
#' every threshold of a grid the stability is the mean adjusted Rand index
#' between consecutive replicates. Needs `n_replicates` additional fits.
#'
#' A partition that changes when rows or vertices are redrawn should not be
#' reported as structure. The converse fails: a group too small for the
#' chosen number of vertices is missed in every replicate, and the partition
#' without it is perfectly stable. With a principal component step the
#' stability is that of the tree given the representation: the components
#' are not selected again in the replicates.
#'
#' `stable_thresholds()` lists the grid values at or above the noise floor
#' whose partition has at least two clusters and a stability of at least
#' `min_stability`, finest first. The value 0.8 is a convention, not a test,
#' and the reported partition of the fit is never replaced.
#'
#' @param fit An object returned by [atdc()].
#' @param n_replicates Number of replicates (at least 2).
#' @param fraction Share of the rows in a replicate, between 0 and 1.
#' @param thresholds Thresholds to evaluate. Default: 25 values, geometric
#'   from half the noise floor to the larger of twice the noise floor and the
#'   largest finite prominence, plus the threshold of the fit.
#' @param seed Integer seed. Default: the stream derived from the seed of the
#'   fit.
#' @param x An object returned by `stability_path()`.
#' @param min_stability Smallest stability that is listed.
#' @return `stability_path()`: an object of class `"atdc_stability"` with
#'   `table` (columns `threshold`, `n_clusters` of the original fit,
#'   `stability`, `count_mode`, `count_agreement`), `n_replicates`,
#'   `fraction`, `noise_floor`, `threshold`, `seed` and `at_threshold` (the
#'   stability of the reported partition). `stable_thresholds()`: a data
#'   frame with the rows of `table` that qualify.
#' @references Ben-Hur, Elisseeff, Guyon (2002) *Pacific Symposium on
#'   Biocomputing* 7. Hennig (2007) *Computational Statistics & Data
#'   Analysis* 52(1).
#' @examples
#' fit <- atdc(load_example(), seed = 0)
#' stab <- stability_path(fit, n_replicates = 4)
#' stab$at_threshold
#' stable_thresholds(stab)
#' @export
stability_path <- function(fit, n_replicates = 20L, fraction = 0.8, thresholds = NULL, seed = NULL) {
  check_fit(fit)
  B <- check_count("n_replicates", n_replicates)
  if (B < 2L) atdc_abort("bad_count", name = "n_replicates", value = describe(n_replicates))
  if (!is_number(fraction) || fraction <= 0 || fraction >= 1) {
    atdc_abort("bad_argument", name = "fraction", problem = "must be a number between 0 and 1")
  }
  if (is.null(seed)) {
    stage <- fit$stage_seeds[4L]
    seed <- fit$seed
  } else {
    s <- stage_seeds(seed)
    stage <- s$stages[4L]
    seed <- s$seed
  }
  taus <- if (is.null(thresholds)) default_thresholds(fit) else
    sort(unique(vapply(thresholds, check_threshold, 0, allow_reference = FALSE)))
  F <- fit$features
  n <- fit$n_samples
  ns <- as.integer(ceiling(fraction * n))
  if (ns < fit$n_graph_neighbors + 2L) {
    atdc_abort("bad_argument", name = "fraction", problem = "too few rows remain in a replicate")
  }
  nt <- length(taus)
  run <- function() {
    ari <- numeric(nt)
    counts <- matrix(0L, B, nt)
    first <- previous <- NULL
    for (b in seq_len(B)) {
      rows <- sort(sample.int(n, ns))
      Fb <- F[rows, , drop = FALSE]
      vrows <- draw_vertices(ns, fit$n_vertices)
      tree <- core_tree(Fb, vrows, min(fit$n_neighbors, ns - 1L), fit$n_graph_neighbors, fit$dim, fit$algorithm)
      nearest <- nearest_vertex(F, Fb[vrows, , drop = FALSE], fit$algorithm)
      labels <- matrix(0L, n, nt)
      for (j in seq_len(nt)) {
        vertex_labels <- tree_cut(tree, taus[j])
        counts[b, j] <- max(vertex_labels)
        labels[, j] <- vertex_labels[nearest]
      }
      if (!is.null(previous)) {
        ari <- ari + vapply(seq_len(nt), function(j) adjusted_rand(previous[, j], labels[, j]), 0)
      } else {
        first <- labels
      }
      previous <- labels
    }
    ari <- ari + vapply(seq_len(nt), function(j) adjusted_rand(previous[, j], first[, j]), 0)
    list(ari = ari / B, counts = counts)
  }
  res <- withr::with_seed(stage, run())
  mode <- integer(nt)
  agreement <- numeric(nt)
  for (j in seq_len(nt)) {
    tab <- table(res$counts[, j])
    mode[j] <- as.integer(names(tab)[which.max(tab)])            # the smallest on ties
    agreement[j] <- max(tab) / B
  }
  table <- data.frame(threshold = taus,
                      n_clusters = vapply(taus, function(t) tree_n_clusters(fit$tree, t), 0L),
                      stability = res$ari, count_mode = mode, count_agreement = agreement)
  structure(list(table = table, n_replicates = B, fraction = fraction, noise_floor = fit$noise_floor,
                 threshold = fit$threshold, seed = seed,
                 at_threshold = table$stability[which.min(abs(taus - fit$threshold))]),
            class = "atdc_stability")
}

#' @rdname stability_path
#' @export
stable_thresholds <- function(x, min_stability = MIN_STABILITY) {
  t <- x$table
  keep <- t$threshold >= x$noise_floor & t$n_clusters >= 2L & t$stability >= min_stability
  out <- t[keep, , drop = FALSE]
  out <- out[order(out$threshold), , drop = FALSE]
  rownames(out) <- NULL
  out
}

#' @export
print.atdc_stability <- function(x, ...) {
  cat(sprintf("Stability path: %d replicates of %s of the rows; stability of the reported partition %s\n",
              x$n_replicates, fmt_value(x$fraction), fmt_value(x$at_threshold)))
  print(x$table, row.names = FALSE, digits = 3L)
  invisible(x)
}

#' @export
as.data.frame.atdc_stability <- function(x, ...) x$table

#' Agreement between two partitions
#'
#' Adjusted Rand index (Hubert and Arabie 1985), normalised mutual
#' information (arithmetic normalisation) and the contingency table of two
#' label vectors for the same rows.
#'
#' Agreement with another method is information, not the criterion of success
#' of a density tree: k-means separates groups that no density valley
#' separates, and cuts through regions of uniform density.
#'
#' @param x Label vector, or an object returned by [atdc()] (its reported
#'   partition, or the one selected by `threshold` or `n_clusters`).
#' @param reference Label vector of the same length (any type).
#' @param threshold,n_clusters Passed to [get_labels()] when `x` is a fit.
#' @return An object of class `"atdc_comparison"`: a list with `ari`, `nmi`
#'   and `contingency` (rows: `x`, columns: `reference`).
#' @examples
#' ex <- load_example(return_labels = TRUE)
#' fit <- atdc(ex$x, seed = 0)
#' compare_labels(fit, ex$labels)
#' @export
compare_labels <- function(x, reference, threshold = NULL, n_clusters = NULL) {
  labels <- if (inherits(x, "atdc")) get_labels(x, threshold, n_clusters) else x
  if (!is.null(dim(reference)) || length(reference) != length(labels)) {
    atdc_abort("bad_labels", n = length(labels), value = length(reference))
  }
  a <- label_codes(labels)
  b <- label_codes(reference)
  structure(list(ari = adjusted_rand(a, b), nmi = normalized_mutual_information(a, b),
                 contingency = table(cluster = labels, reference = reference)),
            class = "atdc_comparison")
}

#' @export
print.atdc_comparison <- function(x, ...) {
  cat(sprintf("adjusted Rand index %.3f, normalised mutual information %.3f\n", x$ari, x$nmi))
  print(x$contingency)
  invisible(x)
}
