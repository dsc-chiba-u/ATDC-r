# The ATDC estimator (specification, sections 1-12 and 15).

DIM_NOTE <- 5        # empirical guides of specification 12
DIM_WARNING <- 10

# Density of the vertices `rows` against all rows of F, graph and tree (no diagnostics).
core_tree <- function(F, rows, K, k_graph, dim, algorithm) {
  dist <- knn_other_rows(F, rows, K, algorithm)
  r <- dist[, K]
  zero <- r == 0
  if (all(zero)) atdc_abort("all_radii_zero", K = K)
  if (any(zero)) r[zero] <- min(r[!zero])
  merge_tree(log_density(r, K, nrow(F), dim), knn_graph_edges(F[rows, , drop = FALSE], k_graph, algorithm))
}

draw_vertices <- function(n, m) if (m >= n) seq_len(n) else sort(sample.int(n, m))

#' Density cluster tree from a uniform subsample
#'
#' Draws `n_vertices` rows uniformly, estimates the kNN log-density of each
#' against all rows, builds the merge tree of these values on the kNN graph
#' of the vertices and cuts it at a prominence threshold (the rule of
#' ToMATo). Every row gets the cluster of its nearest vertex. None of these
#' steps is new; the package puts them together with the diagnostics, in R
#' and in Python, from one specification
#' (`system.file("spec", "specification.md", package = "atdc")`).
#'
#' @section What the result is:
#' The tree describes the density of the data at the bandwidth set by
#' `n_neighbors`: which peaks exist, how prominent each is (the logarithm of
#' the ratio between the density at the peak and at the pass towards higher
#' density), and which peak it joins. A cluster is a peak whose prominence
#' reaches the threshold. A cluster is found only if clearly more than
#' `n_graph_neighbors` vertices fall into it (about `3 * n_graph_neighbors /
#' n_vertices` of the rows); smaller groups are absorbed by a neighbour.
#'
#' @section High dimension:
#' The estimated intrinsic dimension is always recorded. Above about 5 a note
#' is recorded and above about 10 a warning is signalled: the noise floor no
#' longer covers the peaks that come from sampling, and graph edges cross
#' valleys. These values are empirical guides, not tests, and a fit is never
#' refused because of them. `threshold = "reference"` calibrates the
#' threshold against samples of one Gaussian with the covariance of the data;
#' this is a calibration against that model, not a guarantee for unimodal
#' distributions in general. A principal component step (`pca`) helps when
#' the structure lies in a few directions of large variance; it is never
#' applied unless asked for.
#'
#' @param x Numeric matrix or data frame with one row per observation, at
#'   least 20 rows, without missing or infinite values.
#' @param n_neighbors Neighbours K of the density estimate. Default
#'   `min(100, max(10, floor(n / 20)))`.
#' @param n_vertices Number of vertices. Default `min(n, 4000)`.
#' @param n_graph_neighbors Neighbours of the vertex graph.
#' @param dim Dimension in the density formula: `"auto"` (the
#'   intrinsic-dimension estimate), `"ambient"` (the number of feature
#'   columns) or a positive number. It sets the unit of the prominences, not
#'   the shape of the tree.
#' @param threshold Prominence threshold of the reported partition:
#'   `"noise_floor"` (`3.5 * sqrt(2 * trigamma(K))`), `"reference"` (the
#'   larger of the noise floor and the largest prominence found in
#'   `n_reference` samples of one Gaussian with the covariance of the data),
#'   or a positive number.
#' @param n_clusters Report the partition with this many clusters instead of
#'   using a threshold.
#' @param pca Principal component step: `"none"` (default), `"parallel"`
#'   (parallel analysis), `"mle"` (evidence of probabilistic PCA, Minka 2000)
#'   or `"manual"` (`n_components`). See [pca_select()] for what the two
#'   automatic rules assume. If an automatic rule cannot select a number the
#'   function stops with an error of class `atdc_pca_selection_error`.
#' @param n_components Number of components; required with, and only allowed
#'   with, `pca = "manual"`.
#' @param standardize Divide every column by its standard deviation before
#'   anything else. Off by default: it is a modelling decision.
#' @param n_permutations Null draws of the parallel analysis.
#' @param n_reference Reference samples for `threshold = "reference"`.
#' @param vertices Explicit vertex rows; overrides `n_vertices` and the
#'   random draw. Passing the vertex rows of a Python fit (plus one)
#'   reproduces that fit.
#' @param seed Integer seed. With `NULL` one is drawn from the session
#'   generator (so `set.seed()` works as usual) and recorded.
#' @param algorithm Exact neighbour search: `"auto"`, `"kd_tree"` or
#'   `"brute"`; it does not change the result.
#' @return An object of class `"atdc"`: a list with
#' \describe{
#'   \item{labels}{cluster of every row, from 1, numbered by decreasing peak height}
#'   \item{n_clusters}{number of clusters}
#'   \item{threshold, threshold_method}{the threshold in use and how it was obtained}
#'   \item{noise_floor, reference}{the noise floor; the reference calibration or `NULL`}
#'   \item{peaks}{data frame, one row per density peak by decreasing prominence}
#'   \item{vertices}{data frame, one row per vertex}
#'   \item{tree}{the merge tree, see [merge_tree()]}
#'   \item{intrinsic_dim, dim}{estimated intrinsic dimension; value used in the density formula}
#'   \item{pca}{the principal component step (class `"atdc_pca"`) or `NULL`}
#'   \item{features}{the matrix in which distances were measured: the input itself, or the
#'     principal component scores}
#'   \item{diagnostics}{data frame of notes and warnings, apart from the results}
#'   \item{seed}{the seed in use}
#'   \item{n_samples, n_features_in, n_features}{rows, input columns, feature columns}
#'   \item{n_neighbors, n_vertices, n_graph_neighbors, vertex_indices, timings, arguments}{settings in use}
#' }
#' Methods: `print()`, `summary()`, `plot()`, `predict()`. See also
#' [get_labels()], [prominence_path()], [cut_table()], [reference_floor()],
#' [stability_path()], [plot_tree()], [report()].
#' @references Chazal, Guibas, Oudot, Skraba (2013) *Journal of the ACM*
#'   60(6). Jang, Jiang (2019) *ICML*. Levina, Bickel (2005) *NIPS* 17.
#' @examples
#' x <- load_example()                 # 3000 rows, 2 columns
#' fit <- atdc(x, seed = 0)
#' fit
#' fit$n_clusters
#' head(fit$peaks)
#' table(get_labels(fit, n_clusters = 2))
#' @export
atdc <- function(x, n_neighbors = NULL, n_vertices = NULL, n_graph_neighbors = 10L, dim = "auto",
                 threshold = "noise_floor", n_clusters = NULL, pca = "none", n_components = NULL,
                 standardize = FALSE, n_permutations = 20L, n_reference = 10L, vertices = NULL, seed = NULL,
                 algorithm = "auto") {
  t_start <- proc.time()[["elapsed"]]
  diag <- new_diagnostics()
  arguments <- list(n_neighbors = n_neighbors, n_vertices = n_vertices, n_graph_neighbors = n_graph_neighbors,
                    dim = dim, threshold = threshold, n_clusters = n_clusters, pca = pca,
                    n_components = n_components, standardize = standardize, n_permutations = n_permutations,
                    n_reference = n_reference, vertices = if (is.null(vertices)) NULL else "given", seed = seed,
                    algorithm = algorithm)
  x <- check_x(x)
  n <- nrow(x)
  d <- ncol(x)
  sizes <- check_sizes(n, n_neighbors, n_vertices, n_graph_neighbors)
  K <- sizes$K
  m <- sizes$m
  k_graph <- sizes$k_graph
  dim <- check_dim(dim)
  threshold <- check_threshold(threshold)
  k_wanted <- check_n_clusters(n_clusters)
  if (!is.null(k_wanted) && !identical(threshold, "noise_floor")) atdc_abort("threshold_and_n_clusters")
  check_pca_arguments(pca, n_components)
  if (!is.logical(standardize) || length(standardize) != 1L || is.na(standardize)) {
    atdc_abort("bad_standardize", value = describe(standardize))
  }
  n_permutations <- check_count("n_permutations", n_permutations)
  n_reference <- check_count("n_reference", n_reference)
  if (!is.character(algorithm) || length(algorithm) != 1L || !algorithm %in% c("auto", "kd_tree", "brute")) {
    atdc_abort("bad_argument", name = "algorithm", problem = 'must be "auto", "kd_tree" or "brute"')
  }
  seeds <- stage_seeds(seed)
  timings <- list()

  # preprocessing (section 4): nothing happens unless requested
  t0 <- proc.time()[["elapsed"]]
  pca_res <- NULL
  center <- NULL
  scale <- NULL
  varying <- !col_ranges_equal(x)
  if (!standardize && any(varying)) {
    sd <- col_sds(x[, varying, drop = FALSE])
    if (max(sd) / min(sd) > 100) diag_note(diag, "scale_ratio", value = max(sd) / min(sd))
  }
  if (pca == "none") {
    F <- x
    if (standardize) {
      cs <- center_scale(x, TRUE)
      center <- cs$mean
      scale <- cs$scale
      F <- center_matrix(x, center, scale)
    }
  } else {
    pca_res <- run_pca(x, pca, n_components, standardize, n_permutations, seeds$stages[2L])
    pca_res$seed <- seeds$seed
    if (pca_res$status != "ok") {
      atdc_abort("pca_selection_failed", method = pca, reason = pca_res$reason,
                 class = "atdc_pca_selection_error", data = list(result = pca_res))
    }
    if (pca == "mle" && pca_res$n_components == d - 1L) {
      diag_warn(diag, "pca_mle_boundary", q = pca_res$n_components, d = d)
    }
    F <- pca_res$scores
    pca_res$scores <- NULL                      # kept once, as the feature matrix of the fit
  }
  if (standardize && !all(varying)) diag_note(diag, "constant_columns", count = sum(!varying))
  p <- ncol(F)
  timings$preprocessing <- proc.time()[["elapsed"]] - t0

  # vertices (section 5)
  if (!is.null(vertices)) {
    rows <- check_vertices(vertices, n, k_graph)
    m <- length(rows)
  } else {
    rows <- withr::with_seed(seeds$stages[1L], draw_vertices(n, m))
  }

  # density (section 6)
  t0 <- proc.time()[["elapsed"]]
  dist <- knn_other_rows(F, rows, K, algorithm)
  radius <- dist[, K]
  d_hat <- intrinsic_dimension(dist)
  zero <- radius == 0
  if (all(zero)) atdc_abort("all_radii_zero", K = K)
  if (any(zero)) {
    radius[zero] <- min(radius[!zero])
    diag_warn(diag, "duplicates_capped", count = sum(zero), m = m, K = K)
  }
  if (identical(dim, "auto")) {
    D <- d_hat
    if (!is.finite(D) || D < 1) {
      diag_warn(diag, "dim_fallback", value = d_hat, p = p)
      D <- as.numeric(p)
    }
  } else {
    D <- if (identical(dim, "ambient")) as.numeric(p) else dim
  }
  density <- log_density(radius, K, n, D)
  timings$density <- proc.time()[["elapsed"]] - t0

  # graph and tree (sections 7 and 8)
  t0 <- proc.time()[["elapsed"]]
  tree <- merge_tree(density, knn_graph_edges(F[rows, , drop = FALSE], k_graph, algorithm))
  timings$tree <- proc.time()[["elapsed"]] - t0
  if (tree$n_roots > 1L) diag_note(diag, "graph_disconnected", count = tree$n_roots)
  if (is.finite(d_hat) && d_hat > DIM_WARNING) {
    diag_warn(diag, "intrinsic_dim_high", value = d_hat)
  } else if (is.finite(d_hat) && d_hat > DIM_NOTE) {
    diag_note(diag, "intrinsic_dim_moderate", value = d_hat)
  }

  t0 <- proc.time()[["elapsed"]]
  nearest <- nearest_vertex(F, F[rows, , drop = FALSE], algorithm)
  timings$labels <- proc.time()[["elapsed"]] - t0

  fit <- structure(list(
    labels = NULL, n_clusters = NULL, threshold = NULL, threshold_method = NULL,
    noise_floor = noise_floor(K), reference = NULL, peaks = NULL, vertices = NULL, tree = tree,
    intrinsic_dim = d_hat, dim = D, pca = pca_res, diagnostics = NULL, seed = seeds$seed,
    n_samples = n, n_features_in = d, n_features = p, n_neighbors = K, n_vertices = m,
    n_graph_neighbors = k_graph, vertex_indices = rows, timings = timings, arguments = arguments,
    algorithm = algorithm, features = F, nearest = nearest, center = center, scale = scale,
    radius = radius, density = density, stage_seeds = seeds$stages, call = match.call()
  ), class = "atdc")

  # threshold (section 10)
  if (!is.null(k_wanted)) {
    cut <- tree_threshold_for(tree, k_wanted)
    tau <- cut$threshold
    method <- "n_clusters"
    if (!is.null(cut$reason)) {
      diag_warn(diag, "n_clusters_unattainable", value = k_wanted, k = tree_n_clusters(tree, tau),
                reason = msg_text("reasons", cut$reason, peaks = tree$n_peaks))
    }
  } else if (identical(threshold, "noise_floor")) {
    tau <- fit$noise_floor
    method <- "noise_floor"
  } else if (identical(threshold, "reference")) {
    fit$reference <- reference_floor(fit, n_reference = n_reference)
    fit$timings$reference <- fit$reference$elapsed
    if (fit$reference$floor > fit$noise_floor) {
      diag_note(diag, "reference_above_noise", value = fit$reference$floor, noise = fit$noise_floor)
    }
    tau <- fit$reference$threshold
    method <- "reference"
  } else {
    tau <- threshold
    method <- "manual"
  }
  fit <- set_partition(fit, tau, method)
  fit$diagnostics <- diag$items
  fit$timings$total <- proc.time()[["elapsed"]] - t_start
  fit
}

set_partition <- function(fit, tau, method) {
  tree <- fit$tree
  fit$threshold <- as.numeric(tau)
  fit$threshold_method <- method
  vertex_labels <- tree_cut(tree, fit$threshold)
  fit$labels <- vertex_labels[fit$nearest]
  fit$n_clusters <- max(vertex_labels)
  fit$peaks <- tree_peaks_table(tree, fit$threshold, fit$vertex_indices, fit$nearest)
  fit$vertices <- data.frame(vertex = seq_len(fit$n_vertices), row = fit$vertex_indices, radius = fit$radius,
                             density = fit$density, basin = tree$position[tree$basin], cluster = vertex_labels)
  fit
}

check_fit <- function(fit) {
  if (!inherits(fit, "atdc")) atdc_abort("not_fitted")
  invisible(fit)
}

#' Reference calibration of the prominence threshold
#'
#' Fits `n_reference` samples of a single Gaussian with the number of rows
#' and the covariance of the feature matrix, using the settings of `fit`, and
#' returns the largest finite prominence found among them together with the
#' threshold `max(noise floor, reference floor)`. `atdc(threshold =
#' "reference")` does this inside the fit.
#'
#' From about ten dimensions the peaks that arise from sampling alone have
#' prominences above the noise floor; the reference floor measures how large
#' they are for one Gaussian of the same size and covariance. It is a
#' calibration against that one model: not a test with a stated level, and
#' not a guarantee for unimodal distributions that are not Gaussian. It does
#' not improve resolution; it removes clusters that a population without
#' structure also produces, including true ones whose prominence has sunk to
#' that level. The cost is `n_reference` additional fits.
#'
#' @param fit An object returned by [atdc()].
#' @param n_reference Number of reference samples. Default: the value used
#'   in the fit.
#' @param seed Integer seed. Default: the stream derived from the seed of
#'   the fit.
#' @param samples Optional list of matrices: explicit reference samples (for
#'   tests of agreement between implementations); each is fitted as it is.
#' @return An object of class `"atdc_reference"`: a list with `floor`,
#'   `threshold`, `noise_floor`, `values` (one per sample), `n_reference`,
#'   `seed`, `elapsed` (seconds), `eigenvalues` (the variances of the
#'   reference) and `model`. To use it with an existing fit:
#'   `fit$reference <- reference_floor(fit)` and then
#'   `get_labels(fit, threshold = "reference")`.
#' @references Tibshirani, Walther, Hastie (2001) *JRSS B* 63(2), for the
#'   idea of calibrating against a reference distribution.
#' @examples
#' x <- load_example("noisy")
#' fit <- atdc(x, pca = "mle", seed = 0)
#' ref <- reference_floor(fit, n_reference = 3)
#' ref$floor
#' ref$threshold
#' @export
reference_floor <- function(fit, n_reference = NULL, seed = NULL, samples = NULL) {
  check_fit(fit)
  B <- check_count("n_reference", if (is.null(n_reference)) fit$arguments$n_reference else n_reference)
  t0 <- proc.time()[["elapsed"]]
  if (is.null(seed)) {
    stage <- fit$stage_seeds[3L]
    seed <- fit$seed
  } else {
    s <- stage_seeds(seed)
    stage <- s$stages[3L]
    seed <- s$seed
  }
  n <- fit$n_samples
  m <- fit$n_vertices
  K <- fit$n_neighbors
  gamma <- if (!is.null(fit$pca)) {
    fit$pca$eigenvalues[seq_len(fit$pca$n_components)]
  } else {
    cov_eigenvalues(sweep(fit$features, 2L, colMeans(fit$features)))
  }
  gamma <- if (length(gamma) && gamma[1L] > 0) gamma[gamma > RANK_TOLERANCE * gamma[1L]] else numeric(0)
  if (!is.null(samples)) {
    samples <- lapply(samples, check_x, min_rows = fit$n_graph_neighbors + 2L)
    B <- length(samples)
  }
  run <- function() {
    vapply(seq_len(B), function(b) {
      G <- if (!is.null(samples)) samples[[b]] else
        matrix(stats::rnorm(n * length(gamma)), n) * rep(sqrt(gamma), each = n)
      rows <- draw_vertices(nrow(G), m)
      tree <- core_tree(G, rows, min(K, nrow(G) - 1L), fit$n_graph_neighbors, fit$dim, fit$algorithm)
      finite <- tree$prominence[is.finite(tree$prominence)]
      if (length(finite)) max(finite) else 0
    }, 0)
  }
  values <- withr::with_seed(stage, run())
  floor <- if (length(values)) max(values) else 0
  structure(list(floor = floor, threshold = max(fit$noise_floor, floor), noise_floor = fit$noise_floor,
                 values = values, n_reference = B, seed = seed, elapsed = proc.time()[["elapsed"]] - t0,
                 eigenvalues = gamma, model = msg_text("texts", "reference_model")),
            class = "atdc_reference")
}

#' @export
print.atdc_reference <- function(x, ...) {
  cat(sprintf("Reference floor %s (%d samples of a %s, seed %d, %.1f s); noise floor %s; threshold %s\n",
              fmt_value(x$floor), x$n_reference, x$model, x$seed, x$elapsed, fmt_value(x$noise_floor),
              fmt_value(x$threshold)))
  invisible(x)
}

# Numeric threshold for the arguments of get_labels() and the plots.
resolve_threshold <- function(fit, threshold = NULL, n_clusters = NULL) {
  check_fit(fit)
  if (!is.null(threshold) && !is.null(n_clusters)) atdc_abort("threshold_and_n_clusters")
  if (!is.null(n_clusters)) return(tree_threshold_for(fit$tree, check_n_clusters(n_clusters))$threshold)
  if (is.null(threshold)) return(fit$threshold)
  threshold <- check_threshold(threshold)
  if (identical(threshold, "noise_floor")) return(fit$noise_floor)
  if (identical(threshold, "reference")) {
    if (is.null(fit$reference)) atdc_abort("reference_missing")
    return(fit$reference$threshold)
  }
  threshold
}

#' Partitions and tables of a fitted tree
#'
#' `get_labels()` returns the cluster of every row at another threshold or
#' for another number of clusters; the tree is not estimated again.
#' `prominence_path()` gives the number of clusters for a threshold equal to
#' each finite prominence. `cut_table()` shows which clusters are united when
#' the partition is made coarser: one row per cluster of the finest requested
#' cut, with its size and its cluster number in every coarser cut (the
#' partitions are nested).
#'
#' @param fit An object returned by [atdc()].
#' @param threshold A positive number, `"noise_floor"` or `"reference"`
#'   (the latter needs `fit$reference`). Default: the threshold of the fit.
#' @param n_clusters For `get_labels()`: a number of clusters. For
#'   `cut_table()`: a vector of numbers of clusters; default: from the
#'   reported number down to the number of graph components, at most ten
#'   values.
#' @return `get_labels()`: integer vector, clusters from 1 numbered by
#'   decreasing peak height. `prominence_path()`: data frame with `threshold`
#'   and `n_clusters`. `cut_table()`: data frame with `cluster`, `size_rows`
#'   and one column `n_clusters_<k>` per coarser cut.
#' @examples
#' fit <- atdc(load_example(), seed = 0)
#' table(get_labels(fit))
#' table(get_labels(fit, n_clusters = 2))
#' tail(prominence_path(fit))
#' cut_table(fit)
#' @export
get_labels <- function(fit, threshold = NULL, n_clusters = NULL) {
  tau <- resolve_threshold(fit, threshold, n_clusters)
  tree_cut(fit$tree, tau)[fit$nearest]
}

#' @rdname get_labels
#' @export
prominence_path <- function(fit) {
  check_fit(fit)
  tree_path_table(fit$tree)
}

#' @rdname get_labels
#' @export
cut_table <- function(fit, n_clusters = NULL) {
  check_fit(fit)
  tree <- fit$tree
  ks <- if (is.null(n_clusters)) {
    seq.int(fit$n_clusters, max(tree$n_roots, fit$n_clusters - 9L), by = -1L)
  } else {
    sort(unique(vapply(n_clusters, check_n_clusters, 0L)), decreasing = TRUE)
  }
  cuts <- list()
  for (k in ks) {
    lab <- tree_cut(tree, tree_threshold_for(tree, k)$threshold)
    key <- as.character(max(lab))
    if (is.null(cuts[[key]])) cuts[[key]] <- lab
  }
  counts <- sort(as.integer(names(cuts)), decreasing = TRUE)
  fine <- cuts[[as.character(counts[1L])]]
  first <- match(seq_len(counts[1L]), fine)
  out <- data.frame(cluster = seq_len(counts[1L]),
                    size_rows = tabulate(fine[fit$nearest], nbins = counts[1L]))
  for (k in counts[-1L]) out[[paste0("n_clusters_", k)]] <- cuts[[as.character(k)]][first]
  out
}

#' @export
print.atdc <- function(x, ...) {
  cat(sprintf("ATDC fit: %d rows, %d feature column(s); %d cluster(s) at threshold %s (%s)\n",
              x$n_samples, x$n_features, x$n_clusters, fmt_value(x$threshold), x$threshold_method))
  cat(sprintf("  intrinsic dimension %s; %d density peaks; %d vertices; seed %d\n",
              fmt_value(x$intrinsic_dim), x$tree$n_peaks, x$n_vertices, x$seed))
  if (nrow(x$diagnostics)) {
    cat(sprintf("  %d note(s)/warning(s): %s (see summary())\n", nrow(x$diagnostics),
                paste(x$diagnostics$code, collapse = ", ")))
  }
  invisible(x)
}

#' Cluster of new rows
#'
#' Applies the stored preprocessing and gives every new row the cluster of
#' its nearest vertex. This is an assignment; the tree is not estimated
#' again.
#'
#' @param object An object returned by [atdc()].
#' @param newdata Numeric matrix or data frame with the columns of the data
#'   the model was fitted to.
#' @param ... Not used.
#' @return Integer vector of clusters.
#' @examples
#' x <- load_example()
#' fit <- atdc(x, seed = 0)
#' predict(fit, rbind(c(0, 0), c(7.8, 4.3)))
#' @export
predict.atdc <- function(object, newdata, ...) {
  check_fit(object)
  newdata <- check_x(newdata, min_rows = 1L)
  if (ncol(newdata) != object$n_features_in) {
    atdc_abort("bad_new_data", d = object$n_features_in, value = ncol(newdata))
  }
  if (!is.null(object$pca)) {
    newdata <- stats::predict(object$pca, newdata)
  } else if (!is.null(object$center)) {
    newdata <- center_matrix(newdata, object$center, object$scale)
  }
  V <- object$features[object$vertex_indices, , drop = FALSE]
  object$vertices$cluster[nearest_vertex(newdata, V, object$algorithm)]
}
