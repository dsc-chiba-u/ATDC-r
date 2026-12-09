# Checks of the input and of the arguments (specification, sections 2 and 3).

PCA_MODES <- c("none", "parallel", "mle", "manual")
MIN_ROWS <- 20L

is_whole <- function(v) {
  is.numeric(v) && length(v) == 1L && !is.na(v) && is.finite(v) && v == round(v)
}

is_number <- function(v) is.numeric(v) && length(v) == 1L && !is.na(v)

describe <- function(v) {
  if (is.null(v)) return("NULL")
  if (is.character(v) || is.numeric(v) || is.logical(v)) return(paste(utils::head(v, 5L), collapse = ", "))
  class(v)[1L]
}

check_x <- function(x, min_rows = MIN_ROWS) {
  if (is.data.frame(x)) {
    bad <- names(x)[!vapply(x, is.numeric, NA)]
    if (length(bad)) {
      atdc_abort("not_numeric", what = paste("non-numeric column(s)", paste(utils::head(bad, 5L), collapse = ", ")))
    }
    x <- as.matrix(x)
  }
  if (inherits(x, "Matrix")) atdc_abort("not_matrix", what = "a sparse matrix (convert it to a dense array first)")
  if (!is.numeric(x)) atdc_abort("not_numeric", what = paste("values of type", typeof(x)))
  dims <- dim(x)
  if (length(dims) != 2L) {
    atdc_abort("not_matrix", what = sprintf("an array with %d dimension(s)", max(length(dims), 1L)))
  }
  if (dims[2L] < 1L) atdc_abort("not_matrix", what = "an array without columns")
  x <- unname(x)
  storage.mode(x) <- "double"
  bad <- sum(!is.finite(x))
  if (bad > 0) atdc_abort("non_finite", count = as.integer(bad))
  if (dims[1L] < min_rows) atdc_abort("too_few_rows", n = dims[1L])
  x
}

check_count <- function(name, value) {
  if (!is_whole(value) || value < 1) atdc_abort("bad_count", name = name, value = describe(value))
  as.integer(value)
}

check_pca_arguments <- function(pca, n_components, standalone = FALSE) {
  modes <- if (standalone) PCA_MODES[-1L] else PCA_MODES
  if (!is.character(pca) || length(pca) != 1L || !pca %in% modes) atdc_abort("bad_pca", value = describe(pca))
  if (pca == "manual" && is.null(n_components)) atdc_abort("n_components_required")
  if (pca != "manual" && !is.null(n_components)) atdc_abort("n_components_not_allowed", value = pca)
  invisible(TRUE)
}

# Returns the mode name or the number.
check_threshold <- function(threshold, allow_reference = TRUE) {
  if (is.character(threshold)) {
    ok <- length(threshold) == 1L && threshold %in% c("noise_floor", "reference") &&
      (allow_reference || threshold != "reference")
    if (!ok) atdc_abort("bad_threshold", value = describe(threshold))
    return(threshold)
  }
  if (!is_number(threshold) || !is.finite(threshold) || threshold <= 0) {
    atdc_abort("bad_threshold", value = describe(threshold))
  }
  as.numeric(threshold)
}

check_dim <- function(dim) {
  if (is.character(dim)) {
    if (length(dim) != 1L || !dim %in% c("auto", "ambient")) atdc_abort("bad_dim", value = describe(dim))
    return(dim)
  }
  if (!is_number(dim) || !is.finite(dim) || dim <= 0) atdc_abort("bad_dim", value = describe(dim))
  as.numeric(dim)
}

check_n_clusters <- function(n_clusters) {
  if (is.null(n_clusters)) return(NULL)
  if (!is_whole(n_clusters) || n_clusters < 1) atdc_abort("bad_n_clusters", value = describe(n_clusters))
  as.integer(n_clusters)
}

# Resolved K, m and k_graph for n rows.
check_sizes <- function(n, n_neighbors, n_vertices, n_graph_neighbors) {
  if (!is_whole(n_graph_neighbors) || n_graph_neighbors < 1) {
    atdc_abort("bad_n_graph_neighbors", value = describe(n_graph_neighbors))
  }
  k_graph <- as.integer(n_graph_neighbors)
  if (is.null(n_neighbors)) {
    K <- default_n_neighbors(n)
  } else if (!is_whole(n_neighbors) || n_neighbors < 2 || n_neighbors > n - 1L) {
    atdc_abort("bad_n_neighbors", max = n - 1L, value = describe(n_neighbors))
  } else {
    K <- as.integer(n_neighbors)
  }
  need <- min(k_graph + 2L, n)
  if (is.null(n_vertices)) {
    m <- default_n_vertices(n)
  } else if (!is_whole(n_vertices) || n_vertices < need) {
    atdc_abort("bad_n_vertices", min = need, value = describe(n_vertices))
  } else {
    m <- as.integer(min(n_vertices, n))
  }
  list(K = K, m = m, k_graph = k_graph)
}

check_vertices <- function(vertices, n, k_graph) {
  need <- min(k_graph + 2L, n)
  whole <- is.numeric(vertices) && is.null(dim(vertices)) && !anyNA(vertices) && all(vertices == round(vertices))
  if (!whole) atdc_abort("bad_vertices", min = need, problem = "they must be a vector of integers")
  if (length(vertices) < need) atdc_abort("bad_vertices", min = need, problem = paste("got", length(vertices)))
  if (min(vertices) < 1 || max(vertices) > n) {
    atdc_abort("bad_vertices", min = need, problem = "some are outside the rows of X")
  }
  out <- sort(unique(as.integer(vertices)))
  if (length(out) != length(vertices)) atdc_abort("bad_vertices", min = need, problem = "some are repeated")
  out
}

# The recorded seed and the four stage seeds (vertices, parallel analysis,
# reference, stability). With seed = NULL one integer is drawn from the
# session generator, so that set.seed() works as usual.
stage_seeds <- function(seed) {
  if (is.null(seed)) {
    seed <- sample.int(.Machine$integer.max, 1L)
  } else if (!is_whole(seed) || seed < 0 || seed > .Machine$integer.max) {
    atdc_abort("bad_seed", value = describe(seed))
  }
  seed <- as.integer(seed)
  list(seed = seed, stages = withr::with_seed(seed, sample.int(.Machine$integer.max, 4L)))
}
