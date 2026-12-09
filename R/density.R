# kNN log-density, intrinsic dimension, default rules (specification,
# sections 3, 6 and 10.1).

#' Default rules and the noise floor
#'
#' `default_n_neighbors()` and `default_n_vertices()` are the defaults of
#' [atdc()] for a table with `n` rows: `min(100, max(10, floor(n / 20)))`
#' neighbours for the density and `min(n, 4000)` vertices. `noise_floor()` is
#' the default prominence threshold `3.5 * sqrt(2 * trigamma(K))`: 3.5
#' standard errors of the difference of two independent kNN log-density
#' estimates. It is a rule of thumb, not a test.
#'
#' @param n Number of rows.
#' @param n_neighbors Number of neighbours K of the density estimate.
#' @return A single number.
#' @examples
#' default_n_neighbors(3000)
#' default_n_vertices(1e6)
#' noise_floor(100)
#' @export
default_n_neighbors <- function(n) as.integer(min(100, max(10, n %/% 20)))

#' @rdname default_n_neighbors
#' @export
default_n_vertices <- function(n) as.integer(min(n, 4000))

#' @rdname default_n_neighbors
#' @export
noise_floor <- function(n_neighbors) 3.5 * sqrt(2 * trigamma(n_neighbors))

# f = digamma(K) - log(n - 1) - log V_D - D log r_K, V_D the volume of the unit D-ball.
log_density <- function(radius, n_neighbors, n, dim) {
  log_unit_ball <- 0.5 * dim * log(pi) - lgamma(0.5 * dim + 1)
  digamma(n_neighbors) - log(n - 1) - log_unit_ball - dim * log(radius)
}

#' Intrinsic dimension from nearest-neighbour distances
#'
#' Maximum-likelihood estimate of Levina and Bickel (2005) with the averaging
#' of MacKay and Ghahramani (2005). [atdc()] computes it for every fit from
#' the distances that the density step needs anyway.
#'
#' Terms with a zero distance are skipped; points whose sum is zero or not
#' finite are left out of the mean. The estimate describes the data near the
#' points at the scale of the K-neighbour ball. It is not the number of
#' columns.
#'
#' @param dist Matrix with one row per point: sorted distances to the K
#'   nearest other rows.
#' @return A single number (`NaN` if no point can be used).
#' @examples
#' x <- matrix(runif(4000), ncol = 2)
#' d <- as.matrix(dist(x))
#' nearest <- t(apply(d[1:200, ], 1, function(v) sort(v)[2:21]))
#' intrinsic_dimension(nearest)   # close to 2
#' @export
intrinsic_dimension <- function(dist) {
  dist <- as.matrix(dist)
  K <- ncol(dist)
  lr <- suppressWarnings(log(dist[, K] / dist[, -K, drop = FALSE]))
  ok <- is.finite(lr)
  lr[!ok] <- 0
  s <- rowSums(lr) / pmax(rowSums(ok), 1)
  s <- s[is.finite(s) & s > 0]
  if (length(s)) 1 / mean(s) else NaN
}
