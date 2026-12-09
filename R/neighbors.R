# Exact nearest-neighbour searches (specification, sections 6.1, 7 and 9.1).
# Two exact back-ends: a k-d tree (RANN) for few columns and blocked matrix
# products otherwise; both return the same neighbours up to ties. Approximate
# search is not offered: only m queries are made, so an index on all n rows
# costs more than the exact queries it would replace.
#
# The matrix search for the densities (brute_knn_rows) reads the rows of the
# table once, in blocks, and looks only at candidates below a query's current
# k-th best distance. Taking the queries in blocks instead reads the whole
# table once per block of queries, and its time grows faster than the number
# of rows; that form (brute_knn) is kept for the small vertex graph, where
# the neighbours themselves are needed.

BLOCK <- 8e6             # work arrays of the matrix search stay below this many elements

# Which exact search is the faster one (measured; the result is the same).
# step = "density": a few thousand queries among all n rows; the k-d tree (RANN)
# wins up to 8 columns, and up to 12 for large tables, where the matrix search
# grows with n and the tree hardly does. step = "assign": every row against the
# vertices (and the vertex graph); a k-d tree on the vertices wins up to 10 columns.
use_tree <- function(p, algorithm, n = 0, step = "density") {
  if (algorithm != "auto") return(algorithm == "kd_tree")
  if (step == "density") return(p <= 8L || (p <= 12L && n >= 1e5))
  p <= 10L
}

# Drop the query's own row from a (k + 1)-neighbour result. If it is not
# among the k + 1 (more than k exact duplicates precede it) the last entry
# is dropped: all kept distances are then 0.
drop_self <- function(idx, values, own) {
  m <- nrow(idx)
  k1 <- ncol(idx)
  hit <- idx == own
  hit[rowSums(hit) == 0L, k1] <- TRUE
  first <- max.col(hit, ties.method = "first")
  keep <- matrix(TRUE, m, k1)
  keep[cbind(seq_len(m), first)] <- FALSE
  matrix(t(values)[t(keep)], nrow = m, byrow = TRUE)
}

# For every query (row `own[i]` of X): the k nearest other rows of X, nearest
# first (ties: the smaller row). Candidates are chosen by the expanded squared
# distance and ordered by the distance from coordinate differences. The
# queries are taken in blocks, each against all rows of X.
brute_knn <- function(Q, X, k, own = NULL, with_index = FALSE) {
  n <- nrow(X)
  m <- nrow(Q)
  Xa <- cbind(X, rowSums(X^2))
  step <- max(1L, as.integer(BLOCK %/% n))
  dist <- matrix(0, m, k)
  index <- if (with_index) matrix(0L, m, k) else NULL
  for (s in seq(1L, m, by = step)) {
    cols <- s:min(m, s + step - 1L)
    q <- Q[cols, , drop = FALSE]
    d2 <- tcrossprod(Xa, cbind(-2 * q, 1))             # n x block: |x|^2 - 2 x.q
    if (!is.null(own)) d2[cbind(own[cols], seq_along(cols))] <- Inf
    for (j in seq_along(cols)) {
      v <- d2[, j]
      nb <- if (k < n) which(v <= sort.int(v, partial = k)[k]) else which(is.finite(v))
      d <- sqrt(rowSums((X[nb, , drop = FALSE] - rep(q[j, ], each = length(nb)))^2))
      o <- order(d, nb)[seq_len(k)]
      dist[cols[j], ] <- d[o]
      if (with_index) index[cols[j], ] <- nb[o]
    }
  }
  list(dist = dist, index = index)
}

# Sorted distances from every query (row `own[i]` of X) to its k nearest
# other rows of X; k < nrow(X). The rows of X are taken in blocks. Entries
# below the query's current k-th best value of |x|^2 - 2 x.q are collected,
# and when about m * k of them are waiting they are merged into the k kept
# per query (ties: the smaller row). The blocks start small and double, so
# that the bound is tight before whole blocks are compared with it. The
# distances are computed from coordinate differences at the end.
brute_knn_rows <- function(Q, X, k, own, block = BLOCK) {
  n <- nrow(X)
  m <- nrow(Q)
  Qa <- cbind(-2 * Q, 1)
  full <- max(k, as.integer(block %/% m))
  query <- rep(seq_len(m), each = k)
  best_v <- rep(Inf, m * k)
  best_i <- integer(m * k)
  kth <- seq.int(k, m * k, by = k)
  bound <- rep(Inf, m)
  wait_q <- wait_i <- wait_v <- list()
  waiting <- 0
  s <- 0L
  size <- k
  while (s < n) {
    r <- (s + 1L):min(n, s + size)
    Xb <- X[r, , drop = FALSE]
    d2 <- tcrossprod(Qa, cbind(Xb, rowSums(Xb^2)))            # m x block
    inside <- which(own > s & own <= s + length(r))
    if (length(inside)) d2[cbind(inside, own[inside] - s)] <- Inf
    w <- which(d2 < bound)                                    # the bound of a query runs along its row of d2
    if (length(w)) {
      j <- length(wait_q) + 1L
      wait_q[[j]] <- (w - 1L) %% m + 1L
      wait_i[[j]] <- (w - 1L) %/% m + 1L + s
      wait_v[[j]] <- d2[w]
      waiting <- waiting + length(w)
    }
    s <- s + length(r)
    size <- min(full, s)
    if (waiting > 0 && (waiting >= m * k || s >= n)) {
      q_all <- c(query, unlist(wait_q))
      v_all <- c(best_v, unlist(wait_v))
      i_all <- c(best_i, unlist(wait_i))
      o <- order(q_all, v_all, i_all)
      first <- which(!duplicated(q_all[o]))
      keep <- o[rep(first, each = k) + 0:(k - 1L)]
      best_v <- v_all[keep]
      best_i <- i_all[keep]
      bound <- best_v[kth]
      wait_q <- wait_i <- wait_v <- list()
      waiting <- 0
    }
  }
  dist <- numeric(m * k)
  step <- max(1L, as.integer(block %/% (k * ncol(X))))
  for (a in seq(1L, m, by = step)) {
    b <- min(m, a + step - 1L)
    e <- ((a - 1L) * k + 1L):(b * k)
    dist[e] <- sqrt(rowSums((X[best_i[e], , drop = FALSE] - Q[query[e], , drop = FALSE])^2))
  }
  matrix(dist[order(query, dist)], m, k, byrow = TRUE)
}

# Sorted distances from the rows `rows` of F to their k nearest OTHER rows.
knn_other_rows <- function(F, rows, k, algorithm = "auto") {
  Q <- F[rows, , drop = FALSE]
  if (use_tree(ncol(F), algorithm, nrow(F), "density")) {
    nn <- RANN::nn2(F, Q, k = k + 1L)
    return(drop_self(nn$nn.idx, nn$nn.dists, rows))
  }
  brute_knn_rows(Q, F, k, rows)
}

# Undirected edges {u, v}: v among the k nearest other vertices of u, or u among those of v.
knn_graph_edges <- function(V, k, algorithm = "auto") {
  m <- nrow(V)
  k <- min(as.integer(k), m - 1L)
  if (use_tree(ncol(V), algorithm, m, "assign")) {
    nn <- RANN::nn2(V, V, k = k + 1L)
    ind <- drop_self(nn$nn.idx, nn$nn.idx, seq_len(m))
  } else {
    ind <- brute_knn(V, V, k, own = seq_len(m), with_index = TRUE)$index
  }
  src <- rep(seq_len(m), k)
  dst <- as.vector(ind)
  unique_edges(src, dst, m)
}

# Undirected edge list without loops and repetitions, sorted by (smaller, larger).
unique_edges <- function(src, dst, m) {
  a <- pmin(src, dst)
  b <- pmax(src, dst)
  keep <- a != b
  key <- sort(unique((a[keep] - 1) * m + (b[keep] - 1)))    # exact in doubles for m < 9e7
  cbind(as.integer(key %/% m) + 1L, as.integer(key %% m) + 1L)
}

# Index of the nearest row of V for every row of F.
nearest_vertex <- function(F, V, algorithm = "auto") {
  if (use_tree(ncol(V), algorithm, nrow(F), "assign")) return(as.integer(RANN::nn2(V, F, k = 1L)$nn.idx[, 1L]))
  n <- nrow(F)
  Va <- cbind(V, -0.5 * rowSums(V^2))
  step <- max(1L, as.integer(BLOCK %/% nrow(V)))
  out <- integer(n)
  for (s in seq(1L, n, by = step)) {
    r <- s:min(n, s + step - 1L)
    out[r] <- max.col(tcrossprod(cbind(F[r, , drop = FALSE], 1), Va), ties.method = "first")
  }
  out
}
