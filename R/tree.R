# Merge tree of vertex values on a graph (specification, sections 8, 9, 11).
# The tree is the 0-dimensional superlevel persistence of the values on the
# graph and the partition rule is that of ToMATo (Chazal et al. 2013);
# nothing here is new. The file fixes the orders and the tie rules so that
# two implementations give the same tree.

uf_find <- function(parent, x) {
  root <- x
  while (parent[root] != root) root <- parent[root]
  root
}

#' Merge tree of values on a graph
#'
#' Builds the merge tree (0-dimensional superlevel persistence) of one value
#' per vertex on an undirected graph, as [atdc()] does for the log-density of
#' its vertices, and cuts it at a prominence threshold with the rule of
#' ToMATo. These are the low-level entry points of the package; with the same
#' values and edges the R and the Python implementation return the same
#' tree.
#'
#' Vertices are ordered by decreasing value, ties by index. A *peak* is a
#' vertex without a higher neighbour. A peak dies when its component meets a
#' component with a higher peak; the level of that event is its *saddle*, the
#' surviving peak its *parent*, and height minus saddle its *prominence*.
#' The highest peak of every connected component (a *root*) never dies.
#'
#' @param values Numeric vector, one finite value per vertex.
#' @param edges Two-column matrix of vertex indices (from 1). Direction,
#'   repetitions and loops are ignored.
#' @param tree An object returned by `merge_tree()`.
#' @param threshold Positive prominence threshold.
#' @return `merge_tree()` returns an object of class `"atdc_tree"`, a list
#'   with `values`, `edges`, `rank` (position of every vertex in the order
#'   "higher first"), `basin` (the peak reached from every vertex by steepest
#'   ascent), and per peak, in the order of the peaks table (roots first, then
#'   by decreasing prominence): `peak_vertex`, `height`, `saddle`,
#'   `prominence`, `parent` (`NA` for roots), `saddle_edge`; and `n_roots`,
#'   `n_peaks`, `n_vertices`.
#'
#'   `cut_tree()` returns the cluster of every vertex: integers from 1,
#'   numbered by decreasing height of the cluster's peak.
#' @references Chazal, Guibas, Oudot, Skraba (2013). Persistence-based
#'   clustering in Riemannian manifolds. *Journal of the ACM* 60(6).
#' @examples
#' # a path with two peaks: vertex 6 (height 4) and vertex 2 (height 3)
#' tree <- merge_tree(c(1, 3, 2, 0.5, 2.5, 4, 1.5), cbind(1:6, 2:7))
#' tree$peak_vertex
#' tree$prominence
#' cut_tree(tree, 1)     # two clusters
#' cut_tree(tree, 3)     # one cluster
#' @export
merge_tree <- function(values, edges) {
  f <- as.numeric(values)
  m <- length(f)
  if (m == 0L || !is.null(dim(values)) && length(dim(values)) > 1L) {
    atdc_abort("bad_tree_input", problem = "values must be a non-empty vector")
  }
  if (!all(is.finite(f))) atdc_abort("bad_tree_input", problem = "values must be finite")
  if (length(edges) == 0L) {
    e <- matrix(0L, 0L, 2L)
  } else {
    if (length(dim(edges)) != 2L || ncol(edges) != 2L) {
      atdc_abort("bad_tree_input", problem = "edges must have two columns")
    }
    e <- as.matrix(edges)
    if (!is.numeric(e) || anyNA(e) || any(e != round(e)) || min(e) < 1 || max(e) > m) {
      atdc_abort("bad_tree_input", problem = "edges refer to vertices that do not exist")
    }
    e <- unique_edges(e[, 1L], e[, 2L], m)
  }
  ord <- order(-f, seq_len(m))                       # highest first, ties by index
  rank <- integer(m)
  rank[ord] <- seq_len(m)

  # steepest ascent: every vertex points to its highest higher neighbour
  up <- seq_len(m)
  if (nrow(e)) {
    src <- c(e[, 1L], e[, 2L])
    dst <- c(e[, 2L], e[, 1L])
    higher <- rank[dst] < rank[src]
    src <- src[higher]
    dst <- dst[higher]
    o <- order(src, rank[dst])
    src <- src[o]
    dst <- dst[o]
    first <- !duplicated(src)
    up[src[first]] <- dst[first]
  }
  basin <- up
  repeat {
    nxt <- basin[basin]
    if (identical(nxt, basin)) break
    basin <- nxt
  }
  peaks <- which(up == seq_len(m))

  # Kruskal over the edges that join two basins, in the edge order of 8.1.
  # Sorting by (rank of the lower endpoint, rank of the higher endpoint) is
  # that order: the weight of an edge is the value of its lower endpoint.
  dying <- integer(0)
  surviving <- integer(0)
  level <- numeric(0)
  edge_u <- integer(0)
  edge_v <- integer(0)
  if (nrow(e)) {
    r0 <- rank[e[, 1L]]
    r1 <- rank[e[, 2L]]
    lo <- pmax(r0, r1)
    hi <- pmin(r0, r1)
    crossing <- which(basin[e[, 1L]] != basin[e[, 2L]])
    o <- crossing[order(lo[crossing], hi[crossing])]
    ba <- basin[e[o, 1L]]
    bb <- basin[e[o, 2L]]
    pair <- (pmin(ba, bb) - 1) * m + pmax(ba, bb)
    o <- o[!duplicated(pair)]                         # best edge of every pair of basins
    ne <- length(o)
    dying <- integer(ne)
    surviving <- integer(ne)
    level <- numeric(ne)
    edge_u <- integer(ne)
    edge_v <- integer(ne)
    comp <- seq_len(m)                                # union-find over peaks; root = highest peak
    eu <- e[o, 1L]
    ev <- e[o, 2L]
    w <- f[ord[lo[o]]]
    k <- 0L
    for (i in seq_len(ne)) {
      pa <- basin[eu[i]]
      while (comp[pa] != pa) pa <- comp[pa]
      pb <- basin[ev[i]]
      while (comp[pb] != pb) pb <- comp[pb]
      if (pa == pb) next
      if (rank[pa] > rank[pb]) {
        tmp <- pa
        pa <- pb
        pb <- tmp
      }
      comp[pb] <- pa
      k <- k + 1L
      dying[k] <- pb
      surviving[k] <- pa
      level[k] <- w[i]
      edge_u[k] <- eu[i]
      edge_v[k] <- ev[i]
    }
    s <- seq_len(k)
    dying <- dying[s]
    surviving <- surviving[s]
    level <- level[s]
    edge_u <- edge_u[s]
    edge_v <- edge_v[s]
  }
  roots <- setdiff(peaks, dying)
  roots <- roots[order(rank[roots])]
  prom <- f[dying] - level
  o <- order(-prom, rank[dying])                      # decreasing prominence, ties by height order
  peak_vertex <- c(roots, dying[o])
  position <- integer(m)
  position[peak_vertex] <- seq_along(peak_vertex)
  inverse <- integer(length(o))
  inverse[o] <- seq_along(o)
  height <- f[peak_vertex]
  saddle <- c(rep(-Inf, length(roots)), level[o])
  structure(list(
    values = f, edges = e, rank = rank, basin = basin,
    peak_vertex = peak_vertex, height = height, saddle = saddle, prominence = height - saddle,
    parent = c(rep(NA_integer_, length(roots)), position[surviving[o]]),
    saddle_edge = rbind(matrix(NA_integer_, length(roots), 2L), cbind(edge_u[o], edge_v[o], deparse.level = 0)),
    n_roots = length(roots), n_peaks = length(peak_vertex), n_vertices = m,
    position = position,
    event_order = length(roots) + inverse           # table position of the peak that dies in the i-th event
  ), class = "atdc_tree")
}

#' @export
print.atdc_tree <- function(x, ...) {
  cat(sprintf("Merge tree: %d vertices, %d edges, %d peak(s), %d connected component(s)\n",
              x$n_vertices, nrow(x$edges), x$n_peaks, x$n_roots))
  invisible(x)
}

# Number of clusters at a threshold: roots and peaks of prominence >= threshold.
tree_n_clusters <- function(tree, threshold) sum(tree$prominence >= threshold)

# Threshold of the partition with `k` clusters (specification 9.2):
# list(threshold, reason); reason is NULL or the code of why k cannot be met.
tree_threshold_for <- function(tree, k) {
  if (k < tree$n_roots) atdc_abort("n_clusters_below_roots", value = as.integer(k), roots = tree$n_roots)
  finite <- tree$prominence[-seq_len(tree$n_roots)]
  if (k == tree$n_roots) {
    if (!length(finite)) return(list(threshold = 1, reason = NULL))
    return(list(threshold = next_after(finite[1L]), reason = NULL))
  }
  if (k > tree$n_peaks) {
    return(list(threshold = if (length(finite)) finite[length(finite)] else 1, reason = "n_clusters_too_many"))
  }
  tau <- finite[k - tree$n_roots]
  list(threshold = tau, reason = if (tree_n_clusters(tree, tau) != k) "n_clusters_ties" else NULL)
}

# The next representable number above x (x > 0).
next_after <- function(x) {
  y <- x * (1 + .Machine$double.eps)
  if (y > x) y else x + .Machine$double.xmin
}

# For every peak (table order), the table position of the peak whose cluster
# it belongs to at `threshold` (ToMATo's rule, specification 9.1).
tree_cut_peaks <- function(tree, threshold) {
  P <- tree$n_peaks
  comp <- seq_len(P)                                  # union-find over peaks; root = highest peak
  peak_rank <- tree$rank[tree$peak_vertex]
  bpos <- tree$position[tree$basin]
  for (t in tree$event_order) {
    a <- bpos[tree$saddle_edge[t, 1L]]
    while (comp[a] != a) a <- comp[a]
    b <- bpos[tree$saddle_edge[t, 2L]]
    while (comp[b] != b) b <- comp[b]
    if (a == b) next
    if (peak_rank[a] > peak_rank[b]) {
      tmp <- a
      a <- b
      b <- tmp
    }
    if (tree$height[b] - tree$saddle[t] < threshold) comp[b] <- a
  }
  repeat {
    nxt <- comp[comp]
    if (identical(nxt, comp)) break
    comp <- nxt
  }
  comp
}

tree_cut <- function(tree, threshold) {
  owner <- tree_cut_peaks(tree, threshold)
  kept <- sort(unique(owner))
  kept <- kept[order(tree$rank[tree$peak_vertex[kept]])]
  number <- integer(tree$n_peaks)
  number[kept] <- seq_along(kept)
  number[owner][tree$position[tree$basin]]
}

#' @rdname merge_tree
#' @export
cut_tree <- function(tree, threshold) {
  if (!inherits(tree, "atdc_tree")) atdc_abort("bad_tree_input", problem = "tree must come from merge_tree()")
  if (!is_number(threshold) || !(threshold > 0)) atdc_abort("bad_threshold", value = describe(threshold))
  tree_cut(tree, threshold)
}

# The prominence path table (specification 11.1).
tree_peaks_table <- function(tree, threshold = NULL, vertex_rows = NULL, nearest = NULL) {
  P <- tree$n_peaks
  bpos <- tree$position[tree$basin]
  out <- data.frame(peak = seq_len(P), vertex = tree$peak_vertex)
  if (!is.null(vertex_rows)) out$row <- vertex_rows[tree$peak_vertex]
  out$height <- tree$height
  out$saddle <- tree$saddle
  out$prominence <- tree$prominence
  out$density_ratio <- exp(tree$prominence)
  out$parent <- tree$parent
  out$n_clusters <- vapply(tree$prominence, function(p) sum(tree$prominence >= p), 0L)
  if (!is.null(threshold)) out$cluster <- tree_cut(tree, threshold)[tree$peak_vertex]
  out$size_vertices <- tabulate(bpos, nbins = P)
  if (!is.null(nearest)) out$size_rows <- tabulate(bpos[nearest], nbins = P)
  out
}

tree_path_table <- function(tree) {
  finite <- sort(unique(tree$prominence[is.finite(tree$prominence)]))
  data.frame(threshold = finite, n_clusters = vapply(finite, function(t) sum(tree$prominence >= t), 0L))
}
