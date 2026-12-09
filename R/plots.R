# Static figures (specification, section 16). The layout rules are part of
# the specification, so that the figures of the Python package and of this
# package show the same thing in the same place.

# Okabe-Ito colours in a fixed order; cluster k (from 1) uses PALETTE[(k - 1) %% 8 + 1].
PALETTE <- c("#0072B2", "#D55E00", "#009E73", "#E69F00", "#CC79A7", "#56B4E9", "#000000", "#F0E442")
GREY <- "#9A9A9A"
INK <- "#333333"

cluster_color <- function(k) PALETTE[(as.integer(k) - 1L) %% length(PALETTE) + 1L]

# Positions of the merge tree figure (specification 16), shared by tests and plots.
tree_layout <- function(fit, threshold = NULL, n_clusters = NULL, max_peaks = 50L) {
  tree <- fit$tree
  tau <- resolve_threshold(fit, threshold, n_clusters)
  floor <- min(fit$noise_floor, tau)
  P <- tree$n_peaks
  shown <- utils::head(which(tree$prominence >= floor), max(as.integer(max_peaks), tree$n_roots))
  children <- vector("list", P)
  for (p in shown[-seq_len(tree$n_roots)]) children[[tree$parent[p]]] <- c(children[[tree$parent[p]]], p)
  order <- integer(0)
  stack <- rev(seq_len(tree$n_roots))
  while (length(stack)) {                       # depth first; children by decreasing saddle level
    p <- stack[length(stack)]
    stack <- stack[-length(stack)]
    order <- c(order, p)
    ch <- children[[p]]
    if (length(ch)) stack <- c(stack, ch[order(tree$saddle[ch], -ch)])
  }
  x <- numeric(P)
  x[order] <- seq_along(order) - 1
  saddles <- tree$saddle[shown]
  finite <- saddles[is.finite(saddles)]
  low <- if (length(finite)) min(finite) else min(tree$height[shown])
  span <- max(tree$height[shown]) - low
  base <- low - 0.08 * (if (span > 0) span else 1)
  owner <- tree_cut_peaks(tree, tau)
  vertex_labels <- tree_cut(tree, tau)
  number <- vertex_labels[tree$peak_vertex]
  sizes <- tabulate(vertex_labels[fit$nearest], nbins = max(vertex_labels))
  kept <- ifelse(owner == seq_len(P), number, NA_integer_)
  k <- kept[order]
  list(shown = order, x = x[order], top = tree$height[order],
       bottom = ifelse(is.finite(tree$saddle[order]), tree$saddle[order], base),
       parent_x = x[tree$parent[order]], kept = k, size = ifelse(is.na(k), 0L, sizes[k]),
       hidden = P - length(order), floor = floor, threshold = tau, base = base)
}

#' Merge tree, prominence path, clusters and principal components
#'
#' Static figures drawn with base graphics. The same figures, with the same
#' layout, are produced by the Python package.
#'
#' * `plot_tree()`: one vertical segment per density peak, from its height
#'   down to the saddle level at which it joins a higher peak (horizontal
#'   connector). Peaks kept at the threshold are coloured and labelled with
#'   their cluster number and the number of rows; the others are thin and
#'   grey. The vertical axis is the estimated log-density, so the height of a
#'   connector is the level of the pass between two groups. The saddle level
#'   is the best pass on the graph of the vertices for the estimated density,
#'   not the saddle of the continuous density.
#' * `plot_path()`: the number of clusters against the prominence threshold,
#'   with vertical lines at the noise floor, the reference floor (when it was
#'   computed) and the threshold in use, and ticks at the prominences of the
#'   peaks. A long flat stretch means that the number of clusters does not
#'   depend on the exact threshold there.
#' * `plot_clusters()`: the rows coloured by cluster, the peaks marked. With
#'   two feature columns these are the axes. With more, the display
#'   coordinates are the first two principal components of the feature
#'   matrix (for display only) or `embedding`; the caption says which, and in
#'   how many feature columns the clustering was done. A display projection
#'   can show clusters on top of each other that are separate in the feature
#'   space.
#' * `plot_pca()`: the eigenvalues by rank with the 95 % quantiles of the
#'   permutation null (`"parallel"`) or, in a second panel, the log evidence
#'   (`"mle"`), and the number of components kept.
#' * `plot_stability()`: the stability path; the numbers above the points
#'   are the numbers of clusters of the original fit.
#'
#' `plot()` of a fit draws one of the first four (`type`).
#'
#' @param fit An object returned by [atdc()] (for `plot_pca()` also one
#'   returned by [pca_select()]).
#' @param threshold,n_clusters Draw another partition of the same tree; see
#'   [get_labels()].
#' @param max_peaks Largest number of peaks drawn in the tree.
#' @param embedding Optional matrix with one row per observation and two
#'   columns: display coordinates computed by the caller (for example UMAP).
#' @param max_points Largest number of rows drawn (a uniform sample).
#' @param stab An object returned by [stability_path()].
#' @param x An object returned by [atdc()], [pca_select()] or
#'   [stability_path()].
#' @param type `"tree"`, `"path"`, `"clusters"` or `"pca"`.
#' @param ... Passed on.
#' @return The data of the figure, invisibly.
#' @examples
#' fit <- atdc(load_example(), seed = 0)
#' plot_tree(fit)
#' plot_path(fit)
#' plot_clusters(fit)
#' plot_tree(fit, n_clusters = 2)
#' @export
plot_tree <- function(fit, threshold = NULL, n_clusters = NULL, max_peaks = 50L) {
  lay <- tree_layout(fit, threshold, n_clusters, max_peaks)
  kept <- !is.na(lay$kept)
  top <- max(lay$top)
  note <- sprintf("threshold %s: %d cluster(s)", fmt_value(lay$threshold), sum(kept))
  if (lay$hidden > 0L) {
    note <- paste0(note, sprintf("; %d peak(s) with prominence below %s not shown", lay$hidden,
                                 fmt_value(lay$floor)))
  }
  old <- graphics::par(mar = c(3.2, 4.2, 2.2, 1))
  on.exit(graphics::par(old))
  graphics::plot.new()
  graphics::plot.window(xlim = c(-0.7, length(lay$x) - 0.3), ylim = c(lay$base, top + 0.16 * (top - lay$base)),
                        yaxs = "i")
  graphics::axis(2L, las = 1L)
  graphics::title(ylab = "log-density (kNN estimate)")
  graphics::title(main = "Merge tree of the density peaks", adj = 0, cex.main = 1, font.main = 1)
  graphics::mtext(note, side = 1L, line = 1, cex = 0.8)
  link <- !is.na(lay$parent_x)
  graphics::segments(lay$parent_x[link], lay$bottom[link], lay$x[link], lay$bottom[link], col = GREY, lwd = 0.8)
  graphics::segments(lay$x[!kept], lay$bottom[!kept], lay$x[!kept], lay$top[!kept], col = GREY, lwd = 0.8, lend = 1L)
  col <- cluster_color(lay$kept[kept])
  graphics::segments(lay$x[kept], lay$bottom[kept], lay$x[kept], lay$top[kept], col = col, lwd = 2.5, lend = 1L)
  graphics::points(lay$x[kept], lay$top[kept], pch = 16L, col = col)
  graphics::text(lay$x[kept], lay$top[kept], sprintf("%d\n(n=%d)", lay$kept[kept], lay$size[kept]), pos = 3L,
                 cex = 0.7)
  invisible(lay)
}

# The step function of the prominence path figure.
path_steps <- function(fit) {
  tree <- fit$tree
  tau0 <- fit$noise_floor
  tau <- fit$threshold
  finite <- sort(tree$prominence[is.finite(tree$prominence)])
  lo <- min(tau0, tau) / 4
  hi <- 2 * max(if (length(finite)) max(finite) else tau0, tau, tau0)
  inside <- finite[finite >= lo]
  y <- c(tree_n_clusters(tree, lo), vapply(inside, function(p) sum(tree$prominence > p), 0L))
  list(x = c(lo, inside, hi), y = c(y, y[length(y)]), lo = lo, hi = hi)
}

log_ticks <- function(lo, hi) {
  at <- as.vector(outer(c(1, 2, 5), 10^seq(floor(log10(lo)), ceiling(log10(hi)))))
  at[at >= lo & at <= hi]
}

#' @rdname plot_tree
#' @export
plot_path <- function(fit) {
  check_fit(fit)
  st <- path_steps(fit)
  log_y <- max(st$y) > 20
  old <- graphics::par(mar = c(4.2, 4.2, 2.2, 1))
  on.exit(graphics::par(old))
  graphics::plot(st$x, st$y, type = "s", log = if (log_y) "xy" else "x", xlim = c(st$lo, st$hi), xaxs = "i",
                 xaxt = "n", yaxt = "n", bty = "l", col = INK, lwd = 1.6,
                 xlab = "prominence threshold (log-density ratio)", ylab = "number of clusters")
  at <- log_ticks(st$lo, st$hi)
  graphics::axis(1L, at = at, labels = format(at, drop0trailing = TRUE, scientific = FALSE, trim = TRUE))
  if (log_y) graphics::axis(2L, las = 1L) else graphics::axis(2L, at = pretty(st$y)[pretty(st$y) %% 1 == 0], las = 1L)
  graphics::title(main = "Prominence path", adj = 0, cex.main = 1, font.main = 1)
  graphics::abline(v = fit$noise_floor, col = GREY, lty = 3L, lwd = 1.2)
  legend <- sprintf("noise floor %s", fmt_value(fit$noise_floor))
  lcol <- GREY
  llty <- 3L
  if (!is.null(fit$reference)) {
    graphics::abline(v = fit$reference$floor, col = PALETTE[2L], lty = 2L, lwd = 1.2)
    legend <- c(legend, sprintf("reference floor %s", fmt_value(fit$reference$floor)))
    lcol <- c(lcol, PALETTE[2L])
    llty <- c(llty, 2L)
  }
  graphics::abline(v = fit$threshold, col = PALETTE[1L], lwd = 1.6)
  legend <- c(legend, sprintf("threshold %s: %d cluster(s)", fmt_value(fit$threshold), fit$n_clusters))
  graphics::rug(st$x[-c(1L, length(st$x))], col = INK)
  graphics::legend("bottomleft", legend = legend, col = c(lcol, PALETTE[1L]), lty = c(llty, 1L), bty = "n",
                   cex = 0.8, inset = c(0.01, 0.03))
  invisible(st)
}

# Two display coordinates per row, the axis labels and the caption (specification 16).
display_coordinates <- function(fit, embedding = NULL) {
  F <- fit$features
  p <- fit$n_features
  n <- fit$n_samples
  if (!is.null(embedding)) {
    E <- as.matrix(embedding)
    if (!is.numeric(E) || nrow(E) != n || ncol(E) != 2L) {
      atdc_abort("bad_argument", name = "embedding", problem = sprintf("must have %d rows and 2 columns", n))
    }
    return(list(xy = E, names = c("display coordinate 1", "display coordinate 2"),
                caption = msg_text("texts", "display_embedding", p = p)))
  }
  if (p == 2L) {
    names <- if (!is.null(fit$pca)) c("PC1", "PC2") else c("feature column 1", "feature column 2")
    return(list(xy = F, names = names, caption = msg_text("texts", "display_direct")))
  }
  if (p == 1L) {
    return(list(xy = cbind(F[, 1L], fit$vertices$density[fit$nearest]),
                names = c("feature column 1", "log-density of the nearest vertex"),
                caption = sub("two feature columns", "one feature column", msg_text("texts", "display_direct"))))
  }
  if (!is.null(fit$pca)) {
    return(list(xy = F[, 1:2], names = c("PC1", "PC2"), caption = msg_text("texts", "display_pca", p = p)))
  }
  Z <- sweep(F, 2L, colMeans(F))
  list(xy = Z %*% decompose(Z)$vectors[, 1:2], names = c("display PC1", "display PC2"),
       caption = msg_text("texts", "display_pca", p = p))
}

#' @rdname plot_tree
#' @export
plot_clusters <- function(fit, embedding = NULL, threshold = NULL, n_clusters = NULL, max_points = 20000L) {
  check_fit(fit)
  tau <- resolve_threshold(fit, threshold, n_clusters)
  vertex_labels <- tree_cut(fit$tree, tau)
  labels <- vertex_labels[fit$nearest]
  dc <- display_coordinates(fit, embedding)
  n <- fit$n_samples
  rows <- seq_len(n)
  caption <- dc$caption
  if (n > max_points) {
    rows <- sort(withr::with_seed(fit$seed, sample.int(n, max_points)))
    caption <- paste0(caption, "; ", msg_text("texts", "display_sample", shown = length(rows), n = n))
  }
  k <- max(vertex_labels)
  sizes <- tabulate(labels, nbins = k)
  old <- graphics::par(mar = c(5, 4.2, 2.2, 1))
  on.exit(graphics::par(old))
  xr <- range(dc$xy[rows, 1L])
  if (k <= 12L) xr[2L] <- xr[2L] + 0.3 * diff(xr)            # room for the legend beside the points
  graphics::plot(dc$xy[rows, , drop = FALSE], col = grDevices::adjustcolor(cluster_color(labels[rows]), 0.6),
                 pch = 16L, cex = 0.4, bty = "l", las = 1L, xlab = "", ylab = dc$names[2L], cex.lab = 0.8,
                 xlim = xr)
  graphics::title(main = sprintf("%d cluster(s) at threshold %s", k, fmt_value(tau)), adj = 0, cex.main = 1,
                  font.main = 1)
  graphics::mtext(dc$names[1L], side = 1L, line = 2.2, cex = 0.8)
  graphics::mtext(caption, side = 1L, line = 3.4, cex = 0.7)
  owner <- tree_cut_peaks(fit$tree, tau)
  kept <- which(owner == seq_along(owner))
  peak_rows <- fit$vertex_indices[fit$tree$peak_vertex[kept]]
  graphics::points(dc$xy[peak_rows, , drop = FALSE], pch = 23L, bg = "white", col = "black", cex = 1.3, lwd = 1.5)
  graphics::text(dc$xy[peak_rows, , drop = FALSE], labels = vertex_labels[fit$tree$peak_vertex[kept]], pos = 4L,
                 font = 2L, cex = 0.9)
  if (k <= 12L) {
    graphics::legend("topright", legend = sprintf("%d (n=%d)", seq_len(k), sizes), col = cluster_color(seq_len(k)),
                     pch = 16L, bty = "n", cex = 0.75, title = "cluster")
  }
  invisible(list(xy = dc$xy, rows = rows, labels = labels, caption = caption, names = dc$names))
}

#' @rdname plot_tree
#' @export
plot_pca <- function(fit) {
  res <- if (inherits(fit, "atdc")) fit$pca else fit
  if (is.null(res) || !inherits(res, "atdc_pca")) {
    atdc_abort("bad_argument", name = "pca", problem = 'the model was fitted with pca = "none"')
  }
  rank <- seq_along(res$eigenvalues)
  two <- !is.null(res$log_evidence)
  old <- graphics::par(mfrow = c(if (two) 2L else 1L, 1L), mar = c(if (two) 2.5 else 4.2, 4.6, 2.2, 1))
  on.exit(graphics::par(old))
  values <- c(res$eigenvalues, res$null_quantiles[rank])
  graphics::plot(rank, res$eigenvalues, type = "o", log = "y", pch = 16L, cex = 0.7, col = INK, bty = "l",
                 las = 1L, ylim = range(values[values > 0]), xlab = if (two) "" else "component",
                 ylab = "eigenvalue of the covariance matrix")
  graphics::title(main = sprintf("Principal components (%s)", res$method), adj = 0, cex.main = 1, font.main = 1)
  legend <- "eigenvalue"
  lcol <- INK
  llty <- 1L
  if (!is.null(res$null_quantiles)) {
    graphics::lines(rank, res$null_quantiles[rank], lty = 2L, col = PALETTE[2L], lwd = 1.2)
    legend <- c(legend, sprintf("95 %% quantile of %d column permutations", res$n_permutations))
    lcol <- c(lcol, PALETTE[2L])
    llty <- c(llty, 2L)
  }
  if (!is.null(res$n_components)) {
    graphics::abline(v = res$n_components + 0.5, col = PALETTE[1L], lwd = 1.4)
    legend <- c(legend, sprintf("%d component(s) kept", res$n_components))
    lcol <- c(lcol, PALETTE[1L])
    llty <- c(llty, 1L)
  }
  graphics::legend("topright", legend = legend, col = lcol, lty = llty, bty = "n", cex = 0.8)
  if (two) {
    graphics::par(mar = c(4.2, 4.6, 0.6, 1))
    graphics::plot(seq_along(res$log_evidence), res$log_evidence, type = "o", pch = 16L, cex = 0.7, col = INK,
                   bty = "l", las = 1L, xlim = range(rank), xlab = "number of components",
                   ylab = "log evidence (Minka 2000)")
    graphics::abline(v = res$n_components + 0.5, col = PALETTE[1L], lwd = 1.4)
  }
  invisible(as.data.frame(res))
}

#' @rdname plot_tree
#' @export
plot_stability <- function(stab) {
  t <- stab$table
  old <- graphics::par(mar = c(4.2, 4.2, 2.2, 1))
  on.exit(graphics::par(old))
  graphics::plot(t$threshold, t$stability, type = "o", log = "x", pch = 16L, cex = 0.7, col = INK, bty = "l",
                 las = 1L, xaxt = "n", ylim = c(min(0, t$stability) - 0.02, 1.08),
                 xlab = "prominence threshold (log-density ratio)",
                 ylab = sprintf("stability (mean ARI, %d replicates)", stab$n_replicates))
  at <- log_ticks(min(t$threshold), max(t$threshold))
  graphics::axis(1L, at = at, labels = format(at, drop0trailing = TRUE, scientific = FALSE, trim = TRUE))
  graphics::title(main = "Stability path", adj = 0, cex.main = 1, font.main = 1)
  graphics::abline(h = 0.8, col = GREY, lty = 3L)
  graphics::abline(v = stab$noise_floor, col = GREY, lty = 3L, lwd = 1.2)
  graphics::abline(v = stab$threshold, col = PALETTE[1L], lwd = 1.6)
  change <- c(TRUE, diff(t$n_clusters) != 0)
  graphics::text(t$threshold[change], t$stability[change], t$n_clusters[change], pos = 3L, cex = 0.7)
  graphics::legend("bottomright", bty = "n", cex = 0.8, lty = c(3L, 1L), col = c(GREY, PALETTE[1L]),
                   legend = c(sprintf("noise floor %s", fmt_value(stab$noise_floor)),
                              sprintf("threshold %s", fmt_value(stab$threshold))))
  invisible(t)
}

#' @rdname plot_tree
#' @export
plot.atdc <- function(x, type = c("tree", "path", "clusters", "pca"), ...) {
  switch(match.arg(type), tree = plot_tree(x, ...), path = plot_path(x), clusters = plot_clusters(x, ...),
         pca = plot_pca(x))
}

#' @rdname plot_tree
#' @export
plot.atdc_pca <- function(x, ...) plot_pca(x)

#' @rdname plot_tree
#' @export
plot.atdc_stability <- function(x, ...) plot_stability(x)
