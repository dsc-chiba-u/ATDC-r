# Merge tree on given values and edges: conformance (exact) and properties.

cases <- load_cases("tree")

test_that("the tree agrees with the conformance data exactly", {
  for (case in cases) {
    ex <- case$expected
    edges <- if (length(case$edges)) as_matrix(case$edges) else matrix(0L, 0L, 2L)
    tree <- merge_tree(unlist(case$values), edges)
    expect_identical(tree$n_roots, as.integer(ex$n_roots), info = case$name)
    expect_identical(as.integer(tree$peak_vertex), as.integer(sapply(ex$peaks, `[[`, "vertex")), info = case$name)
    expect_equal(tree$height, num(lapply(ex$peaks, `[[`, "height")), tolerance = 1e-12, info = case$name)
    saddle <- num(lapply(ex$peaks, `[[`, "saddle"))
    saddle[is.na(saddle)] <- -Inf
    expect_equal(tree$saddle, saddle, tolerance = 1e-12, info = case$name)
    parent <- as.integer(num(lapply(ex$peaks, `[[`, "parent_vertex")))
    expect_identical(as.integer(tree$peak_vertex[tree$parent]), parent, info = case$name)
    expect_identical(as.integer(tree$basin), as.integer(unlist(ex$basin)), info = case$name)
    for (cut in ex$cuts) {
      expect_identical(as.integer(cut_tree(tree, cut$threshold)), as.integer(unlist(cut$labels)), info = case$name)
      expect_identical(sum(tree$prominence >= cut$threshold), as.integer(cut$n_clusters), info = case$name)
    }
  }
})

test_that("a path with two peaks is as computed by hand", {
  tree <- merge_tree(c(1, 3, 2, 0.5, 2.5, 4, 1.5), cbind(1:6, 2:7))
  expect_identical(tree$peak_vertex, c(6L, 2L))
  expect_identical(tree$saddle[2], 0.5)
  expect_identical(tree$prominence[2], 2.5)
  expect_identical(tree$parent, c(NA, 1L))
  # kept: prominence >= threshold; the lowest vertex climbs to its highest neighbour, so it belongs to the root
  expect_identical(cut_tree(tree, 2.5), c(2L, 2L, 2L, 1L, 1L, 1L, 1L))
  expect_identical(cut_tree(tree, 2.6), rep(1L, 7))
})

random_tree <- function(seed, m = 300L, k = 5L) {
  withr::with_seed(seed, {
    pts <- matrix(rnorm(2 * m), m)
    values <- rnorm(m)
  })
  d <- as.matrix(dist(pts))
  diag(d) <- Inf
  nn <- t(apply(d, 1, function(v) order(v)[seq_len(k)]))
  merge_tree(values, cbind(rep(seq_len(m), k), as.vector(nn)))
}

test_that("prominences, parents and cuts are consistent", {
  for (seed in 1:4) {
    tree <- random_tree(seed)
    finite <- is.finite(tree$prominence)
    expect_true(all(diff(tree$prominence[finite]) <= 0))
    child <- which(!is.na(tree$parent))
    expect_true(all(tree$prominence[tree$parent[child]] >= tree$prominence[child]))
    expect_true(all(tree$height[tree$parent[child]] >= tree$height[child]))
    previous <- NULL
    for (tau in c(sort(unique(tree$prominence[finite])), 1e9)) {
      labels <- cut_tree(tree, tau)
      expect_identical(max(labels), sum(tree$prominence >= tau))
      if (!is.null(previous)) expect_identical(nrow(unique(cbind(previous, labels))), max(previous))
      previous <- labels
    }
    labels <- cut_tree(tree, median(tree$prominence[finite]))
    tops <- vapply(seq_len(max(labels)), function(c) max(tree$values[labels == c]), 0)
    expect_identical(tops, sort(tops, decreasing = TRUE))
  }
})

test_that("invalid input is refused", {
  expect_code(merge_tree(numeric(0), NULL), "bad_tree_input")
  expect_code(merge_tree(c(1, NaN), cbind(1, 2)), "bad_tree_input")
  expect_code(merge_tree(c(1, 2), cbind(1, 3)), "bad_tree_input")
  expect_code(merge_tree(c(1, 2), cbind(1, 2, 2)), "bad_tree_input")
  expect_code(cut_tree(merge_tree(c(1, 2), cbind(1, 2)), 0), "bad_threshold")
  expect_output(print(merge_tree(c(1, 2), cbind(1, 2))), "Merge tree: 2 vertices")
})
