# Pipeline on given data and vertices: the tolerances of specification 18.

cases <- load_cases("pipeline")

fit_case <- function(case, ...) {
  args <- case$arguments
  if (!is.null(args$vertices)) args$vertices <- as.integer(unlist(args$vertices))
  quiet(do.call(atdc, c(list(as_matrix(case$X)), args, list(...))))
}

test_that("the pipeline agrees with the conformance data", {
  for (case in cases) {
    for (algorithm in c("auto", "kd_tree", "brute")) {
      ex <- case$expected
      fit <- fit_case(case, algorithm = algorithm)
      info <- paste(case$name, algorithm)
      expect_identical(fit$n_neighbors, as.integer(ex$n_neighbors), info = info)
      expect_identical(fit$n_vertices, as.integer(ex$n_vertices), info = info)
      expect_equal(fit$noise_floor, ex$noise_floor, tolerance = 1e-12, info = info)
      expect_lt(max(abs(fit$vertices$radius / unlist(ex$radius) - 1)), 1e-10, label = info)
      expect_lt(max(abs(fit$vertices$density - unlist(ex$density))), 1e-9, label = info)
      expect_lt(abs(fit$intrinsic_dim / ex$intrinsic_dim - 1), 1e-9, label = info)
      expect_lt(abs(fit$dim / ex$dim - 1), 1e-9, label = info)
      expect_identical(unname(fit$tree$edges), matrix(as.integer(as_matrix(ex$edges)), ncol = 2L), info = info)
      expect_identical(as.integer(fit$tree$peak_vertex), as.integer(sapply(ex$peaks, `[[`, "vertex")), info = info)
      expect_identical(as.integer(fit$peaks$row), as.integer(sapply(ex$peaks, `[[`, "row")), info = info)
      expect_lt(max(abs(fit$tree$height - num(lapply(ex$peaks, `[[`, "height")))), 1e-9, label = info)
      saddle <- num(lapply(ex$peaks, `[[`, "saddle"))
      ok <- !is.na(saddle)
      if (any(ok)) expect_lt(max(abs(fit$tree$saddle[ok] - saddle[ok])), 1e-9, label = info)
      expect_identical(fit$tree$parent, as.integer(num(lapply(ex$peaks, `[[`, "parent"))), info = info)
      expect_identical(fit$n_clusters, as.integer(ex$n_clusters), info = info)
      expect_identical(as.integer(fit$labels), as.integer(unlist(ex$labels)), info = info)
      for (cut in ex$cuts) {
        expect_identical(as.integer(get_labels(fit, threshold = cut$threshold)), as.integer(unlist(cut$labels)),
                         info = info)
      }
      expect_identical(sort(unique(codes(fit))), sort(as.character(unlist(ex$diagnostics))), info = info)
    }
  }
})

test_that("the two searches agree in higher dimension", {
  x <- blobs(3, list(rep(0, 18), rep(4, 18)), c(400, 400))
  a <- quiet(atdc(x, n_vertices = 300, seed = 1, algorithm = "kd_tree"))
  b <- quiet(atdc(x, n_vertices = 300, seed = 1, algorithm = "brute"))
  expect_equal(a$vertices$radius, b$vertices$radius, tolerance = 1e-10)
  expect_identical(a$tree$edges, b$tree$edges)
  expect_identical(a$labels, b$labels)
})
