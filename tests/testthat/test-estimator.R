# Functional tests of the estimator.

ex <- load_example(return_labels = TRUE)
x <- ex$x
fit <- atdc(x, seed = 0)

test_that("invalid input is an error with a code", {
  expect_code(atdc(as.numeric(1:40)), "not_matrix")
  expect_code(atdc(array(0, c(5, 4, 3))), "not_matrix")
  expect_code(atdc(matrix(0, 30, 0)), "not_matrix")
  expect_code(atdc(matrix("a", 30, 2)), "not_numeric")
  expect_code(atdc(data.frame(x = 1:30 + 0, g = "a")), "not_numeric")
  expect_code(atdc(data.frame(x = 1:30 + 0, g = factor(rep(1:2, 15)))), "not_numeric")
  expect_code(atdc(matrix(TRUE, 30, 2)), "not_numeric")
  expect_code(atdc(matrix(0, 19, 2)), "too_few_rows")
  for (bad in c(NA, NaN, Inf, -Inf)) {
    y <- matrix(rnorm(150), 50)
    y[7, 2] <- bad
    expect_code(atdc(y), "non_finite")
    expect_error(atdc(y), "does not impute")
  }
})

test_that("data frames and integers are accepted", {
  small <- x[1:400, ]
  a <- atdc(small, seed = 0)
  b <- atdc(data.frame(u = small[, 1], v = small[, 2]), seed = 0)
  expect_identical(a$labels, b$labels)
  ints <- withr::with_seed(0, matrix(sample.int(1000, 400, replace = TRUE), 200))
  expect_identical(atdc(ints, seed = 0)$n_samples, 200L)
})

test_that("invalid arguments are errors with a code", {
  expect_code(atdc(x, n_neighbors = 1), "bad_n_neighbors")
  expect_code(atdc(x, n_neighbors = 3000), "bad_n_neighbors")
  expect_code(atdc(x, n_neighbors = 10.5), "bad_n_neighbors")
  expect_code(atdc(x, n_vertices = 5), "bad_n_vertices")
  expect_code(atdc(x, n_graph_neighbors = 0), "bad_n_graph_neighbors")
  expect_code(atdc(x, dim = "intrinsic"), "bad_dim")
  expect_code(atdc(x, dim = -1), "bad_dim")
  expect_code(atdc(x, threshold = 0), "bad_threshold")
  expect_code(atdc(x, threshold = "auto"), "bad_threshold")
  expect_code(atdc(x, threshold = NaN), "bad_threshold")
  expect_code(atdc(x, n_clusters = 0), "bad_n_clusters")
  expect_code(atdc(x, threshold = 1, n_clusters = 3), "threshold_and_n_clusters")
  expect_code(atdc(x, threshold = "reference", n_clusters = 3), "threshold_and_n_clusters")
  expect_code(atdc(x, vertices = 1:3), "bad_vertices")
  expect_code(atdc(x, vertices = c(1:20, 1)), "bad_vertices")
  expect_code(atdc(x, vertices = 2991:3010), "bad_vertices")
  expect_code(atdc(x, seed = -1), "bad_seed")
  expect_code(atdc(x, seed = 1.5), "bad_seed")
  expect_code(atdc(x, n_reference = 0), "bad_count")
  expect_code(atdc(x, n_permutations = 0), "bad_count")
  expect_code(atdc(x, algorithm = "hnsw"), "bad_argument")
  expect_code(get_labels(list()), "not_fitted")
})

test_that("neighbours beyond the sample and the smallest sample are handled", {
  y <- withr::with_seed(0, matrix(rnorm(60), 30))
  expect_error(atdc(y, n_neighbors = 30), "between 2 and n - 1 = 29")
  expect_identical(atdc(y, n_neighbors = 29)$n_neighbors, 29L)
  expect_identical(atdc(y, n_vertices = 1e6)$n_vertices, 30L)
  z <- withr::with_seed(1, matrix(rnorm(120), 60))
  expect_identical(atdc(z, n_graph_neighbors = 100, n_vertices = 102)$n_vertices, 60L)
  tiny <- atdc(withr::with_seed(0, matrix(rnorm(40), 20)))
  expect_identical(c(tiny$n_neighbors, tiny$n_vertices, tiny$n_clusters), c(10L, 20L, 1L))
})

test_that("one cluster is one cluster", {
  one <- atdc(withr::with_seed(0, matrix(rnorm(4000), 2000)), seed = 0)
  expect_identical(one$n_clusters, 1L)
  expect_identical(unique(one$labels), 1L)
})

test_that("several clusters are found, numbered by peak height", {
  expect_identical(fit$n_clusters, 5L)
  expect_gt(compare_labels(fit, ex$labels)$ari, 0.95)
  expect_identical(range(fit$labels), c(1L, 5L))
  kept <- fit$peaks[fit$peaks$prominence >= fit$threshold, ]
  expect_false(is.unsorted(rev(kept$height[order(kept$cluster)])))
  expect_equal(fit$threshold, noise_floor(100))
  expect_identical(fit$threshold_method, "noise_floor")
  expect_identical(fit$tree$n_roots, 1L)
  expect_equal(fit$intrinsic_dim, 2, tolerance = 0.1)
  expect_identical(sum(fit$peaks$size_rows), 3000L)
  expect_identical(names(fit$peaks), unlist(load_cases("behaviour")$columns$peaks))
  expect_identical(names(fit$vertices), unlist(load_cases("behaviour")$columns$vertices))
  expect_output(print(fit), "5 cluster\\(s\\) at threshold 0.496")
})

test_that("duplicates are capped with a warning", {
  y <- rbind(withr::with_seed(0, matrix(rnorm(600), 300)), matrix(5, 150, 2))
  expect_warning(dup <- atdc(y, n_neighbors = 20, seed = 0), "exact duplicates", class = "atdc_warning")
  expect_true("duplicates_capped" %in% codes(dup))
  expect_true(all(is.finite(dup$vertices$density)))
  expect_no_warning(atdc(rbind(y[1:300, ], y[1:300, ]), seed = 0))
  expect_code(atdc(matrix(1, 40, 2), n_neighbors = 5), "all_radii_zero")
})

test_that("high dimension is flagged but never refused", {
  y <- withr::with_seed(0, matrix(rnorm(90000), 3000))
  expect_warning(high <- atdc(y, seed = 0), "not reliable", class = "atdc_warning")
  expect_gt(high$intrinsic_dim, 10)
  expect_true("intrinsic_dim_high" %in% codes(high))
  expect_length(high$labels, 3000L)
  expect_no_warning(mid <- atdc(y[, 1:7], seed = 0))
  expect_true(mid$intrinsic_dim > 5 && mid$intrinsic_dim <= 10)
  expect_identical(mid$diagnostics$level[mid$diagnostics$code == "intrinsic_dim_moderate"], "note")
  # the number of columns is not the intrinsic dimension: a plane in 30 columns raises nothing
  plane <- y[, 1:2] %*% matrix(withr::with_seed(1, rnorm(60)), 2)
  expect_no_warning(low <- atdc(plane, seed = 0))
  expect_lt(low$intrinsic_dim, 3)
  expect_identical(low$n_features, 30L)
  expect_identical(nrow(low$diagnostics), 0L)
})

test_that("dim changes the unit, not the tree", {
  a <- atdc(x, seed = 0, n_clusters = 5)
  b <- atdc(x, seed = 0, n_clusters = 5, dim = "ambient")
  c <- atdc(x, seed = 0, n_clusters = 5, dim = 7.5)
  expect_identical(a$labels, b$labels)
  expect_identical(a$labels, c$labels)
  expect_identical(c(b$dim, c$dim), c(2, 7.5))
  expect_equal(c$peaks$prominence[2:5] / b$peaks$prominence[2:5], rep(7.5 / 2, 4))
})

test_that("thresholds and numbers of clusters select nested partitions", {
  coarse <- atdc(x, seed = 0, threshold = 2)
  expect_identical(c(coarse$n_clusters, coarse$threshold_method), c("2", "manual"))
  expect_identical(coarse$labels, get_labels(fit, threshold = 2))
  three <- atdc(x, seed = 0, n_clusters = 3)
  expect_identical(c(three$n_clusters, three$threshold_method), c("3", "n_clusters"))
  expect_identical(three$labels, get_labels(fit, n_clusters = 3))
  expect_identical(get_labels(fit), fit$labels)
  expect_identical(get_labels(fit, threshold = "noise_floor"), fit$labels)
  expect_code(get_labels(fit, threshold = 1, n_clusters = 2), "threshold_and_n_clusters")
  expect_warning(many <- atdc(x, seed = 0, n_clusters = 10000), "cannot be met exactly", class = "atdc_warning")
  expect_identical(many$n_clusters, many$tree$n_peaks)
  table <- cut_table(fit)
  expect_identical(names(table), c("cluster", "size_rows", paste0("n_clusters_", 4:1)))
  expect_identical(sum(table$size_rows), 3000L)
  for (k in 4:2) {
    expect_identical(nrow(unique(cbind(get_labels(fit, n_clusters = k + 1), get_labels(fit, n_clusters = k)))), k + 1L)
  }
  expect_identical(names(cut_table(fit, n_clusters = c(5, 2))), c("cluster", "size_rows", "n_clusters_2"))
  path <- prominence_path(fit)
  expect_false(is.unsorted(path$threshold))
  expect_identical(path$n_clusters[1], fit$tree$n_peaks)
})

test_that("the reference threshold is recorded and reproducible", {
  y <- withr::with_seed(0, matrix(rnorm(36000), 3000))
  plain <- quiet(atdc(y, seed = 0))
  ref <- quiet(atdc(y, seed = 0, threshold = "reference"))
  r <- ref$reference
  expect_identical(c(r$n_reference, length(r$values), r$seed), c(10L, 10L, 0L))
  expect_identical(r$floor, max(r$values))
  expect_identical(r$threshold, max(r$noise_floor, r$floor))
  expect_identical(ref$threshold, r$threshold)
  expect_identical(ref$threshold_method, "reference")
  expect_match(r$model, "Gaussian")
  expect_length(r$eigenvalues, 12L)
  expect_gte(ref$threshold, plain$threshold)
  expect_lte(ref$n_clusters, plain$n_clusters)
  expect_identical(r$values, quiet(atdc(y, seed = 0, threshold = "reference"))$reference$values)
  expect_false(identical(r$values, quiet(atdc(y, seed = 1, threshold = "reference"))$reference$values))
  expect_identical(ref$vertex_indices, plain$vertex_indices)
  if (r$floor > r$noise_floor) expect_true("reference_above_noise" %in% codes(ref))
  late <- reference_floor(plain, n_reference = 3, seed = 5)
  expect_identical(late$n_reference, 3L)
  expect_code(get_labels(plain, threshold = "reference"), "reference_missing")
  plain$reference <- late
  expect_identical(get_labels(plain, threshold = "reference"), get_labels(plain, threshold = late$threshold))
  expect_output(print(late), "Reference floor")
  two <- atdc(x, seed = 0, threshold = "reference", n_reference = 5)
  expect_lt(two$reference$floor, two$noise_floor)
  expect_identical(two$n_clusters, 5L)
})

test_that("seeds, session generator and explicit vertices behave as specified", {
  big <- rbind(x, x + 0.01)
  a <- atdc(big, seed = 3)
  expect_identical(a$n_vertices, 4000L)
  expect_identical(a$vertex_indices, atdc(big, seed = 3)$vertex_indices)
  expect_false(identical(a$vertex_indices, atdc(big, seed = 4)$vertex_indices))
  expect_false(is.unsorted(a$vertex_indices, strictly = TRUE))
  set.seed(11)
  free <- atdc(big)
  set.seed(11)
  expect_identical(atdc(big)$vertex_indices, free$vertex_indices)          # set.seed() works as usual
  expect_identical(atdc(big, seed = free$seed)$vertex_indices, free$vertex_indices)   # so does the recorded seed
  before <- .Random.seed
  atdc(big, seed = 3)
  expect_identical(.Random.seed, before)                                   # a given seed leaves the session alone
  expect_identical(atdc(big, vertices = a$vertex_indices)$labels, a$labels)
  expect_identical(atdc(big, vertices = rev(a$vertex_indices))$labels, a$labels)
})

test_that("new rows are assigned to the cluster of the nearest vertex", {
  expect_identical(predict(fit, x), fit$labels)
  near <- function(p) fit$labels[which.min(rowSums(sweep(x, 2, p)^2))]
  expect_identical(predict(fit, rbind(c(0, 0), c(7.8, 4.3))), c(near(c(0, 0)), near(c(7.8, 4.3))))
  expect_code(predict(fit, matrix(0, 3, 5)), "bad_new_data")
  wide <- x %*% diag(c(1, 50))
  std <- atdc(wide, standardize = TRUE, seed = 0)
  expect_identical(predict(std, wide), std$labels)
})

test_that("standardize is explicit", {
  wide <- x %*% diag(c(1, 1000))
  expect_true("scale_ratio" %in% codes(atdc(wide, seed = 0)))
  std <- atdc(wide, seed = 0, standardize = TRUE)
  expect_false("scale_ratio" %in% codes(std))
  expect_identical(std$n_clusters, 5L)
  const <- atdc(cbind(x, 2), seed = 0, standardize = TRUE)
  expect_true("constant_columns" %in% codes(const))
  expect_identical(const$n_clusters, 5L)
})
