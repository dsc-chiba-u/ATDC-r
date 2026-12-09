# Stability path and comparison with other labels (specification 13).

ex <- load_example(return_labels = TRUE)
fit <- atdc(ex$x, seed = 0)

test_that("the stability path has its columns and its meaning", {
  res <- stability_path(fit, n_replicates = 6)
  t <- res$table
  expect_identical(names(t), unlist(load_cases("behaviour")$columns$stability))
  expect_identical(nrow(t), 26L)
  expect_false(is.unsorted(t$threshold))
  expect_true(fit$threshold %in% t$threshold)
  expect_true(all(t$stability >= -1 & t$stability <= 1) && all(t$count_agreement > 0 & t$count_agreement <= 1))
  expect_gt(res$at_threshold, 0.95)
  stable <- stable_thresholds(res)
  expect_true(all(stable$threshold >= fit$noise_floor) && all(stable$n_clusters >= 2) && all(stable$stability >= 0.8))
  expect_true(5L %in% stable$n_clusters)
  expect_identical(stability_path(fit, n_replicates = 6)$table$stability, t$stability)
  expect_false(identical(stability_path(fit, n_replicates = 6, seed = 99)$table$stability, t$stability))
  custom <- stability_path(fit, n_replicates = 3, thresholds = c(0.5, 2))
  expect_identical(custom$table$threshold, c(0.5, 2))
  expect_identical(custom$table$n_clusters, c(5L, 2L))
  expect_output(print(res), "Stability path: 6 replicates")
  expect_identical(as.data.frame(res), t)
})

test_that("a single cluster is never listed as stable structure", {
  one <- atdc(withr::with_seed(0, matrix(rnorm(3000), 1500)), seed = 0)
  expect_identical(nrow(stable_thresholds(stability_path(one, n_replicates = 4))), 0L)
})

test_that("arguments are checked", {
  expect_code(stability_path(fit, n_replicates = 1), "bad_count")
  expect_code(stability_path(fit, fraction = 1), "bad_argument")
  expect_code(stability_path(fit, thresholds = 0), "bad_threshold")
})

test_that("partitions are compared by ARI, NMI and a contingency table", {
  cmp <- compare_labels(fit, ex$labels)
  expect_gt(cmp$ari, 0.95)
  expect_gt(cmp$nmi, 0.9)
  expect_identical(dim(cmp$contingency), c(5L, 5L))
  expect_identical(dim(compare_labels(fit, ex$labels, n_clusters = 2)$contingency), c(2L, 5L))
  expect_identical(compare_labels(c(1, 1, 2, 2), c("a", "a", "b", "b"))$ari, 1)
  expect_code(compare_labels(fit, ex$labels[1:10]), "bad_labels")
  expect_output(print(cmp), "adjusted Rand index")
})
