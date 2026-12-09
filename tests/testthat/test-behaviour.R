# Default rules, number formats, agreement indices, messages (specification 18, third layer).

B <- load_cases("behaviour")

test_that("the default rules are those of the specification", {
  for (row in B$default_n_neighbors) expect_identical(default_n_neighbors(row$n), as.integer(row$value))
  for (row in B$default_n_vertices) expect_identical(default_n_vertices(row$n), as.integer(row$value))
  for (row in B$noise_floor) expect_equal(noise_floor(row$n_neighbors), row$value, tolerance = 1e-12)
  expect_equal(noise_floor(100), 0.4962, tolerance = 1e-4)
})

test_that("the density formula and the intrinsic dimension agree", {
  for (row in B$log_density) {
    expect_lt(abs(atdc:::log_density(row$radius, row$n_neighbors, row$n, row$dim) - row$value), 1e-9)
  }
  d <- B$intrinsic_dimension
  expect_lt(abs(intrinsic_dimension(as_matrix(d$distances)) / d$value - 1), 1e-9)
  pts <- withr::with_seed(0, matrix(runif(40000), ncol = 2))
  dist <- RANN::nn2(pts, pts[1:2000, ], k = 51)$nn.dists[, -1]
  expect_equal(intrinsic_dimension(dist), 2, tolerance = 0.05)
})

test_that("numbers are written as in the message table", {
  for (row in B$number_format) {
    value <- if (identical(row$text, "12")) 12L else as.numeric(row$value)
    expect_identical(atdc:::fmt_value(value), row$text)
  }
  expect_identical(atdc:::fmt_value(TRUE), "true")
  expect_identical(atdc:::fmt_value(100000L), "100000")
  expect_identical(atdc:::msg_text("errors", "too_few_rows", n = 3L), "ATDC needs at least 20 rows; got 3.")
  expect_identical(atdc:::msg_text("warnings", "pca_mle_boundary", q = 3L, d = 4L),
                   paste("pca = \"mle\" selected 3 of 4 components: the model found no isotropic noise subspace,",
                         "and the reduction removes one direction only."))
})

test_that("the agreement indices agree", {
  for (row in B$agreement) {
    cmp <- compare_labels(unlist(row$a), unlist(row$b))
    expect_lt(abs(cmp$ari - row$ari), 1e-12)
    expect_lt(abs(cmp$nmi - row$nmi), 1e-12)
    expect_identical(sum(cmp$contingency), length(row$a))
  }
})

test_that("the specification is installed with the package", {
  expect_identical(spec_version(), "1.0")
  spec <- readLines(system.file("spec", "specification.md", package = "atdc"), n = 1L)
  expect_match(spec, "^# ATDC common specification")
})

test_that("every message code used in the source exists in the table", {
  skip_if_not(dir.exists(test_path("..", "..", "R")))
  src <- paste(unlist(lapply(list.files(test_path("..", "..", "R"), full.names = TRUE), readLines)), collapse = "\n")
  table <- jsonlite::fromJSON(system.file("spec", "messages.json", package = "atdc"), simplifyVector = FALSE)
  find <- function(pattern) unique(regmatches(src, gregexpr(pattern, src, perl = TRUE))[[1]])
  used <- list(
    errors = sub('.*"', "", sub('"$', "", find('atdc_abort\\(\\s*"\\w+"'))),
    warnings = sub('.*"', "", sub('"$', "", find('diag_warn\\(\\w+,\\s*"\\w+"'))),
    notes = sub('.*"', "", sub('"$', "", find('diag_note\\(\\w+,\\s*"\\w+"')))
  )
  for (kind in names(used)) {
    expect_gt(length(used[[kind]]), 3L)
    expect_identical(setdiff(used[[kind]], names(table[[kind]])), character(0))
  }
})
