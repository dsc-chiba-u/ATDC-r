load_cases <- function(name) {
  jsonlite::fromJSON(test_path("conformance", paste0(name, ".json")), simplifyVector = FALSE)$cases
}

as_matrix <- function(rows) do.call(rbind, lapply(rows, function(r) as.numeric(unlist(r))))

num <- function(v) vapply(v, function(e) if (is.null(e)) NA_real_ else as.numeric(e), 0)

quiet <- function(expr) suppressWarnings(expr)

blobs <- function(seed, centres, sizes, sd = 1) {
  withr::with_seed(seed, do.call(rbind, lapply(seq_along(sizes), function(i) {
    sweep(matrix(rnorm(sizes[i] * length(centres[[i]]), sd = sd), sizes[i]), 2L, centres[[i]], "+")
  })))
}

codes <- function(fit) fit$diagnostics$code

expect_code <- function(expr, code) {
  err <- tryCatch({
    expr
    NULL
  }, atdc_error = function(e) e)
  expect_s3_class(err, "atdc_error")
  expect_identical(err$code, code)
}

example_fit <- function() atdc(load_example(), seed = 0)
