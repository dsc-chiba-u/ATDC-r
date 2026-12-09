# Plots, summary and report files (specification 16 and 17).

B <- load_cases("behaviour")
fit <- example_fit()
noisy <- quiet(atdc(load_example("noisy"), pca = "mle", threshold = "reference", seed = 0))

with_device <- function(expr) {
  path <- tempfile(fileext = ".png")
  grDevices::png(path)
  on.exit({
    grDevices::dev.off()
    unlink(path)
  })
  force(expr)
}

test_that("the tree is laid out as specified", {
  lay <- atdc:::tree_layout(fit)
  expect_identical(lay$shown, c(1L, 3L, 4L, 2L, 5L))
  expect_identical(lay$x, c(0, 1, 2, 3, 4))
  expect_identical(lay$kept, c(1L, 3L, 4L, 2L, 5L))
  expect_identical(sum(lay$size), 3000L)
  expect_identical(lay$hidden, fit$tree$n_peaks - 5L)
  expect_true(all(lay$bottom < lay$top))
  expect_true(is.na(lay$parent_x[1]))
  coarse <- atdc:::tree_layout(fit, n_clusters = 2)
  expect_identical(sort(coarse$kept), c(1L, 2L))
  expect_length(atdc:::tree_layout(fit, threshold = 0.05, max_peaks = 8)$shown, 8L)
})

test_that("the prominence path is a step function of the thresholds", {
  st <- atdc:::path_steps(fit)
  expect_identical(length(st$x), length(st$y))
  expect_true(all(diff(st$x) > 0) && all(diff(st$y) <= 0))
  expect_identical(st$y[length(st$y)], 1L)
  expect_true(st$lo < fit$noise_floor && fit$noise_floor < st$hi)
})

test_that("the plots run", {
  with_device({
    expect_type(plot_tree(fit), "list")
    plot_path(fit)
    plot_clusters(fit)
    plot_tree(noisy)
    plot_path(noisy)
    plot_clusters(noisy)
    plot_pca(noisy)
    plot(fit)
    plot(fit, type = "path")
    plot(fit, type = "clusters", threshold = 2, max_points = 500)
    plot_tree(fit, n_clusters = 2)
    plot(quiet(pca_select(load_example("noisy"), "parallel", seed = 0)))
    plot(stability_path(fit, n_replicates = 2))
  })
  expect_code(plot_pca(fit), "bad_argument")
})

test_that("display coordinates are named for what they are", {
  expect_identical(atdc:::display_coordinates(fit)$names, c("feature column 1", "feature column 2"))
  raw <- quiet(atdc(load_example("noisy")[, 1:5], seed = 0, threshold = 5))
  dc <- atdc:::display_coordinates(raw)
  expect_identical(dc$names, c("display PC1", "display PC2"))
  expect_match(dc$caption, "5 feature columns")
  emb <- matrix(withr::with_seed(0, rnorm(6000)), 3000)
  expect_match(atdc:::display_coordinates(raw, emb)$caption, "supplied by the caller")
  expect_code(atdc:::display_coordinates(raw, emb[1:10, ]), "bad_argument")
  one <- atdc(load_example()[, 1, drop = FALSE], seed = 0)
  expect_identical(dim(atdc:::display_coordinates(one)$xy), c(3000L, 2L))
})

test_that("the summary has the headings of the specification", {
  text <- unclass(summary(fit))
  for (heading in c("Data", "Preprocessing", "Estimator", "Threshold", "Clusters", "Resolution",
                    "Notes and warnings", "Reproduce")) {
    expect_true(heading %in% text, label = heading)
  }
  expect_true(all(c("  rows: 3000", "  clusters: 5", "  pca: none", "  seed: 0") %in% text))
  text <- paste(unclass(summary(noisy)), collapse = "\n")
  expect_match(text, "input columns: 12", fixed = TRUE)
  expect_match(text, "feature columns (used for distances): 2", fixed = TRUE)
  expect_match(text, "pca: mle, 2 of 12 components kept", fixed = TRUE)
  expect_match(text, "10 samples", fixed = TRUE)
  expect_output(print(summary(fit)), "Notes and warnings")
})

test_that("the report has the files, columns and conventions of the specification", {
  for (model in list(fit, noisy)) {
    extra <- if (is.null(model$pca)) character(0) else unlist(B$report_files_with_pca)
    out <- tempfile("atdc_report")
    path <- report(model, out)
    expect_identical(basename(path), "report.md")
    expect_identical(sort(list.files(out)), sort(c(unlist(B$report_files), extra)))
    for (name in c("peaks", "prominence_path", "labels", "vertices", if (length(extra)) "pca")) {
      table <- utils::read.csv(file.path(out, paste0(name, ".csv")))
      cols <- unlist(B$columns[[name]])
      expect_identical(names(table)[seq_along(cols)], cols, info = name)
    }
    peaks <- utils::read.csv(file.path(out, "peaks.csv"))
    labels <- utils::read.csv(file.path(out, "labels.csv"))
    expect_identical(peaks$peak, seq_len(nrow(peaks)))
    expect_identical(labels$cluster, model$labels)
    expect_true(is.na(peaks$parent[1]) && peaks$parent[2] >= 1L)
    expect_identical(readLines(file.path(out, "peaks.csv"), n = 2L)[2] |> strsplit(",") |> unlist() |> (\(v) v[5:6])(),
                     c("-inf", "inf"))
    params <- jsonlite::fromJSON(file.path(out, "parameters.json"), simplifyVector = FALSE)
    expect_identical(names(params), unlist(B$parameters_json_keys))
    expect_identical(params$estimator$seed, 0L)
    expect_identical(params$software$specification, "1.0")
    expect_identical(params$result$n_clusters, model$n_clusters)
    html <- paste(readLines(file.path(out, "report.html")), collapse = "\n")
    expect_match(html, "data:image/png;base64,", fixed = TRUE)
    expect_match(html, "<h2>Methods</h2>", fixed = TRUE)
    methods <- readLines(file.path(out, "methods.md"))
    expect_false(grepl("{", methods, fixed = TRUE))
    if (length(extra)) {
      expect_match(methods, "first 2 of 12 principal components", fixed = TRUE)
      expect_match(methods, "probabilistic PCA (Minka 2000)", fixed = TRUE)
      expect_match(methods, "single Gaussian", fixed = TRUE)
      expect_length(params$reference$values, 10L)
    } else {
      expect_match(methods, "No dimension reduction was applied.", fixed = TRUE)
      expect_match(methods, "All 3000 rows were used as vertices.", fixed = TRUE)
      expect_match(methods, "noise floor 3.5 sqrt(2 trigamma(K))", fixed = TRUE)
    }
    unlink(out, recursive = TRUE)
  }
})

test_that("a reported run can be repeated from parameters.json", {
  big <- rbind(load_example(), load_example() + 0.02)
  model <- atdc(big, seed = 11)
  out <- tempfile("atdc_report")
  report(model, out)
  params <- jsonlite::fromJSON(file.path(out, "parameters.json"))
  expect_identical(atdc(big, vertices = params$estimator$vertex_rows)$labels, model$labels)
  unlink(out, recursive = TRUE)
})

test_that("the examples of README.md run as written", {
  readme <- test_path("..", "..", "README.md")
  skip_if_not(file.exists(readme))
  text <- paste(readLines(readme), collapse = "\n")
  blocks <- regmatches(text, gregexpr("(?s)```r\n.*?```", text, perl = TRUE))[[1]]
  blocks <- blocks[!grepl("install_github|^```r\natdc\\(\n", blocks)]
  expect_gte(length(blocks), 3L)
  dir <- withr::local_tempdir()
  withr::local_dir(dir)
  env <- new.env()
  with_device(for (b in blocks) {
    code <- sub("^```r\n", "", sub("```$", "", b))
    quiet(eval(parse(text = code), envir = env))
  })
  expect_identical(env$fit$n_clusters, 5L)
  expect_identical(env$reduced$n_clusters, 5L)
  expect_true(file.exists(file.path(dir, "atdc_report", "report.html")))
})
