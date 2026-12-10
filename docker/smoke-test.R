# Smoke test of the atdc-r container image.
#
# Run when the image is built (see Dockerfile), and by anyone on the machine
# on which the container runs:
#
#   docker run --rm ghcr.io/dsc-chiba-u/atdc-r Rscript /opt/atdc/smoke-test.R
#
# It prints the processor and the linear algebra library, compares matrix
# products with sums that do not go through that library, runs the analyses
# of the README on the example data that come with the package and compares
# them with the documented results. Any failure stops with an error. The
# Python image (ghcr.io/dsc-chiba-u/atdc-py) checks the same numbers.

suppressPackageStartupMessages(library(atdc))

cpu <- tryCatch(grep("model name", readLines("/proc/cpuinfo"), value = TRUE)[1],
                error = function(e) NA, warning = function(w) NA)
cat(sprintf("atdc %s (specification %s) | %s\n", utils::packageVersion("atdc"), spec_version(), R.version.string))
cat("processor :", if (is.na(cpu)) Sys.info()[["machine"]] else sub(".*: ", "", cpu), "\n")
cat("BLAS      :", extSoftVersion()[["BLAS"]], "\n")
cat("LAPACK    :", La_library(), La_version(), "\n")

# Matrix products of the linear algebra library against sums written out by element.
shapes <- list(c(60, 500, 3), c(250, 400, 8), c(500, 500, 12), c(100, 2000, 30), c(7, 5000, 50), c(2, 300, 2))
for (shape in shapes) {
  m <- shape[1]; n <- shape[2]; d <- shape[3]
  set.seed(sum(shape))
  q <- matrix(rnorm(m * d), m, d)
  x <- matrix(rnorm(n * d), n, d)
  plain <- matrix(0, m, n)
  for (k in seq_len(d)) plain <- plain + rep(q[, k], times = n) * rep(x[, k], each = m)
  error <- max(abs(tcrossprod(q, x) - plain), abs(q %*% t(x) - plain))
  cat(sprintf("product   : %d x %d times %d x %d: largest error %.3g\n", m, d, d, n, error))
  if (!is.finite(error) || error > 1e-10) stop("MATRIX PRODUCTS ARE WRONG in this installation")
}
cat("check     : matrix products are correct\n")

# Two columns: neighbours from the k-d tree.
x <- load_example()
fit <- atdc(x, seed = 0)
print(summary(fit))
stopifnot(
  fit$n_clusters == 5L,
  identical(as.integer(table(fit$labels)), c(912L, 601L, 702L, 486L, 299L)),
  length(unique(get_labels(fit, n_clusters = 2))) == 2L,
  nrow(prominence_path(fit)) > 0L,
  nrow(cut_table(fit)) > 0L
)

# Twelve columns: neighbours from matrix products, the part that depends on the linear algebra library.
x12 <- load_example("noisy")
raw <- atdc(x12, seed = 0)
stopifnot(
  abs(raw$intrinsic_dim - 8.407) < 0.001,
  raw$n_clusters == 6L,
  identical(raw$diagnostics$code, "intrinsic_dim_moderate")
)
reduced <- atdc(x12, pca = "mle", seed = 0)
stopifnot(reduced$pca$n_components == 2L, reduced$n_clusters == 5L)

# Figures and report are written without a display.
folder <- tempfile("atdc_report")
report(fit, folder)
stopifnot(all(c("report.html", "merge_tree.png", "prominence_path.png", "clusters.png", "labels.csv") %in%
                list.files(folder)))
unlink(folder, recursive = TRUE)

cat("atdc smoke test: OK\n")
