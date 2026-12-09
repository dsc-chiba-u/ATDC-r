# The numerical library underneath the package.
#
# These tests do not exercise atdc. They compare the matrix products that the
# exact matrix search relies on with sums that do not go through the BLAS. If
# one of them fails, the R installation is at fault - for example a BLAS that
# miscomputes products on this processor - and failures of other tests follow
# from it; report sessionInfo() and extSoftVersion()[["BLAS"]].
# (The BLAS bundled with NumPy 1.23 returned wrong products on a recent Intel
# server processor in the continuous integration of the Python package,
# December 2026. R uses the BLAS it is linked to, not that one.)

test_that("matrix products agree with plain sums", {
  shapes <- list(c(60, 500, 3), c(250, 400, 8), c(500, 500, 12), c(100, 2000, 30), c(7, 5000, 50),
                 c(2, 300, 2), c(300, 300, 9))
  for (shape in shapes) {
    m <- shape[1]
    n <- shape[2]
    d <- shape[3]
    q <- withr::with_seed(sum(shape), matrix(stats::rnorm(m * d), m, d))
    x <- withr::with_seed(sum(shape) + 1, matrix(stats::rnorm(n * d), n, d))
    plain <- matrix(0, m, n)
    for (k in seq_len(d)) plain <- plain + rep(q[, k], times = n) * rep(x[, k], each = m)
    label <- paste(shape, collapse = " x ")
    expect_lt(max(abs(tcrossprod(q, x) - plain)), 1e-10, label = paste("tcrossprod", label))
    expect_lt(max(abs(q %*% t(x) - plain)), 1e-10, label = paste("%*%", label))
    head <- seq_len(min(n, 50))
    expect_lt(max(abs(rowSums(x[head, , drop = FALSE]^2) - diag(tcrossprod(x[head, , drop = FALSE])))), 1e-10,
              label = paste("squared norms", label))
  }
})
