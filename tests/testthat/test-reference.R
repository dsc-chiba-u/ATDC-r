# Reference floor with given reference samples (specification 10.2 and 18).

test_that("the reference floor agrees with the conformance data", {
  for (case in load_cases("reference")) {
    ex <- case$expected
    fit <- quiet(do.call(atdc, c(list(as_matrix(case$X)), case$arguments)))
    expect_lt(abs(fit$dim / ex$dim - 1), 1e-9, label = case$name)
    ref <- reference_floor(fit, samples = lapply(case$samples, as_matrix))
    expect_lt(max(abs(ref$values - unlist(ex$values))), 1e-9, label = case$name)
    expect_lt(max(abs(c(ref$floor, ref$threshold, ref$noise_floor) -
                        c(ex$floor, ex$threshold, ex$noise_floor))), 1e-9, label = case$name)
    own <- reference_floor(fit, n_reference = 2, seed = 0)
    expect_lt(max(abs(own$eigenvalues / unlist(ex$eigenvalues) - 1)), 1e-10, label = case$name)
  }
})
