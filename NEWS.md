# atdc 0.9.1 (unreleased)

* The exact matrix search for the densities (many columns, where the k-d
  tree is not used) reads the table once, in blocks of rows, instead of once
  per block of queries. In 50 columns a fit of 100 000 rows takes 12 s
  instead of 20 s and a fit of a million rows 95 s instead of 199 s on one
  core (the density step 5 s instead of 13 s, and 33 s instead of 140 s);
  small tables gain about a fifth. Peak memory is up to 0.2 GB higher.
  Results are unchanged: the same neighbours are found.
* A test compares matrix products with sums that do not go through the BLAS,
  so that a faulty linear algebra library is recognised as such (the BLAS
  bundled with NumPy 1.23 was found to return wrong products on a recent
  Intel processor; R uses the BLAS it is linked to).
* Container image (`Dockerfile`, `docker/smoke-test.R`), published to GHCR
  (`ghcr.io/dsc-chiba-u/atdc-r`) and Docker Hub (`koki/atdc-r`); its build
  runs the test suite and a smoke test inside the image. Not part of the
  package on CRAN.

# atdc 0.9.0 (unreleased)

First implementation of the common specification 1.0: uniform subsample
density cluster tree, prominence path, cut table, noise floor and reference
threshold, intrinsic-dimension diagnostic, principal component step with four
modes (none, parallel, mle, manual), stability path, plots, report.
