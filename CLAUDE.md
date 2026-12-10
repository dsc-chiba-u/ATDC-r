# CLAUDE.md — ATDC-r

## What this repository is

The R package `atdc` (ATDC, A Toolkit for Density Clustering). Its twin is
the Python package in `../ATDC-py`. Both implement **one specification**,
`inst/spec/specification.md` (version 1.0), and must give the same results.
Research record and benchmarks are in `../ATDC-experiments`, not here.

## Rules

- **The specification decides.** A behaviour that the specification does not
  describe is added to the specification first, in both repositories.
- The following files are **byte-identical** in the two repositories;
  `tools/check_sync.sh
tools/cross_language.sh PYTHON Rscript                    # same analyses in both languages: report files must be identical` verifies it.
  - `inst/spec/*` ↔ `ATDC-py/src/atdc/spec/*` (specification, `messages.json`)
  - `tests/testthat/conformance/*.json` ↔ `ATDC-py/tests/conformance/*.json`
    (written by `ATDC-py/tools/make_conformance.py`; never edited by hand)
  - `inst/extdata/*.csv` ↔ `ATDC-py/src/atdc/data/*.csv`
- Every message shown to the user comes from `messages.json` (same wording
  in Python) through `msg_text()`, `atdc_abort()`, `diag_warn()`,
  `diag_note()`. Their formal arguments start with a dot on purpose: a
  placeholder such as `k` or `d` must not be partially matched to them.
- Neither package is a port of the other. Argument names, defaults and the
  meaning of every result are the same as in Python; the seed is `seed`
  (with `NULL` one integer is drawn from the session generator, so
  `set.seed()` works; a given seed leaves the session generator untouched).
  Counts are stored as integers so that messages print them as integers.
- Nothing in the estimator is a new method. Never write otherwise. Never
  call a selected number of components "optimal for clustering", and never
  describe the reference threshold as a guarantee for unimodal
  distributions.
- PCA modes are exactly `none` (default), `parallel`, `mle`, `manual`.
- Base graphics only; no compiled code; Imports are RANN, jsonlite, withr and
  base packages. The package must not need Python.

## Commands

```sh
export PATH=../ATDC-experiments/.conda-env-r/bin:$PATH    # the R of this project family
Rscript -e 'roxygen2::roxygenise(".")'                    # man/ and NAMESPACE are generated
R CMD INSTALL --no-test-load .
Rscript -e 'testthat::test_local(".")'
R CMD build . && R CMD check --as-cran --no-manual atdc_*.tar.gz
tools/check_sync.sh
```

## Layout

`R/`: `atdc.R` (estimator, accessors, reference floor, predict), `tree.R`,
`neighbors.R`, `density.R`, `pca.R`, `stability.R`, `plots.R`, `report.R`,
`validate.R`, `messages.R`, `data.R`. `tests/testthat/`: one file per layer
of the specification's section 18 plus functional tests.

## Release and container image

- The version is in `DESCRIPTION`, `CITATION.cff` and the README. The two
  packages carry the same version number.
- CRAN: build with `R CMD build .`, check with `R CMD check --as-cran`, and
  submit the tarball through <https://cran.r-project.org/submit.html>. The
  submission is the maintainer's: CRAN sends a confirmation message to the
  address in `DESCRIPTION`. `cran-comments.md` is the text for the form.
  Links in the README to files outside the source package must be absolute
  URLs (CRAN rejects relative ones); the figures under `man/figures/` are
  the exception.
- Until CRAN has accepted a version, changes that CRAN asks for are made
  within the same version number and the tarball is submitted again; the
  number is raised only after a version has been published.
- CRAN's automatic pre-test rejects a new submission for any NOTE besides
  "New submission". The first submission of 0.9.1 was rejected for an
  unqualified `predict()` inside `predict.atdc` ("no visible global function
  definition"). Two checks had failed to show it: the local R had no
  'codetools' (without it `R CMD check` skips the analysis of the code and
  prints OK), and the workflow passed with the NOTE in its log. Since then
  'codetools' is part of the R environment and `R-CMD-check.yaml` fails on a
  NOTE (`error-on: '"note"'`). Functions of 'stats', 'utils', 'graphics' and
  'grDevices' are always called with their namespace, generics included.
  Before a tarball is handed over, read the `Status:` line of every platform
  in the workflow log, not only the colour of the run.
- A tag `vX.Y.Z` with a GitHub Release is set when CRAN has accepted that
  version (a request for changes would otherwise leave a tag that is not the
  CRAN version). Zenodo archives the release (integration enabled by the
  owner); the DOI goes into the README badge and `CITATION.cff` afterwards.
  `CITATION.cff` supplies the metadata of the record: keep it valid.
- `build_test_push.yml` publishes the image of every push to `main` as
  `latest` and by short commit SHA to `ghcr.io/dsc-chiba-u/atdc-r` and
  `koki/atdc-r` (secrets `DOCKER_USERNAME`, `DOCKER_PASSWORD`), and `X.Y.Z`,
  `X.Y` for a tag; pull requests only build and test. The build runs the
  test suite and `docker/smoke-test.R` inside the image; the Python image
  checks the same numbers in its smoke test, so change them together.
