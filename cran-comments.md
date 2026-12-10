## Resubmission

This is a resubmission of a new package (first release, version 0.9.1). The first submission did not
pass the automatic pre-tests.

* NOTE "predict.atdc: no visible global function definition for 'predict'": the call is now
  `stats::predict()`. 'stats' was already in Imports. This is the only change to the package.
* "Possibly misspelled words in DESCRIPTION" (Chazal, Guibas, Oudot, Skraba, Jang, Jiang): these are
  the names of the authors of the two papers cited in the Description.

## Test environments

* local: Linux (Ubuntu), R 4.5.3
* GitHub Actions: ubuntu-latest (R devel, R 4.6.2, R 4.5.3), macos-latest (R 4.6.2),
  windows-latest (R 4.6.2)
* Docker image rocker/r-ver:4.6.2: the installed package with its full test suite

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE: New submission.

## Notes for the reviewers

* The package has no compiled code and does not write outside the session's temporary directory in
  examples, tests or vignettes. `report()` writes only to the directory given by the user.
* Functions that take a `seed` evaluate their random draws with `withr::with_seed()`; the state of the
  user's random number generator is restored. Plot functions restore `par()` on exit.
* The package itself runs on one core. In the pre-tests of the first submission the tests took 45 s
  (Debian) and 115 s (Windows), the vignettes 17 s and 36 s.
* The methods are existing ones and are cited in the Description (the tree and the partition rule of
  'ToMATo', the subsample density of 'DBSCAN++'); the package does not claim a new method.
* The file `inst/spec/specification.md` is the specification that this package and the Python package
  of the same name implement; `tests/testthat/conformance/` holds the test data shared by the two.
  The R package does not need Python.
* The README mentions a container image; it is built from this package and is not needed to use it.
