## Submission

This is a new submission.

## Test environments

* local: Linux (Ubuntu), R 4.5.3
* GitHub Actions: ubuntu-latest (R devel, release, oldrel-1), macos-latest (R release),
  windows-latest (R release)

## R CMD check results

0 errors | 0 warnings | 1 note

* checking CRAN incoming feasibility ... NOTE: New submission.

## Notes for the reviewers

* The package has no compiled code and does not write outside the session's temporary directory in
  examples, tests or vignettes. `report()` writes only to the directory given by the user.
* Functions that take a `seed` evaluate their random draws with `withr::with_seed()`; the state of the
  user's random number generator is restored.
* The file `inst/spec/specification.md` is the specification that this package and the Python package
  of the same name implement; `tests/testthat/conformance/` holds the test data shared by the two.
