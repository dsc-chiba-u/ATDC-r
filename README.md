# ATDC-r

<!-- badges: start -->
[![CRAN status](https://www.r-pkg.org/badges/version/atdc)](https://CRAN.R-project.org/package=atdc)
[![R-CMD-check](https://github.com/dsc-chiba-u/ATDC-r/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/dsc-chiba-u/ATDC-r/actions/workflows/R-CMD-check.yaml)
[![DockerHub/GHCR](https://github.com/dsc-chiba-u/ATDC-r/actions/workflows/build_test_push.yml/badge.svg)](https://github.com/dsc-chiba-u/ATDC-r/actions/workflows/build_test_push.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://github.com/dsc-chiba-u/ATDC-r/blob/main/LICENSE.md)
<!-- badges: end -->

**ATDC (A Toolkit for Density Clustering)** — R package `atdc`.

ATDC estimates the *density cluster tree* of a table of numbers and gives
you the tools to read it: which density peaks exist, how prominent each one
is, at which pass two groups join, and how the partition changes when the
threshold moves. It is fast on large tables (the tree is built on a uniform
subsample, with densities estimated against all rows), it does not need the
number of clusters in advance, and it says when its result should not be
trusted. The Python package [ATDC-py](https://github.com/dsc-chiba-u/ATDC-py)
implements the same specification and returns the same results.

## Install

```r
install.packages("atdc")
```

Version 0.9.1 is the first release. Until it has appeared on CRAN (the badge
above shows the released version), and for the development version, install
from GitHub:

```r
# install.packages("remotes")
remotes::install_github("dsc-chiba-u/ATDC-r")
```

R 4.1 or later; imports RANN, jsonlite and withr. No compiler and no Python
are needed. Details: `vignette("install", package = "atdc")`.

### Docker

A container image with R, `atdc` and its dependencies is published to two
registries (the same image under two names): `ghcr.io/dsc-chiba-u/atdc-r`
(GitHub Container Registry) and `koki/atdc-r` (Docker Hub). Tags: `latest`
(the most recent successful build of the `main` branch), the short commit SHA
of every published build, and `X.Y.Z` and `X.Y` for a release tag `vX.Y.Z`.

```sh
docker pull ghcr.io/dsc-chiba-u/atdc-r:latest            # or: koki/atdc-r:latest

# processor, linear algebra library, and the example analyses compared with the documented results
docker run --rm ghcr.io/dsc-chiba-u/atdc-r Rscript /opt/atdc/smoke-test.R

# interactive R
docker run --rm -it ghcr.io/dsc-chiba-u/atdc-r

# your own script on your own data (the working directory is /work)
docker run --rm -v "$PWD":/work ghcr.io/dsc-chiba-u/atdc-r Rscript analysis.R
```

The image is based on `rocker/r-ver` (a pinned R release). Its build installs
the package, runs the full test suite and the smoke test inside the image,
and fails if one of them fails. To build it yourself:
`docker build -t atdc-r .` The Python package has an image of its own,
`ghcr.io/dsc-chiba-u/atdc-py`, whose smoke test checks the same numbers.

## Quick start

```r
library(atdc)

x <- load_example()                  # 3000 rows, 2 columns, five groups
fit <- atdc(x, seed = 0)

fit$n_clusters                       # 5
labels <- fit$labels                 # cluster of every row, from 1

plot_tree(fit)                       # which groups join at which pass
plot_path(fit)                       # number of clusters against the threshold
plot_clusters(fit)                   # the rows, coloured by cluster
summary(fit)                         # data, settings, clusters, notes and warnings
report(fit, "atdc_report")           # tables, figures, parameters, Methods paragraph
```

| Merge tree | Prominence path | Clusters |
|---|---|---|
| ![merge tree](man/figures/quickstart_tree.png) | ![prominence path](man/figures/quickstart_path.png) | ![clusters](man/figures/quickstart_clusters.png) |

The tree is estimated once; other partitions are read from it:

```r
two <- get_labels(fit, n_clusters = 2)        # a coarser partition of the same tree
fine <- get_labels(fit, threshold = 0.3)      # or any prominence threshold
cut_table(fit)                                # which clusters are united when the partition gets coarser
head(fit$peaks)                               # every density peak: height, saddle, prominence, parent
```

For data with many columns:

```r
x12 <- load_example("noisy")                  # the same groups plus ten columns of noise, rotated

raw <- atdc(x12, seed = 0)
round(raw$intrinsic_dim, 1)                   # 8.4: a note about the dimension is recorded
raw$diagnostics$code                          # intrinsic_dim_moderate

calibrated <- atdc(x12, threshold = "reference", seed = 0)   # threshold calibrated on a Gaussian reference
reduced <- atdc(x12, pca = "mle", seed = 0)                  # principal components, number chosen by evidence
c(reduced$pca$n_components, reduced$n_clusters)              # 2 5
```

## The interface in one place

```r
atdc(
  x,
  n_neighbors = NULL,          # neighbours of the density estimate; default min(100, max(10, n %/% 20))
  n_vertices = NULL,           # rows used as vertices of the tree; default min(n, 4000)
  n_graph_neighbors = 10,      # neighbours of the vertex graph
  dim = "auto",                # dimension in the density formula: "auto", "ambient" or a number
  threshold = "noise_floor",   # "noise_floor", "reference" or a positive number (prominence)
  n_clusters = NULL,           # alternatively: the number of clusters to report
  pca = "none",                # "none", "parallel", "mle" or "manual"; never applied unless asked
  n_components = NULL,         # only with pca = "manual"
  standardize = FALSE,         # divide every column by its standard deviation
  n_permutations = 20,         # null draws of pca = "parallel"
  n_reference = 10,            # reference samples of threshold = "reference"
  vertices = NULL,             # explicit vertex rows (to repeat a fit, also one made in Python)
  seed = NULL                  # integer seed; with NULL, set.seed() works as usual
)
```

The result is a list of class `"atdc"`: `labels`, `n_clusters`, `threshold`,
`peaks`, `vertices`, `tree`, `intrinsic_dim`, `diagnostics`, `pca`,
`reference`, `seed`. Functions: `get_labels()`, `predict()`,
`prominence_path()`, `cut_table()`, `reference_floor()`, `stability_path()`,
`compare_labels()`, `plot_tree()`, `plot_path()`, `plot_clusters()`,
`plot_pca()`, `summary()`, `report()`. Errors are conditions of class
`atdc_error` with a `code`; warnings are of class `atdc_warning`.

## Documentation

Vignettes (`browseVignettes("atdc")`):

* Installation — `vignette("install", package = "atdc")`
* Quick start — `vignette("atdc")`
* Reading the merge tree and the prominence path —
  `vignette("reading-the-tree", package = "atdc")`
* High-dimensional data: the dimension diagnostic, the reference threshold,
  the four PCA modes — `vignette("high-dimension", package = "atdc")`
* When to use ATDC, and when not — `vignette("when-to-use", package = "atdc")`
* R and Python side by side — `vignette("r-python", package = "atdc")`

The specification shared with the Python package is installed with the
package: `system.file("spec", "specification.md", package = "atdc")`.

## What ATDC is, and is not

* **Not a new method.** The tree and the partition rule are those of ToMATo
  (Chazal, Guibas, Oudot, Skraba 2013); estimating the density of a subsample
  against all rows is the idea of DBSCAN++ (Jang & Jiang 2019); the number of
  principal components is chosen by parallel analysis or by Minka's evidence;
  the reference threshold applies the idea of the gap statistic to
  prominences. The contribution is the combination: the same analysis in R
  and Python from one specification, fast on large tables, with the tree,
  the diagnostics and the limits in one place.
* **A density tree, not k-means.** A cluster is a density peak that stands
  out from its surroundings. ATDC does not try to reproduce a k-means
  partition and is not a validator of one.
* **Limited to what a density estimate can do.** It needs about a thousand
  rows or more, finds groups down to about 1 % of the rows at the default
  settings, and loses reliability above an intrinsic dimension of about ten.
  It tells you when that happens. See the vignette "When to use ATDC, and
  when not".
* **Fast for a density tree, not faster than k-means.** On one core, a
  million rows took 44 s in ten columns and 95 s in fifty (the Python package:
  23 s and 47 s); k-means with the number of clusters given needed 3 s and
  8 s. For 100 000 rows in fifty columns ATDC needed 12 s, ToMATo on all rows
  22 minutes and HDBSCAN 7 minutes.

## Development

```sh
Rscript -e 'roxygen2::roxygenise(".")'      # man/ and NAMESPACE are generated
Rscript tools/render_guide.R                # vignettes/ are generated from guide/
R CMD build . && R CMD check --as-cran atdc_*.tar.gz
```

`guide/`, the specification and the conformance data are shared with
ATDC-py; `tools/check_sync.sh` verifies that they are identical.

Benchmarks and the record of the measurements quoted here are in a separate
repository: <https://github.com/dsc-chiba-u/ATDC-experiments>.

## Citation

A software paper is in preparation. Until it appears, please cite this
repository (`citation("atdc")`).

## License

MIT — see [LICENSE.md](https://github.com/dsc-chiba-u/ATDC-r/blob/main/LICENSE.md).
