# ATDC-r

**ATDC (A Toolkit for Density Clustering)** — R package `atdc`.

ATDC estimates the *density cluster tree* of a data set from a uniform
subsample and gives the tools to read it: which density peaks exist, how
prominent each one is, at which pass two groups join, and how the partition
changes when the prominence threshold moves. The Python package
[ATDC-py](https://github.com/dsc-chiba-u/ATDC-py) implements the same
specification and gives the same results.

> Status: under development (version 0.9.0, not yet on CRAN). The
> specification is `inst/spec/specification.md`.

```r
library(atdc)

x <- load_example()                  # 3000 rows, 2 columns
fit <- atdc(x, seed = 0)

fit$n_clusters                       # 5
fit$labels                           # cluster of every row
fit$peaks                            # density peaks: height, saddle, prominence
plot_tree(fit)                       # which groups join at which pass
plot_path(fit)                       # number of clusters against the threshold
plot_clusters(fit)
summary(fit)
report(fit, "atdc_report")           # tables, figures, parameters, Methods paragraph
```

Nothing in the estimator is a new method: the tree and the partition rule
are those of ToMATo (Chazal et al. 2013), the density of a subsample against
all rows is the idea of DBSCAN++ (Jang & Jiang 2019). What the package adds
is the combination — the same analysis in R and Python, fast on large tables,
with the diagnostics and the stated limits in one place.

Development install:

```r
# install.packages("remotes")
remotes::install_github("dsc-chiba-u/ATDC-r")
```

License: MIT.
