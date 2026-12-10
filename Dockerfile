# syntax=docker/dockerfile:1
#
# atdc-r: the R package `atdc` (ATDC, A Toolkit for Density Clustering)
# installed on a pinned R release. The image is built and published by
# .github/workflows/build_test_push.yml to
#   ghcr.io/dsc-chiba-u/atdc-r  and  docker.io/koki/atdc-r
#
# Build-time checks (the build fails if one of them fails):
#   1. the package installs with its Imports,
#   2. the full testthat suite passes inside the image (it includes a test of
#      the linear algebra library and the conformance data shared with the
#      Python package),
#   3. docker/smoke-test.R runs the example analyses and compares them with
#      the documented results.
#
# atdc has no Bioconductor dependency and no compiled code, so a plain
# rocker/r-ver image is used. rocker/r-ver serves binary packages from the
# Posit Package Manager, which keeps the build fast.
ARG R_VERSION=4.6.2
FROM rocker/r-ver:${R_VERSION}

LABEL org.opencontainers.image.title="atdc-r" \
      org.opencontainers.image.description="R package atdc: ATDC (A Toolkit for Density Clustering)" \
      org.opencontainers.image.source="https://github.com/dsc-chiba-u/ATDC-r" \
      org.opencontainers.image.licenses="MIT"

# Imports of DESCRIPTION, plus the Suggests needed for the test suite and the
# VignetteBuilder (knitr and rmarkdown, so that R CMD build accepts the
# package; vignettes are not built). `install2.r` ships with rocker images.
RUN install2.r --error --skipinstalled --ncpus -1 \
      remotes \
      RANN jsonlite withr \
      testthat knitr rmarkdown \
    && rm -rf /tmp/downloaded_packages /tmp/Rtmp*

# The smoke test stays in the image, so that it can be repeated on the machine
# on which the container runs (the linear algebra library chooses its code by
# processor, so a check at build time says nothing about another one).
COPY docker/smoke-test.R /opt/atdc/smoke-test.R

# Install the package from the build context (see .dockerignore) with its
# tests, then run the tests and the smoke test. Everything temporary is
# removed afterwards, so the image carries only the installed library.
COPY . /tmp/atdc
WORKDIR /tmp/atdc-check
RUN R -q -e "remotes::install_local('/tmp/atdc', dependencies = NA, upgrade = 'never', force = TRUE, build_vignettes = FALSE, INSTALL_opts = '--install-tests')" \
 && R -q -e "status <- tools::testInstalledPackage('atdc', types = 'tests'); fails <- Sys.glob('atdc-tests/*.Rout.fail'); if (length(fails)) writeLines(readLines(fails[1])); quit(status = as.integer(status != 0L))" \
 && Rscript /opt/atdc/smoke-test.R \
 && rm -rf /tmp/atdc /tmp/atdc-check /tmp/Rtmp*

WORKDIR /work
CMD ["R"]
