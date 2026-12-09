#' Example data shipped with the package
#'
#' The same files are shipped with the Python package, so that an example
#' gives the same result in both languages.
#'
#' * `"hierarchy"`: 3000 rows in 2 columns; five Gaussian groups, three close
#'   to one another and two more far from them, of unequal size.
#' * `"noisy"`: the same rows with ten columns of Gaussian noise appended and
#'   all twelve columns rotated, so that every column mixes structure and
#'   noise.
#'
#' @param name `"hierarchy"` or `"noisy"`.
#' @param return_labels Also return the mixture component (1-5) that
#'   generated each row. Components are not density clusters by definition;
#'   in these data the two coincide up to the overlap of neighbouring groups.
#' @return A numeric matrix, or with `return_labels = TRUE` a list with `x`
#'   and `labels`.
#' @examples
#' x <- load_example()
#' dim(x)
#' str(load_example("noisy", return_labels = TRUE))
#' @export
load_example <- function(name = "hierarchy", return_labels = FALSE) {
  files <- c(hierarchy = "example_hierarchy.csv", noisy = "example_noisy.csv")
  if (!is.character(name) || length(name) != 1L || !name %in% names(files)) {
    atdc_abort("bad_argument", name = "name", problem = 'must be "hierarchy" or "noisy"')
  }
  dir <- system.file("extdata", package = "atdc")
  x <- unname(as.matrix(utils::read.csv(file.path(dir, files[[name]]))))
  if (!return_labels) return(x)
  list(x = x, labels = utils::read.csv(file.path(dir, "example_labels.csv"))$component)
}
