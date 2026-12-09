# Summary text, parameters and report files (specification, section 17).
# Exported tables use the same names, columns and number format as the
# Python package.

LANGUAGE <- "R"

package_version <- function() as.character(utils::packageVersion("atdc"))

resolution <- function(fit) {
  share <- min(3 * fit$n_graph_neighbors / fit$n_vertices, 1)
  list(share = share, rows = as.integer(ceiling(share * fit$n_samples)))
}

null_to_na <- function(v) if (is.null(v)) NA else v

#' Everything needed to repeat a fit
#'
#' The content of `parameters.json` of the report: every argument and derived
#' value, the seed, the vertex rows, versions, timings, notes and warnings.
#'
#' @param fit An object returned by [atdc()].
#' @return A named list.
#' @examples
#' fit <- atdc(load_example(), seed = 0)
#' str(parameters(fit)$estimator[1:5])
#' @export
parameters <- function(fit) {
  check_fit(fit)
  ref <- fit$reference
  pca <- fit$pca
  res <- resolution(fit)
  deps <- c("jsonlite", "RANN", "withr")
  out <- list(
    software = list(name = "ATDC", language = LANGUAGE, version = package_version(),
                    specification = spec_version(),
                    dependencies = c(list(R = paste(R.version$major, R.version$minor, sep = ".")),
                                     stats::setNames(lapply(deps, function(p) as.character(utils::packageVersion(p))),
                                                     deps))),
    arguments = fit$arguments,
    data = list(n_samples = fit$n_samples, n_features_in = fit$n_features_in, n_features = fit$n_features,
                distance = msg_text("texts", "distance")),
    estimator = list(n_neighbors = fit$n_neighbors, n_vertices = fit$n_vertices,
                     n_graph_neighbors = fit$n_graph_neighbors, dim = fit$dim, intrinsic_dim = fit$intrinsic_dim,
                     intrinsic_dim_method = msg_text("texts", "intrinsic_dim_method"), seed = fit$seed,
                     vertex_rows = fit$vertex_indices),
    threshold = list(value = fit$threshold, method = fit$threshold_method, noise_floor = fit$noise_floor),
    result = list(n_clusters = fit$n_clusters, n_peaks = fit$tree$n_peaks,
                  n_graph_components = fit$tree$n_roots,
                  cluster_sizes = tabulate(fit$labels, nbins = fit$n_clusters),
                  resolution_share = res$share, resolution_rows = res$rows),
    pca = NULL, reference = NULL,
    diagnostics = lapply(seq_len(nrow(fit$diagnostics)), function(i) as.list(fit$diagnostics[i, ])),
    timings_seconds = fit$timings
  )
  if (!is.null(pca)) {
    out$pca <- list(method = pca$method, standardize = pca$standardize, n_components = pca$n_components,
                    rank = pca$rank, n_permutations = pca$n_permutations, quantile = pca$quantile,
                    explained_variance = pca$cumulative_variance_ratio[pca$n_components],
                    elapsed_seconds = pca$elapsed)
  }
  if (!is.null(ref)) {
    out$reference <- list(floor = ref$floor, values = ref$values, n_reference = ref$n_reference, seed = ref$seed,
                          model = ref$model, elapsed_seconds = ref$elapsed)
  }
  out[c("software", "arguments", "data", "estimator", "threshold", "result", "pca", "reference", "diagnostics",
        "timings_seconds")]
}

summary_lines <- function(fit) {
  pca <- fit$pca
  ref <- fit$reference
  res <- resolution(fit)
  g <- fmt_value
  lines <- c(sprintf("ATDC %s (%s), specification %s", package_version(), LANGUAGE, spec_version()), "", "Data",
             sprintf("  rows: %d", fit$n_samples), sprintf("  input columns: %d", fit$n_features_in),
             sprintf("  feature columns (used for distances): %d", fit$n_features), "", "Preprocessing",
             sprintf("  standardize: %s", if (isTRUE(fit$arguments$standardize)) "yes" else "no"))
  if (is.null(pca)) {
    lines <- c(lines, "  pca: none")
  } else {
    lines <- c(lines, sprintf("  pca: %s, %d of %d components kept, %.1f %% of the variance", pca$method,
                              pca$n_components, pca$n_features_in,
                              100 * pca$cumulative_variance_ratio[pca$n_components]))
    if (pca$method == "parallel") {
      lines <- c(lines, sprintf("       %d column permutations, 95 %% quantile, seed %d", pca$n_permutations,
                                fit$seed))
    }
  }
  lines <- c(lines, "", "Estimator", sprintf("  vertices: %d", fit$n_vertices),
             sprintf("  n_neighbors (density): %d", fit$n_neighbors),
             sprintf("  n_graph_neighbors: %d", fit$n_graph_neighbors),
             sprintf("  distance: %s", msg_text("texts", "distance")),
             sprintf("  estimated intrinsic dimension: %s", g(fit$intrinsic_dim)),
             sprintf("  dimension in the density formula: %s (dim = %s)", g(fit$dim), format(fit$arguments$dim)),
             "", "Threshold",
             sprintf("  prominence threshold: %s (%s)", g(fit$threshold), fit$threshold_method),
             sprintf("  noise floor: %s", g(fit$noise_floor)))
  lines <- c(lines, if (!is.null(ref)) {
    sprintf("  reference floor: %s (%d samples of a %s, seed %d, %.1f s)", g(ref$floor), ref$n_reference, ref$model,
            ref$seed, ref$elapsed)
  } else {
    "  reference floor: not computed"
  })
  lines <- c(lines, "", "Clusters", sprintf("  clusters: %d", fit$n_clusters),
             paste0("  sizes (rows): ", paste(tabulate(fit$labels, nbins = fit$n_clusters), collapse = ", ")),
             sprintf("  density peaks in the tree: %d", fit$tree$n_peaks),
             sprintf("  connected components of the vertex graph: %d", fit$tree$n_roots), "", "Resolution",
             paste0("  ", msg_text("texts", "resolution", k = fit$n_graph_neighbors, m = fit$n_vertices,
                                   share = g(100 * res$share), rows = res$rows)), "", "Notes and warnings")
  d <- fit$diagnostics
  lines <- c(lines, if (nrow(d)) sprintf("  [%s] %s: %s", d$level, d$code, d$message) else "  none")
  c(lines, "", "Reproduce", sprintf("  seed: %d", fit$seed),
    "  the vertex rows and all arguments are in parameters.json of the report")
}

#' Summary of a fit
#'
#' Prints, under separate headings: the data, the preprocessing, the
#' estimator, the threshold, the clusters, the resolution of the fit, the
#' notes and warnings, and what is needed to reproduce it. The Python package
#' prints the same summary.
#'
#' @param object An object returned by [atdc()].
#' @param ... Not used.
#' @return An object of class `"summary.atdc"` (a character vector of
#'   lines) that prints itself.
#' @examples
#' summary(atdc(load_example(), seed = 0))
#' @export
summary.atdc <- function(object, ...) {
  check_fit(object)
  structure(summary_lines(object), class = "summary.atdc")
}

#' @export
print.summary.atdc <- function(x, ...) {
  cat(unclass(x), sep = "\n")
  invisible(x)
}

# A Methods paragraph that states what was computed and nothing else.
methods_text <- function(fit) {
  pca <- fit$pca
  ref <- fit$reference
  g <- fmt_value
  t <- function(code, ...) msg_text("methods", code, ...)
  out <- t("intro", version = package_version(), language = LANGUAGE, spec = spec_version())
  if (isTRUE(fit$arguments$standardize)) out <- c(out, t("standardize"))
  if (is.null(pca)) {
    out <- c(out, t("pca_none"))
  } else {
    out <- c(out, t(paste0("pca_", pca$method), q = pca$n_components, d = pca$n_features_in,
                    share = sprintf("%.1f", 100 * pca$cumulative_variance_ratio[pca$n_components]),
                    B = null_to_na(pca$n_permutations), seed = fit$seed))
  }
  n <- fit$n_samples
  m <- fit$n_vertices
  out <- c(out, if (!is.null(fit$arguments$vertices)) {
    t("vertices_given", n = n, m = m)
  } else if (m >= n) {
    t("vertices_all", n = n)
  } else {
    t("vertices_drawn", n = n, m = m, seed = fit$seed)
  })
  how <- paste0("dim_", if (is.character(fit$arguments$dim)) fit$arguments$dim else "manual")
  out <- c(out, t("density", K = fit$n_neighbors, D = g(fit$dim), dim_how = t(how), dhat = g(fit$intrinsic_dim)),
           t("tree", k = fit$n_graph_neighbors, tau = g(fit$threshold)))
  out <- c(out, if (fit$threshold_method == "reference") {
    t("threshold_reference", noise = g(fit$noise_floor), B = ref$n_reference, floor = g(ref$floor), seed = ref$seed)
  } else {
    t(paste0("threshold_", fit$threshold_method))
  })
  paste(c(out, t("labels", k = fit$n_clusters)), collapse = " ")
}

# The tables of the report (name -> data frame).
export_tables <- function(fit) {
  out <- list(peaks = fit$peaks, prominence_path = prominence_path(fit),
              labels = data.frame(row = seq_len(fit$n_samples), cluster = fit$labels), vertices = fit$vertices)
  if (!is.null(fit$pca)) out$pca <- as.data.frame(fit$pca)
  out
}

csv_column <- function(v, digits = 10L) {
  if (is.integer(v)) return(ifelse(is.na(v), "", sprintf("%d", v)))
  out <- sprintf(paste0("%.", digits, "g"), v)
  out[is.na(v)] <- ""
  out[is.infinite(v) & v > 0] <- "inf"
  out[is.infinite(v) & v < 0] <- "-inf"
  out
}

write_table <- function(table, path) {
  text <- as.data.frame(lapply(table, csv_column), stringsAsFactors = FALSE)
  utils::write.table(text, path, sep = ",", quote = FALSE, row.names = FALSE, col.names = names(table))
}

markdown_table <- function(table) {
  cells <- as.data.frame(lapply(table, csv_column, digits = 4L), stringsAsFactors = FALSE)
  rows <- apply(cells, 1L, function(r) paste0("| ", paste(r, collapse = " | "), " |"))
  c(paste0("| ", paste(names(table), collapse = " | "), " |"),
    paste0("|", paste(rep("---:", ncol(table)), collapse = "|"), "|"), rows)
}

html_escape <- function(s) gsub(">", "&gt;", gsub("<", "&lt;", gsub("&", "&amp;", s, fixed = TRUE), fixed = TRUE),
                                fixed = TRUE)

html_table <- function(table) {
  cells <- as.data.frame(lapply(table, csv_column, digits = 4L), stringsAsFactors = FALSE)
  rows <- apply(cells, 1L, function(r) paste0("<tr>", paste0("<td>", html_escape(r), "</td>", collapse = ""), "</tr>"))
  paste(c("<table>", paste0("<tr>", paste0("<th>", names(table), "</th>", collapse = ""), "</tr>"), rows, "</table>"),
        collapse = "\n")
}

#' Write the report of a fit
#'
#' Writes into `directory`, with the same names and columns as the Python
#' package: `report.md` and a self-contained `report.html` (summary, Methods
#' paragraph, the most prominent peaks, the figures), `parameters.json`
#' (everything needed to repeat the fit), `peaks.csv`, `prominence_path.csv`,
#' `labels.csv`, `vertices.csv`, `pca.csv` (with a principal component
#' step), the figures as PNG files, and `methods.md`, a Methods paragraph
#' generated from the parameters that states what was computed and nothing
#' else.
#'
#' @param fit An object returned by [atdc()].
#' @param directory Directory to write to (created if needed).
#' @param embedding Optional display coordinates for the cluster figure; see
#'   [plot_clusters()].
#' @return The path of `report.md`, invisibly.
#' @examples
#' fit <- atdc(load_example(), seed = 0)
#' out <- file.path(tempdir(), "atdc_report")
#' report(fit, out)
#' list.files(out)
#' @export
report <- function(fit, directory, embedding = NULL) {
  check_fit(fit)
  dir.create(directory, recursive = TRUE, showWarnings = FALSE)
  path <- function(name) file.path(directory, name)
  writeLines(jsonlite::toJSON(parameters(fit), auto_unbox = TRUE, digits = NA, null = "null", na = "null",
                              pretty = TRUE), path("parameters.json"))
  tables <- export_tables(fit)
  for (name in names(tables)) write_table(tables[[name]], path(paste0(name, ".csv")))
  figures <- list(merge_tree = list(function() plot_tree(fit), 6.4, 4.4),
                  prominence_path = list(function() plot_path(fit), 6.4, 4.4),
                  clusters = list(function() plot_clusters(fit, embedding = embedding), 5.6, 5.0))
  if (!is.null(fit$pca)) figures$pca <- list(function() plot_pca(fit), 6.4, if (fit$pca$method == "mle") 5.6 else 4.4)
  for (name in names(figures)) {
    grDevices::png(path(paste0(name, ".png")), width = figures[[name]][[2L]], height = figures[[name]][[3L]],
                   units = "in", res = 150)
    tryCatch(figures[[name]][[1L]](), finally = grDevices::dev.off())
  }
  methods <- methods_text(fit)
  writeLines(methods, path("methods.md"))
  summary <- summary_lines(fit)
  floor <- min(fit$threshold, fit$noise_floor)
  top <- utils::head(fit$peaks[fit$peaks$prominence >= floor, , drop = FALSE], 30L)
  names <- names(figures)
  md <- c("# ATDC report", "", "## Summary", "", "```", summary, "```", "", "## Methods", "", methods, "",
          "## Density peaks", "",
          sprintf("Peaks with a prominence of at least %s (at most 30; all peaks are in `peaks.csv`).",
                  fmt_value(floor)), "", markdown_table(top), "", "## Figures", "",
          sprintf("![%s](%s.png)\n", names, names), "## Files", "",
          paste0("`parameters.json`, `peaks.csv`, `prominence_path.csv`, `labels.csv`, `vertices.csv`",
                 if (!is.null(fit$pca)) ", `pca.csv`" else "", ", `methods.md`, ",
                 paste0("`", names, ".png`", collapse = ", "), "."))
  writeLines(md, path("report.md"))
  images <- vapply(names, function(name) {
    file <- path(paste0(name, ".png"))
    sprintf('<figure><img alt="%s" src="data:image/png;base64,%s"></figure>', name,
            jsonlite::base64_enc(readBin(file, "raw", file.size(file))))
  }, "")
  page <- c("<!DOCTYPE html>", '<html lang="en"><head><meta charset="utf-8"><title>ATDC report</title>',
            paste0("<style>body{font-family:sans-serif;max-width:60em;margin:2em auto;padding:0 1em;line-height:1.45}",
                   "pre{background:#f4f4f4;padding:1em;overflow-x:auto}table{border-collapse:collapse;font-size:90%}",
                   "td,th{border:1px solid #ccc;padding:.25em .6em;text-align:right}img{max-width:100%}</style></head>"),
            "<body><h1>ATDC report</h1>", "<h2>Summary</h2>",
            paste0("<pre>", html_escape(paste(summary, collapse = "\n")), "</pre>"), "<h2>Methods</h2>",
            paste0("<p>", html_escape(methods), "</p>"), "<h2>Density peaks</h2>", html_table(top),
            "<h2>Figures</h2>", images, "</body></html>")
  writeLines(page, path("report.html"))
  invisible(path("report.md"))
}
