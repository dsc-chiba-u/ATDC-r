# Renders the vignettes of the R package from the shared guide sources.
#
# guide/*.md is written once for both languages (the same files are in
# ATDC-py): prose, a `python` and an `r` code block for every step, and
# markers. This script keeps the R side and writes vignettes/*.Rmd; knitr
# runs the code when the vignettes are built, so the published pages show
# real output.
#
#   ```r             becomes a chunk that is run
#   ```r no-run      becomes a chunk that is shown, not run
#   ```python ...    dropped
#   <!-- output -->, <!-- figure: NAME -->     dropped (knitr shows output and figures itself)
#   <!-- r --> ... <!-- /r -->   kept;   <!-- python --> ... <!-- /python -->   dropped
#
# usage: Rscript tools/render_guide.R        (from the package directory)

vignette_name <- function(source) if (source == "quickstart.md") "atdc.Rmd" else sub("\\.md$", ".Rmd", source)

render <- function(path) {
  lines <- readLines(path, encoding = "UTF-8")
  title <- sub("^# ", "", lines[grepl("^# ", lines)][1])
  out <- c("---", sprintf('title: "%s"', title), "output: rmarkdown::html_vignette", "vignette: >",
           sprintf("  %%\\VignetteIndexEntry{%s}", title), "  %\\VignetteEngine{knitr::rmarkdown}",
           "  %\\VignetteEncoding{UTF-8}", "---", "",
           sprintf("<!-- Generated from guide/%s by tools/render_guide.R. Edit the source, not this file. -->",
                   basename(path)), "",
           "```{r, include = FALSE}",
           'knitr::opts_chunk$set(collapse = TRUE, comment = "#>", fig.width = 6.4, fig.height = 4.4, dpi = 96,',
           '                      out.width = "100%")', "options(width = 100)", "```", "")
  i <- 1L
  skipping <- FALSE
  chunk <- 0L
  while (i <= length(lines)) {
    line <- lines[i]
    key <- trimws(line)
    if (grepl("^<!-- /?(python|r) -->$", key)) {
      skipping <- key == "<!-- python -->"
      i <- i + 1L
      next
    }
    if (skipping || grepl("^# ", line) || key == "<!-- output -->" || grepl("^<!-- figure: ", key)) {
      i <- i + 1L
      next
    }
    if (grepl("^```(python|r)( no-run)?$", key)) {
      end <- i + which(trimws(lines[(i + 1L):length(lines)]) == "```")[1]
      if (startsWith(key, "```r")) {
        chunk <- chunk + 1L
        code <- lines[(i + 1L):(end - 1L)]
        square <- any(grepl("plot_clusters", code))
        options <- c(if (grepl("no-run", key)) "eval = FALSE", if (square) "fig.width = 5.6, fig.height = 5")
        out <- c(out, sprintf("```{r%s}", if (length(options)) paste0(", ", paste(options, collapse = ", ")) else ""),
                 code, "```")
      }
      i <- end + 1L
      next
    }
    # links between the pages of the guide point to the built vignettes
    line <- gsub("\\(quickstart\\.md\\)", "(atdc.html)", line)
    line <- gsub("\\(([a-z-]+)\\.md\\)", "(\\1.html)", line)
    out <- c(out, line)
    i <- i + 1L
  }
  text <- paste(out, collapse = "\n")
  text <- gsub("\n{3,}", "\n\n", text)
  paste0(sub("\n+$", "", text), "\n")
}

for (path in sort(list.files("guide", pattern = "\\.md$", full.names = TRUE))) {
  target <- file.path("vignettes", vignette_name(basename(path)))
  writeLines(render(path), target, sep = "", useBytes = TRUE)
  message("wrote ", target)
}
