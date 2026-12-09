# Errors, warnings and notes with the wording of the common specification.
# The texts are read from inst/spec/messages.json, the file that the Python
# package ships as well, so that both languages say the same thing
# (specification, section 19).

.atdc_state <- new.env(parent = emptyenv())

spec_messages <- function() {
  if (is.null(.atdc_state$messages)) {
    path <- system.file("spec", "messages.json", package = "atdc")
    .atdc_state$messages <- jsonlite::fromJSON(path, simplifyVector = FALSE)
  }
  .atdc_state$messages
}

#' Version of the common specification implemented by this package
#'
#' The R package and the Python package `atdc` implement the same
#' specification; the file is installed with the package
#' (`system.file("spec", "specification.md", package = "atdc")`).
#'
#' @return A character string, for example `"1.0"`.
#' @examples
#' spec_version()
#' @export
spec_version <- function() spec_messages()$specification_version

# Numbers as in the message table: three significant digits (C format %.3g),
# integers as integers.
fmt_value <- function(value) {
  if (is.null(value)) return("NULL")
  if (length(value) != 1L) return(paste(vapply(value, fmt_value, ""), collapse = ", "))
  if (is.character(value)) return(value)
  if (is.logical(value)) return(if (isTRUE(value)) "true" else "false")
  if (is.na(value)) return("nan")
  if (is.integer(value)) return(sprintf("%d", value))
  if (is.infinite(value)) return(if (value > 0) "inf" else "-inf")
  sprintf("%.3g", value)
}

# The formal arguments start with a dot so that a placeholder such as `k` or
# `d` is never matched to them by partial matching.
msg_text <- function(.kind, .code, ...) {
  out <- spec_messages()[[.kind]][[.code]]
  if (is.null(out)) stop("unknown message ", .kind, "/", .code, call. = FALSE)
  values <- list(...)
  for (name in names(values)) {
    out <- gsub(paste0("{", name, "}"), fmt_value(values[[name]]), out, fixed = TRUE)
  }
  out
}

atdc_abort <- function(.code, ..., class = NULL, data = list()) {
  cond <- structure(
    class = c(class, paste0("atdc_error_", .code), "atdc_error", "error", "condition"),
    c(list(message = msg_text("errors", .code, ...), call = NULL, code = .code), data)
  )
  stop(cond)
}

# Collector of the notes and warnings of one fit, kept apart from the results.
new_diagnostics <- function() {
  diag <- new.env(parent = emptyenv())
  diag$items <- data.frame(level = character(), code = character(), message = character(),
                           stringsAsFactors = FALSE)
  diag
}

diag_add <- function(diag, level, code, message) {
  diag$items[nrow(diag$items) + 1L, ] <- list(level, code, message)
  invisible(diag)
}

diag_warn <- function(.diag, .code, ...) {
  message <- msg_text("warnings", .code, ...)
  if (!is.null(.diag)) diag_add(.diag, "warning", .code, message)
  warning(structure(class = c(paste0("atdc_warning_", .code), "atdc_warning", "warning", "condition"),
                    list(message = message, call = NULL, code = .code)))
}

diag_note <- function(.diag, .code, ...) {
  diag_add(.diag, "note", .code, msg_text("notes", .code, ...))
}
