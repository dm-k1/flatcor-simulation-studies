# ---
# repo: dm-k1/dmk
# file: standalone-dmk-missing-functions.R
# version: 0.8.0
# last-updated: 2026-12-26
# license: https://opensource.org/license/mit
# imports: [cli, codetools]
# ---
#
# Copyright (c) 2026 D.M. Kloppenburg. MIT licence: keep this notice in copies.
#
# Copy into a project with
# usethis::use_standalone("dm-k1/dmk", "dmk-missing-functions"), or download the
# file into a script folder and source() it.
#
# ## Changelog
#
# 2026-12-26:
# * First release: missing_functions().
#
# nocov start

missing_functions <- function(files, packages = character()) {
  if (!is.character(files) || length(files) == 0) {
    cli::cli_abort("{.arg files} must be the paths of one or more R files.")
  }
  code <- lapply(files, function(file) {
    as.list(parse(file, keep.source = FALSE, encoding = "UTF-8"))
  })

  # Every call inside `e` to one of the functions in `names`
  calls_to <- function(e, names) {
    if (!is.call(e) && !is.expression(e) && !is.pairlist(e) && !is.list(e)) {
      return(list())
    }
    head <- if (is.call(e)) e[[1]]
    found <- if (is.name(head) && as.character(head) %in% names) list(e)
    # an empty argument, as in x[1, ], is the empty name
    parts <- Filter(function(part) !identical(part, quote(expr = )), as.list(e))
    c(found, unlist(lapply(unname(parts), calls_to, names), recursive = FALSE))
  }

  # The functions a script can use: those of the packages it attaches, of R's
  # default packages, and those the files make themselves
  attaching <- Filter(
    function(e) length(e) == 2 && (is.name(e[[2]]) || is.character(e[[2]])),
    calls_to(code, c("library", "require"))
  )
  packages <- unique(c(
    packages,
    vapply(attaching, function(e) as.character(e[[2]]), "")
  ))
  installed <- vapply(packages, requireNamespace, NA, quietly = TRUE)
  if (!all(installed)) {
    cli::cli_abort("Not installed: {.pkg {packages[!installed]}}.")
  }
  defaults <- c(
    "methods",
    "datasets",
    "utils",
    "grDevices",
    "graphics",
    "stats"
  )
  made <- lapply(unlist(code, recursive = FALSE), function(e) {
    assigns <- is.call(e) && as.character(e[[1]])[1] %in% c("<-", "=")
    if (assigns && !is.call(e[[2]])) as.character(e[[2]])
  })
  known <- unlist(c(
    ls(baseenv(), all.names = TRUE),
    lapply(c(defaults, packages), getNamespaceExports),
    made
  ))

  missing_in <- function(expressions) {
    # as one function, so that code outside functions is checked too
    whole <- as.function(list(as.call(c(as.name("{"), expressions))))
    called <- codetools::findGlobals(whole, merge = FALSE)$functions
    pairs <- calls_to(expressions, c("::", ":::"))
    exists_there <- vapply(
      pairs,
      function(e) {
        names <- vapply(as.list(e)[-1], as.character, "")
        value <- if (identical(e[[1]], as.name("::"))) {
          try(getExportedValue(names[1], names[2]), silent = TRUE)
        } else {
          try(get(names[2], envir = asNamespace(names[1])), silent = TRUE)
        }
        !inherits(value, "try-error")
      },
      NA
    )
    absent <- vapply(pairs[!exists_there], deparse, "")
    unique(c(setdiff(called, known), absent))
  }
  absent <- lapply(code, missing_in)
  data.frame(
    file = rep(files, lengths(absent)),
    missing = as.character(unlist(absent))
  )
}

# nocov end
