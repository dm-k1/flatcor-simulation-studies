# ---
# repo: dm-k1/dmk
# file: standalone-dmk-script-problems.R
# version: 0.4.0.9000
# last-updated: 2026-12-27
# license: https://opensource.org/license/mit
# imports: [cli]
# ---
#
# Copyright (c) 2026 D.M. Kloppenburg. MIT licence: keep this notice in copies.
#
# Copy into a project with
# usethis::use_standalone("dm-k1/dmk", "dmk-script-problems"), or download the
# file into a script folder and source() it.
#
# ## Changelog
#
# 2026-12-27:
# * First release: script_problems().
#
# nocov start

script_problems <- function(files) {
  if (!is.character(files) || length(files) == 0) {
    cli::cli_abort("{.arg files} must be the paths of one or more R files.")
  }
  code <- lapply(files, parse, keep.source = TRUE, encoding = "UTF-8")

  # ---- Reading code ----
  is_empty <- function(e) identical(e, quote(expr = ))
  is_call_to <- function(e, names) {
    is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% names
  }
  # the name of the function that is called; "" for pkg::f() and (function() 1)()
  called <- function(e) if (is.name(e[[1]])) as.character(e[[1]]) else ""
  assigns <- function(e) is_call_to(e, c("<-", "=", "<<-")) && length(e) == 3
  as_name <- function(e) {
    if (is.name(e) || is.character(e)) as.character(e) else character()
  }
  parts <- function(e) {
    if (is.call(e) || is.expression(e) || is.pairlist(e)) {
      Filter(function(part) !is_empty(part), unname(as.list(e)))
    }
  }
  # f(e) for `e` and everything in it, except where `into(e)` is FALSE
  everywhere <- function(e, f, into = function(e) TRUE) {
    c(f(e), if (into(e)) unlist(lapply(parts(e), everywhere, f, into)))
  }
  not_a_function <- function(e) !is_call_to(e, "function")
  names_made <- function(e) {
    if (assigns(e)) {
      as_name(e[[2]])
    } else if (is_call_to(e, "for") || is_call_to(e, "assign")) {
      as_name(e[[2]])
    } else if (is_call_to(e, "%<-%")) {
      all.vars(e[[2]])
    } else if (is_call_to(e, "data")) {
      unlist(lapply(parts(e[-1]), as_name))
    }
  }
  made_at_top <- lapply(code, function(file) {
    lapply(as.list(file), everywhere, names_made, not_a_function)
  })

  # ---- Used before it is made ----
  # Names that can come from elsewhere: a package, or another of the files
  attached <- unlist(lapply(code, everywhere, function(e) {
    if (is_call_to(e, c("library", "require")) && length(e) > 1) as_name(e[[2]])
  }))
  defaults <- c(
    "methods",
    "datasets",
    "utils",
    "grDevices",
    "graphics",
    "stats"
  )
  # from the package's index files, because loading a package runs code
  names_in <- function(package) {
    index <- c(file.path("R", paste0(package, ".rdx")), "data/Rdata.rdx")
    found <- lapply(index, function(file) {
      file <- system.file(file, package = package)
      if (nzchar(file)) names(readRDS(file)$variables)
    })
    exports <- system.file("Meta", "nsInfo.rds", package = package)
    c(unlist(found), if (nzchar(exports)) readRDS(exports)$exports)
  }
  in_packages <- c(
    ls(baseenv(), all.names = TRUE),
    unlist(lapply(unique(c(defaults, attached)), names_in))
  )
  # These keep code for later, or use names in another way
  later <- c(
    "function",
    "~",
    "quote",
    "bquote",
    "substitute",
    "expression",
    "on.exit",
    "delayedAssign",
    "makeActiveBinding"
  )
  # A variable looks the same as a column, as in dplyr::filter(d, y > 1). So variables
  # are read only in the arguments of functions that use them as they are.
  plain <- setdiff(
    unlist(lapply(c("base", "stats", "utils"), getNamespaceExports)),
    c(
      later,
      "library",
      "require",
      "requireNamespace",
      "loadNamespace",
      "local",
      "with",
      "within",
      "subset",
      "transform",
      "data",
      "rm",
      "missing",
      "filter",
      "lag",
      "help",
      "vignette",
      "example",
      "demo"
    )
  )
  # a target of the targets package runs later
  runs_now <- function(e) {
    !is_call_to(e, later) &&
      !(is.call(e) && any(grepl("(^|:)tar_", deparse(e[[1]]))))
  }
  used <- function(e) {
    if (is.name(e)) {
      return(as.character(e))
    }
    if (!is.call(e)) {
      return(unlist(lapply(parts(e), used)))
    }
    name <- called(e)
    if (is_call_to(e, c("::", ":::")) || name == "function") {
      return(NULL)
    }
    arguments <- parts(e[-1])
    if (is_call_to(e[[1]], c("::", ":::"))) {
      from <- as_name(e[[1]][[2]])
      name <- if (from %in% c("base", "stats", "utils")) {
        as_name(e[[1]][[3]])
      } else {
        ""
      }
    }
    if (assigns(e)) {
      # names(x) <- 1 needs an `x`; x <- 1 does not
      target <- if (is.call(e[[2]])) used(e[[2]][[2]])
      return(c(target, used(e[[3]])))
    }
    if (name == "for") {
      arguments <- arguments[-1]
    } else if (name %in% c("$", "@", "[", "[[")) {
      # d[y > 1] can be about a column, with data.table
      arguments <- arguments[1]
    }
    by_formula <- "data" %in%
      names(e) ||
      any(vapply(arguments, is_call_to, NA, "~"))
    if (name %in% plain && !by_formula) unlist(lapply(arguments, used))
  }
  # load(), attach() and source() of a file that was not given
  makes_anything <- function(e) {
    if (is_call_to(e, c("source", "sys.source"))) {
      text <- everywhere(e, function(e) if (is.character(e)) e)
      !any(basename(files) %in% basename(as.character(text)))
    } else {
      is_call_to(e, c("load", "attach", "list2env", "eval", "evalq"))
    }
  }
  too_early <- function(i) {
    file <- as.list(code[[i]])
    lines <- vapply(attr(code[[i]], "srcref"), function(ref) ref[[1]], 1L)
    made <- made_at_top[[i]]
    asked <- unlist(lapply(file, everywhere, function(e) {
      if (is_call_to(e, c("exists", "get0", "mget")) && length(e) > 1) {
        everywhere(e[[2]], as_name)
      }
    }))
    known <- unique(c(in_packages, asked, unlist(made_at_top[-i])))
    is_function <- vapply(
      file,
      function(e) {
        assigns(e) && is_call_to(e[[3]], "function")
      },
      NA
    )
    functions_made <- unlist(made[is_function])
    unsure <- FALSE
    found <- list()
    for (j in seq_along(file)) {
      e <- file[[j]]
      unsure <- unsure || isTRUE(any(everywhere(e, makes_anything)))
      # what a block makes, it can use itself; x <- x + 1 needs an earlier `x`
      itself <- if (assigns(e)) as_name(e[[2]])
      known <- c(known, setdiff(made[[j]], itself))
      calls <- everywhere(e, function(e) if (is.call(e)) called(e), runs_now)
      early <- c(intersect(calls, functions_made), if (!unsure) used(e))
      early <- setdiff(
        intersect(early, unlist(made[seq_along(made) >= j])),
        known
      )
      found <- c(
        found,
        lapply(early, function(name) {
          later <- lines[Position(function(names) name %in% names, made)]
          list(
            line = lines[[j]],
            problem = paste0(
              "`",
              name,
              "` is used here, but made on line ",
              later
            )
          )
        })
      )
      known <- c(known, made[[j]])
    }
    found
  }

  # ---- Arguments ----
  # The functions that the files make once, and whose name means nothing else
  definitions <- unlist(
    lapply(code, function(file) {
      lapply(as.list(file), function(e) {
        if (assigns(e) && is.name(e[[2]]) && is_call_to(e[[3]], "function")) {
          stats::setNames(list(e[[3]]), as.character(e[[2]]))
        }
      })
    }),
    recursive = FALSE
  )
  definitions <- unlist(definitions, recursive = FALSE)
  other_names <- unlist(lapply(code, everywhere, function(e) {
    c(names_made(e), if (is_call_to(e, "function")) names(e[[2]]))
  }))
  once <- names(which(table(other_names) == 1))
  definitions <- definitions[names(definitions) %in% once]
  functions <- lapply(definitions, function(e) {
    as.function(c(as.list(e[[2]]), list(e[[3]])), envir = baseenv())
  })
  # Arguments that need a value: no default, used, and not tested with missing()
  needed <- lapply(functions, function(fn) {
    no_default <- names(Filter(is_empty, as.list(formals(fn))))
    tested <- everywhere(body(fn), function(e) {
      if (is_call_to(e, "missing") && length(e) > 1) as_name(e[[2]])
    })
    setdiff(intersect(no_default, all.names(body(fn))), c("...", tested))
  })
  # any other %operator% can be a pipe
  no_pipe <- c("%in%", "%%", "%/%", "%*%", "%o%", "%x%", "%||%")
  is_pipe <- function(e) {
    is.call(e) && grepl("^%.*%$", called(e)) && !called(e) %in% no_pipe
  }
  # calls in here are not run as they stand, or are meant to fail
  not_run <- c(
    "quote",
    "bquote",
    "substitute",
    "expression",
    "~",
    "expect_error",
    "expect_condition",
    "expect_snapshot",
    "expect_snapshot_error",
    "expect_failure"
  )
  wrong_arguments <- function(e, line) {
    if (is_call_to(e, not_run)) {
      return(NULL)
    }
    found <- NULL
    name <- if (is.call(e)) called(e) else ""
    given <- if (is.call(e)) as.list(e)[-1]
    unclear <- any(vapply(
      given,
      function(part) {
        identical(part, quote(...)) ||
          is_call_to(part, "!") && is_call_to(part[[2]], "!")
      },
      NA
    ))
    if (name %in% names(functions) && !unclear) {
      problem <- tryCatch(
        {
          matched <- match.call(functions[[name]], e)
          matched <- names(Filter(Negate(is_empty), as.list(matched)[-1]))
          lacking <- setdiff(needed[[name]], matched)
          if (length(lacking) > 0) {
            paste0("no value for ", paste0("`", lacking, "`", collapse = ", "))
          }
        },
        error = function(error) conditionMessage(error)
      )
      if (!is.null(problem)) {
        found <- list(list(
          line = line,
          problem = paste0(name, "(): ", problem)
        ))
      }
    }
    inside <- parts(e)
    lines <- rep(line, length(inside))
    if (is_call_to(e, "{")) {
      refs <- attr(e, "srcref")
      if (length(refs) == length(inside)) {
        lines <- vapply(refs, function(ref) ref[[1]], 1L)
      }
    } else if (is_pipe(e) && is.call(e[[3]])) {
      # the pipe gives the first argument, so only what is in the call is read
      inside <- c(list(e[[2]]), parts(e[[3]])[-1])
      lines <- rep(line, length(inside))
    }
    c(found, unlist(Map(wrong_arguments, inside, lines), recursive = FALSE))
  }

  problems <- lapply(seq_along(code), function(i) {
    lines <- vapply(attr(code[[i]], "srcref"), function(ref) ref[[1]], 1L)
    found <- c(
      too_early(i),
      unlist(Map(wrong_arguments, as.list(code[[i]]), lines), recursive = FALSE)
    )
    found <- unique(unname(found))
    found[order(vapply(found, `[[`, 1L, "line"))]
  })
  rows <- unlist(problems, recursive = FALSE)
  data.frame(
    file = rep(files, lengths(problems)),
    line = vapply(rows, `[[`, 1L, "line"),
    problem = vapply(rows, `[[`, "", "problem")
  )
}

# nocov end
