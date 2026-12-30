# ---
# repo: dm-k1/dmk
# file: standalone-dmk-script-problems.R
# version: 0.8.0
# last-updated: 2026-12-29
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
# 2026-12-29:
# * Split into smaller functions; it finds the same problems.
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
  from_packages <- script_package_names(code)
  own <- script_own_functions(code)

  problems <- lapply(seq_along(code), function(i) {
    lines <- script_lines(attr(code[[i]], "srcref"))
    known <- c(
      from_packages,
      unlist(lapply(code[-i], script_everywhere_at_top, script_names_made))
    )
    found <- c(
      script_too_early(code[[i]], lines, known, basename(files)),
      unlist(
        Map(script_wrong_arguments, as.list(code[[i]]), lines, list(own)),
        recursive = FALSE
      )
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

# Used before it is made ----------------------------------------------------

# What a script uses before the line that makes it, as a list of list(line,
# problem). `known` are the names that can come from elsewhere.
script_too_early <- function(code, lines, known, given_files) {
  steps <- as.list(code)
  made <- lapply(steps, script_everywhere_at_top, script_names_made)
  asked <- unlist(lapply(steps, script_everywhere, function(e) {
    if (script_calls(e, c("exists", "get0", "mget")) && length(e) > 1) {
      script_everywhere(e[[2]], script_as_name)
    }
  }))
  known <- unique(c(known, asked))
  makes_function <- vapply(
    steps,
    function(e) script_assigns(e) && script_calls(e[[3]], "function"),
    NA
  )
  functions_made <- unlist(made[makes_function])
  plain <- script_plain_functions()
  unsure <- FALSE # after a line that can make any variable
  found <- list()
  for (j in seq_along(steps)) {
    e <- steps[[j]]
    unsure <- unsure ||
      isTRUE(any(script_everywhere(e, script_makes_anything, given_files)))
    # what a block makes, it can use itself; x <- x + 1 needs an earlier `x`
    itself <- if (script_assigns(e)) script_as_name(e[[2]])
    known <- c(known, setdiff(made[[j]], itself))
    calls <- script_everywhere(
      e,
      function(e) if (is.call(e)) script_called(e),
      into = script_runs_now
    )
    early <- c(
      intersect(calls, functions_made),
      if (!unsure) script_names_used(e, plain)
    )
    made_from_here <- unlist(made[seq_along(made) >= j])
    early <- setdiff(intersect(early, made_from_here), known)
    found <- c(
      found,
      lapply(early, function(name) {
        made_at <- lines[Position(function(names) name %in% names, made)]
        list(
          line = lines[[j]],
          problem = paste0(
            "`",
            name,
            "` is used here, but made on line ",
            made_at
          )
        )
      })
    )
    known <- c(known, made[[j]])
  }
  found
}

# Names in R itself and in the packages that the code attaches
script_package_names <- function(code) {
  attached <- unlist(lapply(code, script_everywhere, function(e) {
    if (script_calls(e, c("library", "require")) && length(e) > 1) {
      script_as_name(e[[2]])
    }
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
  c(
    ls(baseenv(), all.names = TRUE),
    unlist(lapply(unique(c(defaults, attached)), names_in))
  )
}

# Functions that keep code for later, or use names in another way
script_later_functions <- function() {
  c(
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
}

# Functions that use the variables in their arguments as they are. In others a
# variable looks the same as a column, as in dplyr::filter(d, y > 1).
script_plain_functions <- function() {
  setdiff(
    unlist(lapply(c("base", "stats", "utils"), getNamespaceExports)),
    c(
      script_later_functions(),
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
}

# The variables that `e` certainly uses when it runs; `plain` are the functions
# of script_plain_functions()
script_names_used <- function(e, plain) {
  if (is.name(e)) {
    return(as.character(e))
  }
  if (!is.call(e)) {
    return(unlist(lapply(script_parts(e), script_names_used, plain)))
  }
  name <- script_called(e)
  if (script_calls(e, c("::", ":::")) || name == "function") {
    return(NULL)
  }
  if (script_assigns(e)) {
    # names(x) <- 1 needs an `x`; x <- 1 does not
    target <- if (is.call(e[[2]])) script_names_used(e[[2]][[2]], plain)
    return(c(target, script_names_used(e[[3]], plain)))
  }
  if (script_calls(e[[1]], c("::", ":::"))) {
    from <- script_as_name(e[[1]][[2]])
    if (from %in% c("base", "stats", "utils")) {
      name <- script_as_name(e[[1]][[3]])
    }
  }
  arguments <- script_parts(e[-1])
  if (name == "for") {
    arguments <- arguments[-1]
  } else if (name %in% c("$", "@", "[", "[[")) {
    # d[y > 1] can be about a column, with data.table
    arguments <- arguments[1]
  }
  by_formula <- "data" %in%
    names(e) ||
    any(vapply(arguments, script_calls, NA, "~"))
  if (name %in% plain && !by_formula) {
    unlist(lapply(arguments, script_names_used, plain))
  }
}

# Not for code that is kept for later, such as a target of the targets package
script_runs_now <- function(e) {
  !script_calls(e, script_later_functions()) &&
    !(is.call(e) && any(grepl("(^|:)tar_", deparse(e[[1]]))))
}

# load(), attach() and the like, and source() of a file that was not given
script_makes_anything <- function(e, given_files) {
  if (script_calls(e, c("source", "sys.source"))) {
    text <- script_everywhere(e, function(e) if (is.character(e)) e)
    !any(given_files %in% basename(as.character(text)))
  } else {
    script_calls(e, c("load", "attach", "list2env", "eval", "evalq"))
  }
}

# Arguments -----------------------------------------------------------------

# The functions that the files make once, and whose name means nothing else, as
# a list of list(fn, needed): the arguments that need a value
script_own_functions <- function(code) {
  definitions <- unlist(lapply(code, function(file) {
    made <- Filter(
      function(e) {
        script_assigns(e) &&
          is.name(e[[2]]) &&
          script_calls(e[[3]], "function")
      },
      as.list(file)
    )
    names(made) <- vapply(made, function(e) as.character(e[[2]]), "")
    lapply(made, function(e) e[[3]])
  }))
  other_names <- unlist(lapply(code, script_everywhere, function(e) {
    c(script_names_made(e), if (script_calls(e, "function")) names(e[[2]]))
  }))
  once <- names(which(table(other_names) == 1))
  lapply(definitions[names(definitions) %in% once], function(e) {
    fn <- as.function(c(as.list(e[[2]]), list(e[[3]])), envir = baseenv())
    list(fn = fn, needed = script_needed_arguments(fn))
  })
}

# Arguments without a default that the function uses, and does not test with
# missing()
script_needed_arguments <- function(fn) {
  no_default <- names(Filter(script_is_empty, as.list(formals(fn))))
  tested <- script_everywhere(body(fn), function(e) {
    if (script_calls(e, "missing") && length(e) > 1) script_as_name(e[[2]])
  })
  setdiff(intersect(no_default, all.names(body(fn))), c("...", tested))
}

# The calls in `e` to one of the functions in `own` with an argument that it
# does not have, or without one that it needs, as a list of list(line, problem)
script_wrong_arguments <- function(e, line, own) {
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
  if (script_calls(e, not_run)) {
    return(NULL)
  }
  problem <- if (is.call(e) && script_called(e) %in% names(own)) {
    script_argument_problem(e, own[[script_called(e)]])
  }
  found <- if (!is.null(problem)) {
    list(list(line = line, problem = paste0(script_called(e), "(): ", problem)))
  }
  inside <- script_parts(e)
  lines <- rep(line, length(inside))
  if (script_calls(e, "{")) {
    refs <- attr(e, "srcref")
    if (length(refs) == length(inside)) {
      lines <- script_lines(refs)
    }
  } else if (script_is_pipe(e) && is.call(e[[3]])) {
    # the pipe gives the first argument, so only what is in the call is read
    inside <- c(list(e[[2]]), script_parts(e[[3]])[-1])
    lines <- rep(line, length(inside))
  }
  deeper <- Map(script_wrong_arguments, inside, lines, list(own))
  c(found, unlist(deeper, recursive = FALSE))
}

# What is wrong with the arguments of one call, NULL if nothing
script_argument_problem <- function(e, own_function) {
  unclear <- vapply(
    as.list(e)[-1],
    function(part) {
      # f(...) and f(!!!arguments)
      identical(part, quote(...)) ||
        script_calls(part, "!") && script_calls(part[[2]], "!")
    },
    NA
  )
  if (any(unclear)) {
    return(NULL)
  }
  tryCatch(
    {
      matched <- match.call(own_function$fn, e)
      matched <- names(Filter(Negate(script_is_empty), as.list(matched)[-1]))
      lacking <- setdiff(own_function$needed, matched)
      if (length(lacking) > 0) {
        paste0("no value for ", paste0("`", lacking, "`", collapse = ", "))
      }
    },
    error = function(error) conditionMessage(error)
  )
}

# %>% and any other %operator% that can be a pipe
script_is_pipe <- function(e) {
  no_pipe <- c("%in%", "%%", "%/%", "%*%", "%o%", "%x%", "%||%")
  is.call(e) &&
    grepl("^%.*%$", script_called(e)) &&
    !script_called(e) %in% no_pipe
}

# Reading code --------------------------------------------------------------

# An empty argument, as in x[1, ]
script_is_empty <- function(e) identical(e, quote(expr = ))

# Is `e` a call to one of these functions?
script_calls <- function(e, names) {
  is.call(e) && is.name(e[[1]]) && as.character(e[[1]]) %in% names
}

# The name of the function that is called; "" for pkg::f() and (function() 1)()
script_called <- function(e) {
  if (is.name(e[[1]])) as.character(e[[1]]) else ""
}

script_assigns <- function(e) {
  script_calls(e, c("<-", "=", "<<-")) && length(e) == 3
}

script_as_name <- function(e) {
  if (is.name(e) || is.character(e)) as.character(e) else character()
}

script_parts <- function(e) {
  if (is.call(e) || is.expression(e) || is.pairlist(e)) {
    Filter(function(part) !script_is_empty(part), unname(as.list(e)))
  }
}

# f(e, ...) for `e` and everything in it, except where `into(e)` is FALSE
script_everywhere <- function(e, f, ..., into = function(e) TRUE) {
  deeper <- if (into(e)) {
    lapply(script_parts(e), script_everywhere, f, ..., into = into)
  }
  c(f(e, ...), unlist(deeper))
}

# The same, but not inside functions
script_everywhere_at_top <- function(e, f) {
  script_everywhere(e, f, into = function(e) !script_calls(e, "function"))
}

# The names that `e` itself gives a value
script_names_made <- function(e) {
  if (script_assigns(e) || script_calls(e, c("for", "assign"))) {
    script_as_name(e[[2]])
  } else if (script_calls(e, "%<-%")) {
    all.vars(e[[2]])
  } else if (script_calls(e, "data")) {
    unlist(lapply(script_parts(e[-1]), script_as_name))
  }
}

script_lines <- function(refs) vapply(refs, function(ref) ref[[1]], 1L)

# nocov end
