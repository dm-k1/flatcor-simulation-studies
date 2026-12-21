# Which R files changed since a commit, and what changed in them:
#   code      the code itself (also for a new, deleted or unreadable file)
#   docs      only roxygen comments (#'), or where they stand
#   comments  only other comments, blank lines or layout
# Prints one line per file: the kind, a tab, the path. Needs only base R.
#   Rscript ci/changed_code.R <commit> [folder ...]
# When that commit is not in the history, every R file counts as code.

args <- commandArgs(trailingOnly = TRUE)
base <- args[1]
folders <- if (length(args) > 1) args[-1] else "."

git <- function(...) {
  out <- suppressWarnings(
    system2("git", shQuote(c("-c", "core.quotePath=false", ...)), TRUE, FALSE)
  )
  if (!is.null(attr(out, "status"))) {
    return(NULL)
  }
  enc2utf8(out)
}

# The code without any comment, and the same with the roxygen comments in
# their place. NULL when there is no such file or it does not parse.
read_version <- function(commit, path) {
  lines <- git("show", paste0(commit, ":", path))
  if (is.null(lines)) {
    return(NULL)
  }
  tryCatch(
    {
      tokens <- getParseData(parse(text = lines, keep.source = TRUE))
      tokens <- tokens[tokens$terminal, ]
      plain <- tokens$token == "COMMENT" & !startsWith(tokens$text, "#'")
      list(
        code = parse(text = lines, keep.source = FALSE),
        with_docs = tokens$text[!plain]
      )
    },
    error = function(e) NULL
  )
}

kind_of_change <- function(path) {
  old <- read_version(base, path)
  new <- read_version("HEAD", path)
  if (is.null(old) || is.null(new) || !identical(old$code, new$code)) {
    "code"
  } else if (!identical(old$with_docs, new$with_docs)) {
    "docs"
  } else {
    "comments"
  }
}

if (is.null(git("cat-file", "-e", paste0(base, "^{commit}")))) {
  message("Commit ", base, " is not in the history: every file counts as code")
  files <- git("ls-files", "--", folders)
  kinds <- function(files) rep("code", length(files))
} else {
  files <- git(
    "diff",
    "--name-only",
    "--no-renames",
    base,
    "HEAD",
    "--",
    folders
  )
  kinds <- function(files) vapply(files, kind_of_change, "")
}
if (is.null(files)) {
  stop("git could not list the files")
}
files <- grep("\\.R$", files, value = TRUE)
if (length(files) > 0) {
  writeLines(paste(kinds(files), files, sep = "\t"))
}
