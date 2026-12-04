# Tests that need the built targets store are skipped where it is absent, so the
# suite still runs on a fresh clone. testthat runs from tests/testthat/, so the
# store has to be located by walking up to the directory holding _targets.R.
proj_root <- function(start = getwd()) {
  p <- normalizePath(start, mustWork = FALSE)
  for (i in seq_len(6)) {
    if (file.exists(file.path(p, "_targets.R"))) return(p)
    parent <- dirname(p)
    if (identical(parent, p)) break
    p <- parent
  }
  NA_character_
}

store_path <- function() {
  r <- proj_root()
  if (is.na(r)) NA_character_ else file.path(r, "_targets")
}

has_store <- function(...) {
  if (!requireNamespace("targets", quietly = TRUE)) return(FALSE)
  sp <- store_path()
  if (is.na(sp) || !dir.exists(sp)) return(FALSE)
  all(vapply(c(...), function(n) isTRUE(targets::tar_exist_objects(n, store = sp)), logical(1)))
}

skip_without_store <- function(...) {
  if (!has_store(...)) testthat::skip(paste("targets store lacks:", paste(c(...), collapse = ", ")))
}

tar_read_store <- function(name) targets::tar_read_raw(name, store = store_path())
