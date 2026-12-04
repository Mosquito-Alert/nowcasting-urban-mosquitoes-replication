# =============================================================================
# Propose the lettered cells (A-G) for the article under the reliability
# standard: the top-ranked cells (by static grid effect) that pass every check.
# Reads notes/hex_context.csv (written by scripts/refresh_zone_notes.R, with the
# columns of the target ma_effort_robustness) and writes
# notes/highpolys_letters_proposed.csv, from which notes/highpolys_letters.csv
# is chosen by hand (the file that scripts/make_high_polys_labeled_map.R reads
# for the article's map of high-risk cells).
# Run from the project root: Rscript scripts/propose_highpoly_letters.R
# =============================================================================
suppressMessages(library(data.table))
ctx <- fread("notes/hex_context.csv")
stopifnot(all(c("reliable", "static_rank_full") %in% names(ctx)))
n_letters <- 7L
rel <- ctx[reliable %in% TRUE][order(static_rank_full)]
rel[, proposed_letter := c(LETTERS[seq_len(min(n_letters, .N))],
                           rep("", max(0L, .N - n_letters)))]
cols <- intersect(c("proposed_letter", "grid_ID", "static_rank_full", "static_med_full",
                    "barri_name", "reports", "distinct_users", "report_years",
                    "cred_all_full", "seed_stable", "effort_robust", "city_frac",
                    "lon", "lat", "group", "note"), names(rel))
out <- rel[, ..cols]
fwrite(out, "notes/highpolys_letters_proposed.csv")
cat("reliable cells:", nrow(rel), "| proposed letters:\n")
print(out[proposed_letter != ""], nrows = 20)
# cells named in the present letters file that fail the reliability standard (to be looked at)
if (file.exists("notes/highpolys_letters.csv")) {
  let <- fread("notes/highpolys_letters.csv")
  gone <- let[letter != "*" & !grid_ID %in% rel$grid_ID]   # '*' = reference cells, outside the set by design
  if (nrow(gone)) { cat("\nCurrently lettered cells that FAIL the standard now:\n"); print(gone) }
  else cat("\nAll currently lettered cells still pass.\n")
}
