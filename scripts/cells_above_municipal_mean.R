#!/usr/bin/env Rscript
# Cells credibly above the mean of the municipal cells.
#
# Produces the number of hexagonal cells whose time-constant spatial effect in the Mosquito Alert model is
# credibly above, or below, the mean of the municipal cells. It takes 1,000 seeded joint draws of the static
# BYM2 effect of MA_MODEL_MAIN; a cell counts when the 90% interval of its difference from the draw's
# municipal mean lies above (below) zero. Printed beside it: the cells credibly above zero by the marginal
# rule (compute_ma_inla_static_cred()), the same draws judged against zero (the mean of the whole lattice),
# and the counts of the authors' earlier run with the cells that are above the mean in both runs.
#
# Needs: the pipeline's store (target MA_MODEL_MAIN); notes/hex_context.csv, which
# scripts/refresh_zone_notes.R writes; and notes/gate_municipal_mean_run10.csv, the table of the earlier run,
# which is part of the repository. It only reads the store.
#
# Run from the project root:
#   Rscript scripts/cells_above_municipal_mean.R
# It prints the minutes that the 1,000 draws took.
#
# Writes notes/cells_above_municipal_mean.csv, one row per municipal cell.
suppressMessages({library(targets); library(data.table); tar_source()}); options(width = 200)
ma <- tar_read(MA_MODEL_MAIN); meta <- ma$meta; N <- length(meta$all_ids); muni <- as.character(unique(ma$citywide_pred$grid_ID))
cat("lattice nodes", N, "; municipal cells", length(muni), "\n")
sc <- compute_ma_inla_static_cred(ma); scm <- sc[grid_ID %in% muni]
cat("marginal rule (lower 5% > 0): credibly above zero over the municipal cells:", sum(scm$static_cred), "; credibly below (upper 5% < 0):", sum(scm$static_hi < 0), "\n")
hx <- fread("notes/hex_context.csv"); if ("locally_elevated" %in% names(hx)) cat("hex_context locally_elevated:", sum(hx$locally_elevated %in% TRUE), "of", nrow(hx), "\n")
t0 <- Sys.time(); S <- inla_sample_seeded(ma$fit, n = 1000, seed = 1L); cat("1000 joint draws in", round(as.numeric(difftime(Sys.time(), t0, units = "mins")), 1), "min\n")
rn <- rownames(S[[1]]$latent); idx <- grep("^node1:", rn)[seq_len(N)]; stopifnot(length(idx) == N)
M <- sapply(S, function(s) s$latent[idx, 1]); rownames(M) <- as.character(meta$all_ids); Mm <- M[muni, ]   # cells x draws
mu <- colMeans(Mm); cat("municipal mean of the static effect: posterior mean", round(mean(mu), 3), " (90%", paste(round(quantile(mu, c(.05, .95)), 3), collapse = " to "), ")\n")
Dm <- sweep(Mm, 2, mu); lo <- apply(Dm, 1, quantile, 0.05); hi <- apply(Dm, 1, quantile, 0.95)
above <- sum(lo > 0); below <- sum(hi < 0); cat("credibly above the municipal mean:", above, "; credibly below:", below, "; of", length(muni), "cells\n")
lo0 <- apply(Mm, 1, quantile, 0.05); cat("same draws, against zero (lattice mean):", sum(lo0 > 0), "\n")
cat("overlap: above-municipal-mean cells that are also locally elevated (marginal rule):", sum(names(lo)[lo > 0] %in% scm$grid_ID[scm$static_cred]), "\n")
out <- data.table(grid_ID = names(lo), above_municipal_mean = lo > 0, below_municipal_mean = hi < 0, diff_mean = rowMeans(Dm), diff_lo = lo, diff_hi = hi)
fwrite(out, "notes/cells_above_municipal_mean.csv")
r10 <- fread("notes/gate_municipal_mean_run10.csv", colClasses = list(character = "grid_ID"))
cat("run 10 file: above", sum(r10$above_municipal_mean), "below", sum(r10$below_municipal_mean), "; cells above in both runs:",
    length(intersect(r10[above_municipal_mean == TRUE, grid_ID], out[above_municipal_mean == TRUE, grid_ID])), "\n")
cat("wrote notes/cells_above_municipal_mean.csv\n")
