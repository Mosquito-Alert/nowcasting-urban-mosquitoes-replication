# =============================================================================
# Reporting-propensity-by-tenure figure.
# -----------------------------------------------------------------------------
# Input:  data/proc/propensity_by_tenure_article.csv (a prepared file made by
#         the analysis of sampling effort; docs/data-inputs.md). Columns used: participation_days,
#         raw_prob_v2 (daily empirical hazard of sending >= 1 report),
#         propensity_v2 (the estimate used in the sampling-effort calculation;
#         smoothed at long tenures), riskset_v2, smoothing_active_v2.
# Output: propensity_by_tenure.png, at the path set in OUT below (the article's
#         image folder on the authors' machine: set it to a folder of your own).
#
# Run from the project root: Rscript scripts/make_propensity_figure.R
# =============================================================================

suppressMessages({library(data.table); library(ggplot2)})

source("R/parameters.R")   # path_to_article_plots: the folder the figures are written to
OUT <- path.expand(file.path(path_to_article_plots, "propensity_by_tenure.png"))

d <- fread("data/proc/propensity_by_tenure_article.csv")
d[, day1 := participation_days + 1]   # log axis; day 0 plotted at 1

# display only tenures with a risk set of >= 500 participants: beyond ~3.4
# years the risk set thins out quickly and the empirical hazard is dominated
# by small-sample noise and the seasonal cycles of a handful of veterans
d <- d[riskset_v2 >= 500]
raw <- d

brk <- c(1, 8, 31, 91, 366, 1096)
lab <- c("0", "7", "30", "90", "1 yr", "3 yr")

p <- ggplot() +
  geom_point(data = raw, aes(day1, raw_prob_v2), colour = "grey60",
             size = 0.7, alpha = 0.5) +
  geom_line(data = d, aes(day1, propensity_v2), colour = "#2c7fb8",
            linewidth = 0.9) +
  scale_x_log10(breaks = brk, labels = lab) +
  labs(x = "Days since registration",
       y = "Daily probability of sending a report") +
  theme_bw(base_size = 12) +
  theme(plot.background = element_rect(fill = "white", colour = NA),
        panel.grid.minor = element_blank())

ggsave(OUT, p, width = 5.2, height = 4.2, dpi = 300, bg = "white")
cat("wrote", OUT, "\n")
