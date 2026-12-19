# notes

The scripts write their tables and summaries here; [docs/article-map.md](../docs/article-map.md) says which file holds what.

Three small files are part of the repository, because scripts read them:

| File | What it is | Read by |
|---|---|---|
| `highpolys_letters.csv` | The eight high-risk cells labelled A to H in Fig. 10, chosen by the authors from the proposals of `scripts/propose_highpoly_letters.R` | `scripts/make_high_polys_labeled_map.R`, `scripts/pipeline_run_checks.R` |
| `gate_municipal_mean_run10.csv` | The cells above the mean of the municipal cells in an earlier run of the authors (run 10), printed beside the new values | `scripts/cells_above_municipal_mean.R` |
| `run7_bg_zero_share_reference.csv` | The share of BG collections with no catch, by year, in an earlier run: a reference for one of the checks | `scripts/pipeline_run_checks.R` |
