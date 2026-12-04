#!/usr/bin/env Rscript

# Runs the targets pipeline. docs/running.md explains what a full run needs.
# Usage:
#   Rscript run.R                    # full pipeline
#   Rscript run.R target1 target2    # selected targets only

args <- commandArgs(trailingOnly = TRUE)

if (length(args)) {
	targets::tar_make(names = args)
} else {
	targets::tar_make()
}
