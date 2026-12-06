## run_fits.R -- fit the SPACES models outside the R Markdown file (optional; the pipeline calls the same functions and
## reuses the cache). Useful to run the 15 fits in several processes.
##   Rscript run_fits.R <data dir> <cache dir> [axes, comma-separated: sched,wake,clock] [items, comma-separated] [cores]
## Example (synthetic data, all fits):  Rscript run_fits.R synthetic_data cache_synthetic
suppressPackageStartupMessages({ library(dplyr); library(orbit) })
source("R/spaces_data.R"); source("R/spaces_fit.R")
a <- commandArgs(TRUE)
if (length(a) < 2) stop("usage: Rscript run_fits.R <data dir> <cache dir> [axes] [items] [cores]")
axes  <- if (length(a) >= 3) strsplit(a[3], ",")[[1]] else c("sched", "wake", "clock")
items <- if (length(a) >= 4) strsplit(a[4], ",")[[1]] else SP$items
cores <- if (length(a) >= 5) as.integer(a[5]) else 1L
spd <- read_spaces(a[1])
invisible(fit_all(spd, a[2], axes, items, cores = cores, streams = 2))
