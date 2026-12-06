#!/usr/bin/env Rscript
## run_one.R -- run replicates of one setting and save one file per replicate.
##   Rscript run_one.R <setting ID> <first replicate> <last replicate> [output folder]
## The block (SM, SL, SX) is read from the ID. Results go to <output folder>/<ID>/rep_XXXX.rds (default results/).
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 3) stop("usage: Rscript run_one.R <setting ID> <first rep> <last rep> [output folder]")
source("R/load.R")
ID <- args[1]; r1 <- as.integer(args[2]); r2 <- as.integer(args[3]); out <- if (length(args) >= 4) args[4] else "results"
set <- get_setting(ID); dir.create(file.path(out, ID), recursive = TRUE, showWarnings = FALSE)
fun <- switch(set$block, SM = run_main_replicate, SL = run_logis_replicate, SX = run_supp_replicate)
for (r in r1:r2) {
  f <- file.path(out, ID, sprintf("rep_%04d.rds", r)); if (file.exists(f)) next
  res <- tryCatch(fun(set, r), error = function(e) e)
  if (inherits(res, "error")) { writeLines(conditionMessage(res), file.path(out, ID, sprintf("err_%04d.txt", r))); next }
  saveRDS(res, f)
}
