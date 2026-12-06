#!/usr/bin/env Rscript
## summarize.R -- collect the replicate files into the CSV files read by the figure scripts.
##   Rscript summarize.R [results folder] [output folder]
## Writes stream_replicates.csv and deyc2_replicates.csv (block SM), logis_replicates.csv (SL), supp_replicates.csv (SX).
suppressPackageStartupMessages(library(dplyr))
args <- commandArgs(trailingOnly = TRUE); res <- if (length(args)) args[1] else "results"; out <- if (length(args) >= 2) args[2] else "results"
ids <- list.dirs(res, full.names = FALSE, recursive = FALSE)
rd <- function(blk, part) { fs <- unlist(lapply(ids[startsWith(ids, paste0(blk, "_"))], function(i) list.files(file.path(res, i), "^rep_.*\\.rds$", full.names = TRUE)))
  if (!length(fs)) return(NULL); bind_rows(lapply(fs, function(f) { x <- readRDS(f); if (is.null(part)) x$row else x[[part]] })) }
w <- function(d, f) if (!is.null(d)) { write.csv(d, file.path(out, f), row.names = FALSE); cat(sprintf("%-24s %6d rows\n", f, nrow(d))) }
w(rd("SM", "main"), "stream_replicates.csv"); w(rd("SM", "dey"), "deyc2_replicates.csv")
w(rd("SL", NULL), "logis_replicates.csv"); w(rd("SX", NULL), "supp_replicates.csv")
cat(sum(vapply(ids, function(i) length(list.files(file.path(res, i), "^err_")), 0)), "error files\n")
