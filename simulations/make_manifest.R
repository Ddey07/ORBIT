#!/usr/bin/env Rscript
## make_manifest.R -- one line per task: "<setting ID> <first rep> <last rep>". Rscript make_manifest.R [block] [reps per task]
args <- commandArgs(trailingOnly = TRUE); blk <- if (length(args)) args[1] else "all"; per <- if (length(args) >= 2) as.integer(args[2]) else 10
source("R/settings.R"); S <- build_settings(R = 100); if (blk != "all") S <- S[S$block == blk, ]
m <- do.call(rbind, lapply(seq_len(nrow(S)), function(i) { a <- seq(1, S$R[i], by = per); data.frame(S$ID[i], a, pmin(a + per - 1, S$R[i])) }))
dir.create("slurm", showWarnings = FALSE); f <- sprintf("slurm/manifest_%s.txt", blk)
write.table(m, f, row.names = FALSE, col.names = FALSE, quote = FALSE); cat(nrow(m), "tasks ->", f, "\n")
