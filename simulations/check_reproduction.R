#!/usr/bin/env Rscript
## check_reproduction.R -- rerun selected replicates from their seeds and compare with the stored results (stored/).
##   Rscript check_reproduction.R [quick|full]
## quick: 9 replicates covering every block, covariance, design type and method (about 10 minutes on one core).
## Reports, for each replicate, the largest absolute difference over the stored numeric columns.
source("R/load.R")
mode <- commandArgs(trailingOnly = TRUE)[1]; if (is.na(mode)) mode <- "quick"
cases <- data.frame(ID = c("SM_A1_i_s0.25_S2_T1_G1_fitG1_n100", "SM_C_i_s0.50_S2_T40.10_G1_fitG1_n100", "SM_B_i_s1.00_S2_T1_G1_fitG1_n100",
                           "SM_A1_i_s0.50_S2_T1_G2_fitG2_n100", "SL_C_i_s1.00_S2_T1_G2_fitG2_n100", "SX_A1_i_s0.25_S1_T1_G1_fitG1_n100",
                           "SX_C_i_s0.50_E4_EMA_G1_fitG1_n100", "SX_R9_i_s0.25_S2_T40.10_G1_fitG1_n100",
                           "SX_R15_i_s0.25_S2_T1_G1_fitG1_n100"),
                    rep = c(1, 3, 2, 1, 1, 1, 2, 1, 1))
if (mode == "full") cases <- rbind(cases, transform(cases, rep = rep + 10))
st <- list(main = read.csv("stored/stream_replicates.csv"), dey = read.csv("stored/deyc2_replicates.csv"),
           SL = read.csv("stored/logis_replicates.csv"), SX = read.csv("stored/supp_replicates.csv"))
skip <- "^time_|^seed$|_check$|reused|^sgc_missing$"      # timings and bookkeeping (sgc_missing was added after the first runs)
discrete <- c("sgc_df", "k_cv", "g10_eig_rank", "corrected_used")   # choices made by comparing criteria (can flip in near ties)
cmp <- function(new, old, label) {
  o <- old[old$ID == new$ID & old$rep == new$rep, , drop = FALSE]
  if (!nrow(o)) return(data.frame(case = label, columns = 0, exact = 0, max_abs_diff = NA, worst = "no stored row", choices_changed = ""))
  cols <- setdiff(intersect(names(new), names(o)), c("ID", "rep")); cols <- cols[!grepl(skip, cols)]
  cols <- cols[!vapply(cols, function(cc) all(is.na(old[[cc]])), TRUE)]            # columns not recorded in the original runs
  a <- suppressWarnings(as.numeric(new[1, cols])); b <- suppressWarnings(as.numeric(o[1, cols]))
  d <- abs(a - b); d[is.na(a) & is.na(b)] <- 0; d[xor(is.na(a), is.na(b))] <- Inf; names(d) <- cols
  ch <- cols[cols %in% discrete & d > 0]; cont <- d[!cols %in% discrete]
  data.frame(case = label, columns = length(cols), exact = sum(d < 1e-6), max_abs_diff = max(cont), worst = names(cont)[which.max(cont)],
             choices_changed = paste(ch, collapse = " "))
}
out <- list()
for (k in seq_len(nrow(cases))) {
  set <- get_setting(cases$ID[k]); r <- cases$rep[k]; t0 <- proc.time()[3]
  res <- switch(set$block, SM = run_main_replicate(set, r), SL = run_logis_replicate(set, r), SX = run_supp_replicate(set, r))
  lab <- sprintf("%s rep %d", cases$ID[k], r)
  if (set$block == "SM") { out[[length(out) + 1]] <- cmp(res$main, st$main, paste(lab, "[main]"))
    if (!is.null(res$dey)) { m <- out[[length(out)]]; x <- cmp(res$dey, st$dey, paste(lab, "[Dey et al.]"))
      if (grepl("sgc_df", m$choices_changed)) x$choices_changed <- "sgc_df (main row)"     # the Dey et al. variants use the same df
      out[[length(out) + 1]] <- x }
  } else out[[length(out) + 1]] <- cmp(res$row, st[[set$block]], lab)
  cat(sprintf("%-60s %5.0f s\n", lab, proc.time()[3] - t0))
}
tab <- do.call(rbind, out); options(width = 200); print(tab, row.names = FALSE)
cat("\nexact: columns that agree to 1e-6. max_abs_diff: largest difference among the continuous columns.\n",
    "Estimates are reproduced to floating-point precision when the data are the same (R/eigen_signs.R); differences of\n",
    "1e-6 to 1e-3 come from the linear algebra library and the stopping rules of the optimizers. A choice made by comparing\n",
    "criteria (the df of Dey et al. by BIC, the spline basis by cross-validation) can flip when two values are nearly tied,\n",
    "and then the estimates of that method differ more.\n", sep = "")
ok <- !anyNA(tab$max_abs_diff) && all(tab$max_abs_diff < 1e-3 | nzchar(tab$choices_changed))
cat(if (ok) "\nAll replicates reproduced.\n" else "\nSome replicates differ beyond numerical precision; see the table.\n")
