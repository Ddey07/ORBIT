## make_supp_further.R -- supplementary tables for further designs and covariances (run SX, supp_replicates.csv;
## summarize_supp.R). Section ssec:supp-further of the supplement.
## Covariances A = rank 3 (code A1), B = rank 5 (C), C = Matern (B), R9, R15. Never averaged over covariances.
## Main tables at n = 600, sigma in {0, 0.25, 1} (as Table 1): bias of sigma_hat, relative RMISE (% of ||Sigma||_HS) and prediction
## error relative to the oracle, for ORBIT, ORBIT-R (prompt schedules and minimum gap only) and Dey et al. as published.
## Dey et al. failure rates (no surface returned) by covariance, design and n.
## Paths: inputs from SIM_RESULTS (default "stored", the released results; "results" after rerunning and summarize.R),
## outputs to SIM_OUTPUT (default "output"). Run from simulations/:  Rscript figures/<script>.R
inp <- function(f) file.path(Sys.getenv("SIM_RESULTS", "stored"), f)
outp <- function(f) { d <- Sys.getenv("SIM_OUTPUT", "output"); dir.create(d, showWarnings = FALSE, recursive = TRUE); file.path(d, f) }
suppressPackageStartupMessages(library(orbit))
suppressPackageStartupMessages({ library(dplyr); library(tidyr) })
source("R/dgp.R")
s <- read.csv(inp("supp_replicates.csv")); p <- do.call(rbind, strsplit(s$ID, "_"))
dlev <- c("2-5 visits", "10-25 visits", "35-50 visits", "Front-loaded", "Clustered", "6 prompts", "4 prompts", "Uniform", "Minimum gap")
dtex <- c("2--5 visits", "10--25 visits", "35--50 visits", "Front-loaded", "Clustered", "6 prompts", "4 prompts", "Uniform", "Minimum gap")
names(dtex) <- dlev
s <- s %>% mutate(cov = p[, 2], sig = sigma_true, md = p[, 5], td = p[, 6], n = as.integer(sub("n", "", p[, 9])),
  design = case_when(md == "S1" ~ "2-5 visits", md == "M" ~ "10-25 visits", md == "D" ~ "35-50 visits", td == "T2" ~ "Front-loaded",
                     td == "T3" ~ "Clustered", md == "E6" ~ "6 prompts", md == "E4" ~ "4 prompts", td == "T1" ~ "Uniform", grepl("^T4", td) ~ "Minimum gap"),
  design = factor(design, dlev))
gg <- seq(0, 1, length.out = 51); hh <- gg[2] - gg[1]; ww <- rep(hh, 51); ww[c(1, 51)] <- hh / 2
hs <- sapply(unique(s$cov), function(cv) sqrt(sum(outer(ww, ww) * get_cov(cv)(gg, gg)^2)))
a <- s %>% group_by(cov, design, sig, n) %>% summarise(
  bO = mean(ocv_sigma - sig), bR = mean(g10_sigma - sig),
  rO = 100 * sqrt(mean(ocv_ISE_Sigma)) / hs[cov[1]], rR = 100 * sqrt(mean(g10_ISE_Sigma)) / hs[cov[1]],
  rD = 100 * sqrt(mean(sgc_ISE51, na.rm = TRUE)) / hs[cov[1]],
  pO = mean(ocv_pred_MISE / oracle_pred_MISE), pR = mean(g10_pred_MISE / oracle_pred_MISE),
  pD = mean(sgc_pred_MISE / oracle_pred_MISE, na.rm = TRUE), dfail = 100 * mean(sgc_missing), .groups = "drop")

na_ <- function(x) if (is.na(x) || is.nan(x)) "---" else x
cell <- function(v, d) ifelse(is.na(v) | is.nan(v), "---", sprintf(paste0("%.", d, "f"), v))
bold_min <- function(f, v) { ok <- !is.na(v) & !is.nan(v); if (!any(ok)) return(f)
  m <- min(as.numeric(f[ok])); b <- ok & suppressWarnings(as.numeric(f)) == m; f[b] <- paste0("\\textbf{", f[b], "}"); f }
row_cells <- function(x) {
  b <- cell(c(x$bO, x$bR), 3)
  if (!is.na(x$bR)) { bb <- bold_min(sprintf("%.3f", abs(c(x$bO, x$bR))), c(x$bO, x$bR))
    b[grepl("textbf", bb)] <- paste0("\\textbf{", b[grepl("textbf", bb)], "}") }   # bold only when both are fitted
  r <- bold_min(cell(c(x$rO, x$rR, x$rD), 1), c(x$rO, x$rR, x$rD))
  q <- bold_min(cell(c(x$pO, x$pR, x$pD), 2), c(x$pO, x$pR, x$pD))
  paste(c(b, r, q), collapse = " & ") }
hdr <- c("\\toprule",
  " & & \\multicolumn{2}{c}{Bias of $\\widehat\\sigma$} & \\multicolumn{3}{c}{Relative RMISE (\\%)} & \\multicolumn{3}{c}{Prediction ratio} \\\\",
  "\\cmidrule(lr){3-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}",
  "Design & $\\sigma$ & ORBIT & ORBIT-R & ORBIT & ORBIT-R & Dey et al. & ORBIT & ORBIT-R & Dey et al. \\\\", "\\midrule")
sigs <- c(0, 0.25, 1)
mk_rows <- function(cv, designs) { rows <- c()
  for (k in seq_along(designs)) { ds <- designs[k]
    for (sg in sigs) { x <- a %>% filter(cov == cv, design == ds, sig == sg, n == 600)
      rows <- c(rows, sprintf("%s & %s & %s \\\\", if (sg == 0) dtex[ds] else "", format(sg), row_cells(x))) }
    if (k < length(designs)) rows <- c(rows, "\\addlinespace[2pt]") }
  rows }
write_tab <- function(file, label, cap, rows) writeLines(c("\\begin{table}[ht]", "\\centering", paste0("\\caption{", cap, "}"), paste0("\\label{", label, "}"),
  "\\footnotesize", "\\setlength{\\tabcolsep}{3.5pt}", "\\begin{tabular}{ll cc ccc ccc}", hdr, rows, "\\bottomrule", "\\end{tabular}", "\\end{table}"), file)
capf <- function(name) paste0("Further designs for covariance ", name, ", at $n=600$ with Gaussian errors. Each subject has 5 to 10 uniform visits unless stated otherwise: 2 to 5, 10 to 25 or 35 to 50 uniform visits, 5 to 10 front-loaded or clustered visits, or one day of six or four prompts. ",
  "ORBIT-R is fitted only under the prompt schedules. The relative RMISE is the RMISE of $\\widehat\\Sigma$ in percent of $\\|\\Sigma\\|_{\\rm HS}$, and prediction errors are relative to the oracle predictor. Bold marks the smaller absolute bias of ORBIT and ORBIT-R where both are fitted, and the smallest RMISE and prediction error in each row.")
d7 <- dlev[1:7]
write_tab(outp("table_supp_further_A.tex"), "tab:supp-further-A", capf("A (rank 3)"), mk_rows("A1", d7))
write_tab(outp("table_supp_further_B.tex"), "tab:supp-further-B", capf("B (rank 5)"), mk_rows("C", d7))
write_tab(outp("table_supp_further_C.tex"), "tab:supp-further-C", capf("C (Mat\\'ern)"), mk_rows("B", d7))
## R9 and R15: uniform visits and minimum gap
rows <- c(); for (cv in c("R9", "R15")) { rows <- c(rows, sprintf("\\multicolumn{10}{l}{\\emph{Rank %s}} \\\\", sub("R", "", cv)), mk_rows(cv, c("Uniform", "Minimum gap")))
  if (cv == "R9") rows <- c(rows, "\\addlinespace") }
write_tab(outp("table_supp_further_R.tex"), "tab:supp-further-R",
  "Covariances of rank 9 and 15 at $n=600$ with Gaussian errors and 5 to 10 visits per subject, uniform or with a minimum gap of $\\delta_0=0.10$. ORBIT-R is fitted only under the minimum gap. Columns as in Table~\\ref{tab:supp-further-A}.", rows)
## Dey et al. failure rates (% of data sets without a surface)
fl <- a %>% filter(cov %in% c("A1", "C", "B"), design %in% d7) %>% group_by(cov, design, n) %>% summarise(f = mean(dfail), .groups = "drop")
rows <- c(); for (ds in d7) { if (all(fl$f[fl$design == ds] == 0)) next; x <- sapply(c("A1", "C", "B"), function(cv) sapply(c(100, 300, 600), function(nn) round(fl$f[fl$cov == cv & fl$design == ds & fl$n == nn])))
  rows <- c(rows, sprintf("%s & %s \\\\", dtex[ds], paste(as.vector(x), collapse = " & "))) }
writeLines(c("\\begin{table}[ht]", "\\centering",
  "\\caption{Percentage of data sets in which the copula method of \\citet{dey2024} returned no covariance estimate, by design, covariance and number of subjects $n$, averaged over the four noise levels. Designs without failures are omitted. ORBIT and ORBIT-R returned an estimate for every data set.}",
  "\\label{tab:supp-dey-fail}", "\\small", "\\begin{tabular}{l ccc ccc ccc}", "\\toprule",
  " & \\multicolumn{3}{c}{Covariance A} & \\multicolumn{3}{c}{Covariance B} & \\multicolumn{3}{c}{Covariance C} \\\\", "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}",
  "Design & 100 & 300 & 600 & 100 & 300 & 600 & 100 & 300 & 600 \\\\", "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}"), outp("table_supp_dey_fail.tex"))
saveRDS(a, outp("supp_further_summary.rds"))
## numbers for the text
options(width = 220)
x <- a %>% filter(n == 600, sig %in% sigs) %>% mutate(covp = c(A1 = "A", C = "B", B = "C", R9 = "R9", R15 = "R15")[cov])
print(x %>% group_by(covp, design) %>% summarise(bO = paste(range(round(bO, 3)), collapse = ".."), bR = paste(range(round(bR, 3)), collapse = ".."),
  rO = paste(range(round(rO, 1)), collapse = ".."), rR = paste(range(round(rR, 1)), collapse = ".."), rD = paste(range(round(rD, 1)), collapse = ".."),
  pO = paste(range(round(pO, 2)), collapse = ".."), pR = paste(range(round(pR, 2)), collapse = ".."), pD = paste(range(round(pD, 2)), collapse = ".."), .groups = "drop") %>% as.data.frame())
cat("ORBIT-R fits with sigma_hat > 3:", sum(s$g10_sigma > 3, na.rm = TRUE), "of", sum(!is.na(s$g10_sigma)), "\n")
print(s %>% filter(g10_sigma > 3) %>% count(design, n))
