## make_sim_figures.R -- main-text simulation figures and Table 1 for Section 6, and the supplementary
## comparison with the Adjusted Dey et al. method (revision after Ana-Maria's comments, 2026-12-02).
## Inputs: stream_replicates.csv (summarize_stream.R, block SM), deyc2_replicates.csv (run_deyc.R: Dey et al. as published,
## prediction under its own model, and the Adjusted Dey et al. variant), and, when present, logis_replicates.csv
## (summarize_logis.R, block SL: logistic errors under full coverage, prediction by importance sampling).
## Main covariances: A = rank 3 (code A1), B = rank 5 (C), C = Matern (B). Never average over covariances.
## Covariance error: RMISE = {E int int (Sigma_hat - Sigma)^2}^{1/2}, the root mean Hilbert-Schmidt error, estimated by
## the square root of the mean ISE over the 100 data sets. Relative RMISE = RMISE / ||Sigma||_HS.
## Monte Carlo SE of a mean ratio = SD over data sets / sqrt(number of data sets with a value).
## Paths: inputs from SIM_RESULTS (default "stored", the released results; "results" after rerunning and summarize.R),
## outputs to SIM_OUTPUT (default "output"). Run from simulations/:  Rscript figures/<script>.R
inp <- function(f) file.path(Sys.getenv("SIM_RESULTS", "stored"), f)
outp <- function(f) { d <- Sys.getenv("SIM_OUTPUT", "output"); dir.create(d, showWarnings = FALSE, recursive = TRUE); file.path(d, f) }
suppressPackageStartupMessages(library(orbit))
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
d <- read.csv(inp("stream_replicates.csv"))
p <- do.call(rbind, strsplit(d$ID, "_")); d$cov <- p[, 2]; d$G <- p[, 7]; d$n <- as.integer(sub("n", "", p[, 9]))
d$design <- ifelse(grepl("^T4", p[, 6]), "gap", "fc")
d$sig <- d$sigma_true
dy <- read.csv(inp("deyc2_replicates.csv")) %>% select(ID, rep, dey_pred = sgc_pred_MISE, adj_ise = sgcc_ISE51, adj_pred = sgcc_pred_MISE, c_hat = sgc_c_hat, adj_sigma = sgcc_sigma)
d <- d %>% left_join(dy, by = c("ID", "rep"))
main_cov <- c("A1", "C", "B")
covlab <- c(A1 = "A: rank 3", C = "B: rank 5", B = "C: Mat\u00e9rn"); covtex <- c(A1 = "A", C = "B", B = "C")
deslab <- c(fc = "Full~coverage", gap = "Minimum~gap~(delta[0]==\"0.10\")")   # plotmath strip labels
fam <- "Latin Modern Roman"
th <- theme_bw(base_size = 9, base_family = fam) +
  theme(panel.grid.minor = element_blank(), panel.grid.major.x = element_blank(), strip.background = element_blank(),
        legend.position = "bottom", legend.margin = margin(0, 0, 0, 0), strip.text = element_text(size = 9))
mcol <- c(ORBIT = "#1f77b4", `ORBIT-R` = "#E66100", `Dey et al.` = "#d62728", `Adjusted Dey et al.` = "#7b3294")
mlt <- c(ORBIT = "solid", `ORBIT-R` = "22", `Dey et al.` = "12", `Adjusted Dey et al.` = "42")
mpch <- c(ORBIT = 16, `ORBIT-R` = 15, `Dey et al.` = 18, `Adjusted Dey et al.` = 17)
g1 <- d %>% filter(G == "G1", cov %in% main_cov) %>% mutate(design = factor(deslab[design], deslab))

## ---------------- Figure 1: estimation error of sigma_hat at n = 600 (ORBIT, ORBIT-R)
s <- bind_rows(g1 %>% transmute(design, cov, sig, n, method = "ORBIT", err = ocv_sigma - sig),
               g1 %>% filter(design == deslab["gap"]) %>% transmute(design, cov, sig, n, method = "ORBIT-R", err = g10_sigma - sig)) %>%
  filter(n == 600) %>% mutate(method = factor(method, c("ORBIT", "ORBIT-R")), cov = factor(covlab[cov], covlab[main_cov]))
p1 <- ggplot(s, aes(factor(sig), err, fill = method)) +
  geom_hline(yintercept = 0, linetype = "22", colour = "grey25", linewidth = 0.4) +
  geom_boxplot(outlier.size = 0.4, linewidth = 0.3, width = 0.7, position = position_dodge2(preserve = "single")) +
  facet_grid(design ~ cov, labeller = labeller(design = label_parsed)) + scale_fill_manual(values = mcol[c("ORBIT", "ORBIT-R")]) +
  labs(x = expression("True noise standard deviation " * sigma), y = expression("Estimation error " * hat(sigma) - sigma), fill = NULL) + th
ggsave(outp("sim_sigma.pdf"), p1, width = 6.5, height = 4.2, device = cairo_pdf)

## ---------------- Figures 2-3: RMISE of Sigma_hat against n, one figure per design (ORBIT, ORBIT-R, Dey et al.)
long <- bind_rows(g1 %>% transmute(design, cov, sig, n, method = "ORBIT", ise = ocv_ISE_Sigma, pred = ocv_pred_MISE / oracle_pred_MISE),
                  g1 %>% filter(design == deslab["gap"]) %>% transmute(design, cov, sig, n, method = "ORBIT-R", ise = g10_ISE_Sigma, pred = g10_pred_MISE / oracle_pred_MISE),
                  g1 %>% transmute(design, cov, sig, n, method = "Dey et al.", ise = sgc_ISE_Sigma, pred = dey_pred / oracle_pred_MISE),
                  g1 %>% transmute(design, cov, sig, n, method = "Adjusted Dey et al.", ise = adj_ise, pred = adj_pred / oracle_pred_MISE)) %>%
  mutate(method = factor(method, names(mcol)), sigl = factor(paste0("sigma == ", sig), paste0("sigma == ", sort(unique(sig)))),
         covl = factor(covlab[cov], covlab[main_cov]))
agg <- long %>% group_by(design, cov, covl, sig, sigl, n, method) %>%
  summarise(rmise = sqrt(mean(ise, na.rm = TRUE)), pred_se = sd(pred, na.rm = TRUE) / sqrt(sum(!is.na(pred))), pred = mean(pred, na.rm = TRUE), .groups = "drop")
source("R/dgp.R"); gg <- seq(0, 1, length.out = 51); hh <- gg[2] - gg[1]; ww <- rep(hh, 51); ww[c(1, 51)] <- hh / 2
hsS <- sapply(main_cov, function(cv) sqrt(sum(outer(ww, ww) * get_cov(cv)(gg, gg)^2)))   # ||Sigma||_HS
agg <- agg %>% mutate(rel = rmise / hsS[cov])
lineplot <- function(dd, y, ylab, logy = FALSE) {
  q <- ggplot(dd, aes(n, .data[[y]], colour = method, linetype = method, shape = method)) + geom_line(linewidth = 0.5) + geom_point(size = 1.6) +
    facet_grid(covl ~ sigl, labeller = labeller(sigl = label_parsed)) + scale_x_continuous(breaks = c(100, 300, 600)) +
    scale_colour_manual(values = mcol, drop = TRUE) + scale_linetype_manual(values = mlt, drop = TRUE) + scale_shape_manual(values = mpch, drop = TRUE) +
    labs(x = "Sample size n", y = ylab, colour = NULL, linetype = NULL, shape = NULL) + th
  if (logy) q + scale_y_log10() else q }
main_m <- c("ORBIT", "ORBIT-R", "Dey et al.")
for (ds in c("fc", "gap")) {
  dd <- agg %>% filter(design == deslab[ds], method %in% main_m) %>% droplevels()
  ggsave(outp(sprintf("sim_mise_%s.pdf", if (ds == "fc") "fullcov" else "gap")), lineplot(dd, "rmise", expression("RMISE of " * hat(Sigma)), TRUE),
         width = 6.5, height = 5, device = cairo_pdf)
}
write.csv(agg, outp("sim_main_summary.csv"), row.names = FALSE)

## ---------------- numbers for the text (n = 600 unless stated)
options(width = 220)
cat("\n== sigma_hat bias (mean of sigma_hat - sigma), n = 600\n")
print(s %>% group_by(design, cov, method, sig) %>% summarise(bias = mean(err), sd = sd(err), .groups = "drop") %>%
        pivot_wider(names_from = sig, values_from = c(bias, sd)) %>% as.data.frame(), digits = 2)
cat("\n== ORBIT sigma_hat bias by n, full coverage\n")
print(g1 %>% filter(design == deslab["fc"]) %>% group_by(cov, sig, n) %>% summarise(bias = mean(ocv_sigma - sig), .groups = "drop") %>%
        pivot_wider(names_from = n, values_from = bias) %>% as.data.frame(), digits = 2)
cat("\n== RMISE and relative RMISE (% of ||Sigma||_HS)\n")
print(agg %>% filter(method != "Adjusted Dey et al.") %>% select(design, cov, sig, n, method, rmise, rel) %>% mutate(rel = round(100 * rel, 1)) %>%
        pivot_wider(names_from = method, values_from = c(rmise, rel)) %>% arrange(design, cov, sig, n) %>% as.data.frame(), digits = 3)
cat("\n== ratio of RMISE at n = 100 to n = 600 (ORBIT, full coverage)\n")
print(agg %>% filter(design == deslab["fc"], method == "ORBIT", n %in% c(100, 600)) %>% select(cov, sig, n, rmise) %>%
        pivot_wider(names_from = n, values_from = rmise) %>% mutate(ratio = `100` / `600`) %>% as.data.frame(), digits = 3)
cat("\n== gap: RMISE ORBIT-R / ORBIT and Dey / best ORBIT, n = 600\n")
print(agg %>% filter(design == deslab["gap"], n == 600) %>% select(cov, sig, method, rmise) %>% pivot_wider(names_from = method, values_from = rmise) %>%
        mutate(R_over_O = `ORBIT-R` / ORBIT, Dey_over_best = `Dey et al.` / pmin(ORBIT, `ORBIT-R`)) %>% as.data.frame(), digits = 3)
cat("\n== full coverage: RMISE Dey / ORBIT, n = 600\n")
print(agg %>% filter(design == deslab["fc"], n == 600) %>% select(cov, sig, method, rmise) %>% pivot_wider(names_from = method, values_from = rmise) %>%
        mutate(D_over_O = `Dey et al.` / ORBIT, A_over_O = `Adjusted Dey et al.` / ORBIT) %>% as.data.frame(), digits = 3)

## ---------------- Table 1: prediction error relative to the oracle; n = 100 and 600; covariances A, B, C stacked;
## full coverage (Gaussian and, when available, logistic errors) and minimum gap (Gaussian). sigma = 0 once per design.
pr <- agg %>% filter(method %in% main_m, n %in% c(100, 600), sig %in% c(0, 0.25, 1)) %>%
  transmute(des = ifelse(design == deslab["fc"], "fc", "gap"), cov, sig, err = "Gaussian", n, method = as.character(method), pred, pred_se)
has_logis <- file.exists("logis_replicates.csv")
if (has_logis) {
  lg <- read.csv(inp("logis_replicates.csv")); q <- do.call(rbind, strsplit(lg$ID, "_"))
  lg <- lg %>% mutate(cov = q[, 2], n = as.integer(sub("n", "", q[, 9])), sig = sigma_true) %>% filter(cov %in% main_cov)
  lg <- bind_rows(lg %>% transmute(cov, sig, n, method = "ORBIT", r = ocv_pred_MISE / oracle_pred_MISE),
                  lg %>% transmute(cov, sig, n, method = "Dey et al.", r = sgc_pred_MISE / oracle_pred_MISE)) %>%
    group_by(cov, sig, n, method) %>% summarise(pred = mean(r, na.rm = TRUE), pred_se = sd(r, na.rm = TRUE) / sqrt(sum(!is.na(r))), .groups = "drop") %>%
    mutate(des = "fc", err = "Logistic")
  pr <- bind_rows(pr, lg)
}
fmt <- function(v, se) ifelse(is.na(v), "---", paste0(sprintf("%.2f", v), "\\,{\\scriptsize(", sub("^0", "", sprintf("%.3f", se)), ")}"))
cellrow <- function(x) {                          # x: rows for one (cov, des, err, sig); 6 cells, bold = best within each n
  out <- c(); for (nn in c(100, 600)) {
    v <- sapply(main_m, function(m) { y <- x$pred[x$n == nn & x$method == m]; if (length(y)) y else NA })
    se <- sapply(main_m, function(m) { y <- x$pred_se[x$n == nn & x$method == m]; if (length(y)) y else NA })
    f <- fmt(v, se); b <- !is.na(v) & sprintf("%.2f", v) == sprintf("%.2f", min(v, na.rm = TRUE))
    f[b] <- sub("^([0-9.]+)", "\\\\textbf{\\1}", f[b]); out <- c(out, f) }
  out }
spec <- rbind(data.frame(des = "fc", err = "Gaussian", sig = c(0, 0.25, 1)),
              if (has_logis) data.frame(des = "fc", err = "Logistic", sig = c(0.25, 1)),
              data.frame(des = "gap", err = "Gaussian", sig = c(0, 0.25, 1)))
rows <- c()
for (cv in main_cov) {
  for (k in seq_len(nrow(spec))) { sp <- spec[k, ]
    x <- pr %>% filter(cov == cv, des == sp$des, err == sp$err, sig == sp$sig)
    first_des <- k == 1 || spec$des[k - 1] != sp$des
    rows <- c(rows, sprintf("%s & %s & %s & %s & %s \\\\", if (k == 1) covtex[cv] else "",
                            if (first_des) (if (sp$des == "fc") "Full coverage" else "Minimum gap") else "",
                            if (sp$sig == 0) "---" else sp$err, format(sp$sig), paste(cellrow(x), collapse = " & "))) }
  if (cv != tail(main_cov, 1)) rows <- c(rows, "\\addlinespace")
}
cap <- paste0("Prediction error of the latent trajectories relative to the oracle predictor for covariances A (rank 3), B (rank 5) and C (Mat\\'ern), ",
  "at $n=100$ and $n=600$ subjects. Dey et al.\\ is the copula method of \\citet{dey2024} as published. ORBIT-R is fitted only under the minimum gap ($\\delta_0=0.10$)",
  if (has_logis) ", and logistic errors are used only under full coverage" else "",
  ". Monte Carlo standard errors over the 100 data sets are given in parentheses. Bold marks the smallest error for each setting and sample size.")
tab <- c("\\begin{table}[!t]", "\\centering", paste0("\\caption{", cap, "}"), "\\label{tab:sim-pred}", "\\footnotesize", "\\setlength{\\tabcolsep}{2.5pt}",
  "\\begin{tabular}{llll ccc@{\\hspace{10pt}}ccc}", "\\toprule",
  " & & & & \\multicolumn{3}{c}{$n=100$} & \\multicolumn{3}{c}{$n=600$} \\\\", "\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}",
  "Cov. & Design & Errors & $\\sigma$ & ORBIT & ORBIT-R & Dey et al. & ORBIT & ORBIT-R & Dey et al. \\\\", "\\midrule", rows,
  "\\bottomrule", "\\end{tabular}", "\\end{table}")
writeLines(tab, outp("table_sim_pred.tex"))
cat("\n== Table 1 ranges\n")
print(pr %>% group_by(des, err, method, n) %>% summarise(min = min(pred, na.rm = TRUE), max = max(pred, na.rm = TRUE), .groups = "drop") %>% as.data.frame(), digits = 3)

## ---------------- Supplement: Adjusted Dey et al. (n = 600, Gaussian errors)
ad <- agg %>% filter(n == 600) %>% mutate(des = ifelse(design == deslab["fc"], "fc", "gap"))
sh <- g1 %>% filter(n == 600) %>% mutate(des = ifelse(design == deslab["fc"], "fc", "gap")) %>% group_by(des, cov, sig) %>%
  summarise(adj_sig = mean(adj_sigma, na.rm = TRUE), .groups = "drop")
rows <- c()
for (cv in main_cov) { for (ds in c("fc", "gap")) for (sg in sort(unique(ad$sig))) {
  x <- ad %>% filter(cov == cv, des == ds, sig == sg); g <- function(m, v) x[[v]][x$method == m]
  orb <- if (ds == "fc") g("ORBIT", "rel") else min(g("ORBIT", "rel"), g("ORBIT-R", "rel"))
  rel <- 100 * c(g("Dey et al.", "rel"), g("Adjusted Dey et al.", "rel"), orb); f <- sprintf("%.1f", rel)
  b <- sprintf("%.1f", rel) == sprintf("%.1f", min(rel)); f[b] <- paste0("\\textbf{", f[b], "}")
  pp <- c(g("Dey et al.", "pred"), g("Adjusted Dey et al.", "pred")); fp <- sprintf("%.2f", pp)
  bp <- fp == sprintf("%.2f", min(pp)); fp[bp] <- paste0("\\textbf{", fp[bp], "}")
  y <- sh %>% filter(cov == cv, des == ds, sig == sg)
  rows <- c(rows, sprintf("%s & %s & %s & %.2f & %s & %s \\\\", if (ds == "fc" && sg == 0) covtex[cv] else "",
                          if (sg == 0) (if (ds == "fc") "Full coverage" else "Minimum gap") else "", format(sg), y$adj_sig,
                          paste(f, collapse = " & "), paste(fp, collapse = " & "))) }
  if (cv != tail(main_cov, 1)) rows <- c(rows, "\\addlinespace") }
writeLines(c("\\begin{table}[ht]", "\\centering",
  "\\caption{The copula method of \\citet{dey2024} as published and the Adjusted Dey et al.\\ method, at $n=600$ with Gaussian errors. The column $\\widehat\\sigma$ gives the mean over the 100 data sets of the noise estimate $\\{(1-\\widehat c)/\\widehat c\\}^{1/2}$ of the adjusted method. The relative RMISE is the RMISE of $\\widehat\\Sigma$ in percent of $\\|\\Sigma\\|_{\\rm HS}$. The ORBIT column gives ORBIT under full coverage and the better of ORBIT and ORBIT-R under the minimum gap. Prediction errors are relative to the oracle predictor. Bold marks the smallest value in each group.}",
  "\\label{tab:supp-adjdey}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{lllc ccc cc}", "\\toprule",
  " & & & & \\multicolumn{3}{c}{Relative RMISE (\\%)} & \\multicolumn{2}{c}{Prediction ratio} \\\\", "\\cmidrule(lr){5-7}\\cmidrule(lr){8-9}",
  "Cov. & Design & $\\sigma$ & $\\widehat\\sigma$ & Dey et al. & Adjusted & ORBIT & Dey et al. & Adjusted \\\\", "\\midrule", rows,
  "\\bottomrule", "\\end{tabular}", "\\end{table}"), outp("table_supp_adjdey.tex"))
cat("\n== Adjusted Dey et al.: sigma_hat, n = 600\n"); print(as.data.frame(sh), digits = 3)
cat("\n== Adjusted vs published vs ORBIT, n = 600\n")
print(ad %>% filter(method %in% c("Dey et al.", "Adjusted Dey et al.", "ORBIT")) %>% select(des, cov, sig, method, rmise, pred) %>%
        pivot_wider(names_from = method, values_from = c(rmise, pred)) %>%
        mutate(adj_over_dey = `rmise_Adjusted Dey et al.` / `rmise_Dey et al.`, adj_over_orbit = `rmise_Adjusted Dey et al.` / rmise_ORBIT) %>% as.data.frame(), digits = 3)

## ---------------- Supplement: prediction error against n (ORBIT, ORBIT-R, Dey et al.), Gaussian errors
for (ds in c("fc", "gap")) {
  dd <- agg %>% filter(design == deslab[ds], method %in% main_m) %>% droplevels()
  ggsave(outp(sprintf("sim_pred_%s.pdf", if (ds == "fc") "fullcov" else "gap")),
         lineplot(dd, "pred", "Prediction error relative to the oracle") + geom_hline(yintercept = 1, colour = "grey55", linewidth = 0.3, linetype = "dotted"),
         width = 6.5, height = 5, device = cairo_pdf)
}
## ---------------- Supplement: effect of sigma_hat on Sigma_hat (full coverage): RMISE at sigma_hat / RMISE at the true sigma
cat("\n== RMISE(ORBIT at sigma_hat) / RMISE(same estimator at true sigma), full coverage\n")
print(g1 %>% filter(design == deslab["fc"]) %>% group_by(cov, sig, n) %>% summarise(r = sqrt(mean(ocv_ISE_Sigma) / mean(ISE_Sigma_true_sigma)), .groups = "drop") %>%
        summarise(min = min(r), max = max(r)))
cat("\n== ORBIT sigma_hat bias averaged over noise levels, by covariance and n (full coverage)\n")
print(g1 %>% filter(design == deslab["fc"]) %>% group_by(cov, n) %>% summarise(bias = mean(ocv_sigma - sig), .groups = "drop") %>% as.data.frame(), digits = 2)
