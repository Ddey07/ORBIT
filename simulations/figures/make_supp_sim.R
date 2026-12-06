## make_supp_sim.R -- supplementary simulation figures and tables that come from the current runs
## (stream_replicates.csv: run_stream.R; deyc2_replicates.csv: run_deyc.R). Covariances as in the main text:
## A = rank 3 (code A1), B = rank 5 (code C), C = Matern (code B). Never averaged over covariances.
## Outputs: sim_supp_covariances.pdf, sim_supp_noise.pdf, table_supp_nongauss.tex, table_supp_rank.tex, table_supp_dey_target.tex
## Paths: inputs from SIM_RESULTS (default "stored", the released results; "results" after rerunning and summarize.R),
## outputs to SIM_OUTPUT (default "output"). Run from simulations/:  Rscript figures/<script>.R
inp <- function(f) file.path(Sys.getenv("SIM_RESULTS", "stored"), f)
outp <- function(f) { d <- Sys.getenv("SIM_OUTPUT", "output"); dir.create(d, showWarnings = FALSE, recursive = TRUE); file.path(d, f) }
suppressPackageStartupMessages(library(orbit))
suppressPackageStartupMessages({ library(dplyr); library(tidyr); library(ggplot2) })
source("R/dgp.R")
fam <- "Latin Modern Roman"
th <- theme_bw(base_size = 9, base_family = fam) +
  theme(panel.grid.minor = element_blank(), strip.background = element_blank(), strip.text = element_text(size = 9))
main_cov <- c("A1", "C", "B"); covlab <- c(A1 = "A: rank 3", C = "B: rank 5", B = "C: Mat\u00e9rn"); covtex <- c(A1 = "A", C = "B", B = "C")

## ---------------- Figure: the three latent covariances
tg <- seq(0, 1, length.out = 101)
hh <- bind_rows(lapply(main_cov, function(cv) expand.grid(s = tg, t = tg) %>% mutate(v = as.vector(get_cov(cv)(tg, tg)), cov = covlab[cv]))) %>%
  mutate(cov = factor(cov, covlab[main_cov]))
p1 <- ggplot(hh, aes(s, t, z = v)) + geom_raster(aes(fill = v)) +
  geom_contour(breaks = round(seq(-0.4, 0.8, by = 0.1), 1), colour = "grey20", linewidth = 0.15, alpha = 0.6) + facet_wrap(~cov, nrow = 1) + coord_equal(expand = FALSE) +
  scale_fill_gradientn(colours = c("#2166AC", "#92C5DE", "#F7F7F7", "#F4A582", "#D6604D", "#67001F"), values = scales::rescale(c(-0.5, -0.25, 0, 0.35, 0.7, 1), from = c(-0.5, 1)),
                       limits = c(-0.5, 1), breaks = c(-0.5, 0, 0.5, 1), oob = scales::squish) +
  scale_x_continuous(breaks = c(0, 0.5, 1)) + scale_y_continuous(breaks = c(0, 0.5, 1)) + labs(x = "s", y = "t", fill = expression(Sigma(s, t))) + th
ggsave(outp("sim_supp_covariances.pdf"), p1, width = 6.5, height = 2.4, device = cairo_pdf)

## ---------------- Figure: one trajectory from covariance A with 20 uniform visits at three noise levels
set.seed(20261201); smp <- make_kl_sampler("A1"); thr <- get_thresholds("i")
tt <- sort(runif(20)); xi <- rnorm(smp$K); eps <- rnorm(20)
z_t <- drop(smp$basis(tg) %*% xi); z_o <- drop(smp$basis(tt) %*% xi)
pts <- bind_rows(lapply(c(0, 0.5, 1), function(sg) { U <- z_o + sg * eps; A <- thr(tt)
  data.frame(t = tt, U = U, W = factor(1 + rowSums(U > A)), sig = sprintf("sigma == %s", sg)) }))
thl <- data.frame(t = rep(tg, 2), a = c(thr(tg)[, 1], thr(tg)[, 2]), l = rep(1:2, each = length(tg)))
p2 <- ggplot() + geom_line(data = thl, aes(t, a, group = l), linetype = "22", colour = "grey40", linewidth = 0.4) +
  geom_line(data = data.frame(t = tg, z = z_t), aes(t, z), colour = "black", linewidth = 0.6) +
  geom_point(data = pts, aes(t, U, colour = W), size = 1.6) + facet_wrap(~sig, nrow = 1, labeller = label_parsed) +
  scale_colour_manual(values = c(`1` = "#B2182B", `2` = "grey45", `3` = "#2166AC"), breaks = c("1", "2", "3"), name = "Category") +
  labs(x = "t", y = expression(Z[i](t) ~ "and" ~ U[ij])) + th + theme(legend.position = "bottom")
ggsave(outp("sim_supp_noise.pdf"), p2, width = 6.5, height = 2.6, device = cairo_pdf)

## ---------------- replicate data
d <- read.csv(inp("stream_replicates.csv")); p <- do.call(rbind, strsplit(d$ID, "_"))
d$cov <- p[, 2]; d$G <- p[, 7]; d$n <- as.integer(sub("n", "", p[, 9])); d$gap <- grepl("^T4", p[, 6]); d$sig <- d$sigma_true
d <- d %>% filter(cov %in% main_cov)
f2 <- function(x) sprintf("%.2f", x); f3 <- function(x) sprintf("%.3f", x)

## ---------------- Table: non-Gaussian errors (full coverage, n = 600), ORBIT fitted with the true error distribution.
## Bias of sigma_hat and RMISE of Sigma_hat only: the predictions of this run used the Gaussian conditional mean, so they are not
## reported here (prediction under logistic errors, by importance sampling, is in Table 1 from run SL). sigma = 0 is the same for all G.
glab <- c(G1 = "Gaussian", G2 = "Logistic", G3 = "Student $t_5$")
ng <- d %>% filter(!gap, n == 600, G %in% names(glab)) %>% group_by(cov, G, sig) %>%
  summarise(bias = mean(ocv_sigma - sig), rmise = sqrt(mean(ocv_ISE_Sigma)), .groups = "drop")
sg <- sort(unique(ng$sig))
rows <- c(); for (cv in main_cov) for (g in names(glab)) {
  x <- ng %>% filter(cov == cv, G == g); b <- sapply(sg, function(v) if (any(x$sig == v)) f3(x$bias[x$sig == v]) else "---")
  m <- sapply(sg, function(v) if (any(x$sig == v)) f3(x$rmise[x$sig == v]) else "---")
  rows <- c(rows, sprintf("%s & %s & %s & %s \\\\", if (g == "G1") covtex[cv] else "", glab[g], paste(b, collapse = " & "), paste(m, collapse = " & "))) }
hdr <- paste(rep(paste0("$", sg, "$"), 2), collapse = " & ")
writeLines(c("\\begin{table}[ht]", "\\centering",
  "\\caption{ORBIT under non-Gaussian errors, full coverage, $n=600$. ORBIT is fitted with the true error distribution. Bias of $\\widehat\\sigma$ and RMISE of $\\widehat\\Sigma$ at each noise level $\\sigma$. At $\\sigma=0$ the error distribution plays no role.}",
  "\\label{tab:supp-nongauss}", "\\small", "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{ll cccc cccc}", "\\toprule",
  " & & \\multicolumn{4}{c}{Bias of $\\widehat\\sigma$} & \\multicolumn{4}{c}{RMISE of $\\widehat\\Sigma$} \\\\",
  "\\cmidrule(lr){3-6}\\cmidrule(lr){7-10}", paste("Covariance & Errors &", hdr, "\\\\"), "\\midrule", rows, "\\bottomrule", "\\end{tabular}", "\\end{table}"),
  outp("table_supp_nongauss.tex"))
print(ng %>% filter(sig > 0) %>% group_by(cov, G) %>% summarise(maxabsbias = max(abs(bias)), rmin = min(rmise), rmax = max(rmise), .groups = "drop"))

## ---------------- Table: implied rank of the rank-10 ORBIT-R fit (minimum gap), mean and distribution
rk <- d %>% filter(gap, G == "G1") %>% mutate(r = pmin(pmax(g10_eig_rank, 2), 7))
rt <- rk %>% group_by(cov, n, sig) %>% summarise(mean = mean(g10_eig_rank), r3 = mean(g10_eig_rank == 3), r5 = mean(g10_eig_rank == 5), .groups = "drop")
rows <- c(); for (cv in main_cov) for (nn in c(300, 600)) {
  x <- rt %>% filter(cov == cv, n == nn) %>% arrange(sig)
  rows <- c(rows, sprintf("%s & %d & %s \\\\", if (nn == 300) covtex[cv] else "", nn, paste(sprintf("%.1f", x$mean), collapse = " & "))) }
writeLines(c("\\begin{table}[ht]", "\\centering",
  "\\caption{Mean implied rank of the rank-10 ORBIT-R fit under the minimum gap: the number of eigenvalues of $\\widehat\\Sigma$ above 2\\% of its trace. Covariance A has rank 3, covariance B rank 5, and the Mat\\'ern covariance C infinite rank.}",
  "\\label{tab:supp-rank}", "\\small", "\\begin{tabular}{llcccc}", "\\toprule",
  " & & \\multicolumn{4}{c}{$\\sigma$} \\\\", "\\cmidrule(lr){3-6}", paste("Covariance & $n$ &", paste(sort(unique(rt$sig)), collapse = " & "), "\\\\"), "\\midrule", rows,
  "\\bottomrule", "\\end{tabular}", "\\end{table}"), outp("table_supp_rank.tex"))
print(rt %>% filter(n == 600), n = 40)

## ---------------- Table: Dey et al. against Sigma and against its own target c * Sigma (26-point grid, n = 600)
y <- read.csv(inp("deyc2_replicates.csv")) %>% select(ID, rep, raw = sgc_ISE_raw, own = sgc_ISE_c)
dt <- d %>% filter(G == "G1", n == 600) %>% select(ID, rep, cov, gap, sig) %>% inner_join(y, by = c("ID", "rep")) %>%
  group_by(cov, gap, sig) %>% summarise(raw = sqrt(mean(raw, na.rm = TRUE)), own = sqrt(mean(own, na.rm = TRUE)), .groups = "drop")
rows <- c(); for (cv in main_cov) for (g in c(FALSE, TRUE)) {
  x <- dt %>% filter(cov == cv, gap == g) %>% arrange(sig)
  cells <- c(f3(x$raw[1]), unlist(lapply(2:nrow(x), function(k) c(f3(x$raw[k]), f3(x$own[k])))))
  rows <- c(rows, sprintf("%s & %s & %s \\\\", if (!g) covtex[cv] else "", if (g) "Minimum gap" else "Full coverage", paste(cells, collapse = " & "))) }
writeLines(c("\\begin{table}[ht]", "\\centering",
  "\\caption{Root mean integrated squared error (RMISE) of the covariance estimate of \\citet{dey2024}, as published, against $\\Sigma$ and against its own target $c\\,\\Sigma$ (with unit diagonal), on a 26-point grid at $n=600$. At $\\sigma=0$ the two targets coincide.}",
  "\\label{tab:supp-dey-target}", "\\footnotesize", "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{llccccccc}", "\\toprule",
  " & & $\\sigma=0$ & \\multicolumn{2}{c}{$\\sigma=0.25$} & \\multicolumn{2}{c}{$\\sigma=0.5$} & \\multicolumn{2}{c}{$\\sigma=1$} \\\\",
  "\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}",
  "Covariance & Design & Both & $\\Sigma$ & $c\\,\\Sigma$ & $\\Sigma$ & $c\\,\\Sigma$ & $\\Sigma$ & $c\\,\\Sigma$ \\\\", "\\midrule", rows,
  "\\bottomrule", "\\end{tabular}", "\\end{table}"), outp("table_supp_dey_target.tex"))
print(dt, n = 30)

