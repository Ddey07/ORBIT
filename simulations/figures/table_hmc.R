## table_hmc.R -- supplementary table of the HMC check (diag.rds from diag_hmc.R) -> paper_stream/table_supp_hmc.tex
## Paths: inputs from SIM_RESULTS (default "stored", the released results; "results" after rerunning and summarize.R),
## outputs to SIM_OUTPUT (default "output"). Run from simulations/:  Rscript figures/<script>.R
inp <- function(f) file.path(Sys.getenv("SIM_RESULTS", "stored"), f)
outp <- function(f) { d <- Sys.getenv("SIM_OUTPUT", "output"); dir.create(d, showWarnings = FALSE, recursive = TRUE); file.path(d, f) }
suppressPackageStartupMessages(library(orbit))
suppressPackageStartupMessages(library(dplyr))
d <- readRDS(inp("hmc_diag.rds")); names(d) <- sub("\\.elapsed", "", names(d))
s <- d %>% filter(grepl("^Simulation", scenario)) %>% mutate(visits = ifelse(grepl("35-50", scenario), "35--50", "5--10"),
       sig = as.numeric(sub(".*sigma ", "", scenario))) %>% group_by(visits, sig) %>%
  summarise(k = n(), m = median(m), rhat = max(rhat_max), ess = median(ess_min), mc1 = median(mcse1), mc1max = max(mcse1), mc4 = median(mcse4),
            rmse = sqrt(mean(err)), t1 = 1000 * mean(t_cur), t4 = 1000 * mean(t_4), .groups = "drop") %>% arrange(desc(visits == "5--10"), sig)
sp <- d %>% filter(grepl("^SPACES", scenario)) %>% summarise(k = n(), m = median(m), rhat = max(rhat_max), ess = median(ess_min), mc1 = median(mcse1),
       mc1max = max(mcse1), mc4 = median(mcse4), t1 = 1000 * mean(t_cur), t4 = 1000 * mean(t_4))
f3 <- function(x) sprintf("%.3f", x)
rows <- sprintf("%s & %s & %d & %g & %.2f & %.0f & %s & %s & %s & %.2f & %.0f & %.0f \\\\", ifelse(s$sig == 0, s$visits, ""), as.character(s$sig), s$k, s$m, s$rhat, s$ess,
                f3(s$mc1), f3(s$mc1max), f3(s$mc4), s$rmse, s$t1, s$t4)
rows <- c(rows, "\\addlinespace", sprintf("\\multicolumn{2}{l}{SPACES, energetic} & %d & %.0f & %.2f & %.0f & %s & %s & %s & --- & %.0f & %.0f \\\\", sp$k, sp$m, sp$rhat, sp$ess,
                                          f3(sp$mc1), f3(sp$mc1max), f3(sp$mc4), sp$t1, sp$t4))
writeLines(c("\\begin{table}[ht]", "\\centering",
  "\\caption{Check of the Hamiltonian Monte Carlo computation of $E(\\boldsymbol U_i\\mid\\boldsymbol W_i)$. Simulation: covariance B with the true parameters, uniform visits. SPACES: energetic, fitted multilevel model, all answers of an adolescent. $\\widehat R$ is the largest split-$\\widehat R$ over the 51 grid points and ESS the smallest bulk effective sample size over the grid (median over subjects), both from four chains with dispersed starting values, 1,000 burn-in and 500 kept draws each. MCSE is the integrated Monte Carlo standard error $\\{\\int \\mathrm{MCSE}^2(t)\\,dt\\}^{1/2}$ of the predicted trajectory, for one chain with 30 burn-in and 500 kept draws (median and maximum over subjects) and for four chains. RMSE is the root mean integrated squared error of the oracle prediction. Times are in milliseconds per subject on one core, for the whole sampling run.}",
  "\\label{tab:supp-hmc}", "\\footnotesize", "\\setlength{\\tabcolsep}{3.5pt}", "\\begin{tabular}{ll rr cr ccc c rr}", "\\toprule",
  " & & & & & & \\multicolumn{3}{c}{MCSE} & & \\multicolumn{2}{c}{Time (ms)} \\\\", "\\cmidrule(lr){7-9}\\cmidrule(lr){11-12}",
  "Visits & $\\sigma$ & Subjects & Answers & $\\widehat R$ & ESS & $1\\times500$ & max & $4\\times500$ & RMSE & $1\\times530$ & $4\\times1500$ \\\\", "\\midrule", rows,
  "\\bottomrule", "\\end{tabular}", "\\end{table}"), outp("table_supp_hmc.tex"))
print(as.data.frame(s), digits = 3); print(as.data.frame(sp), digits = 3)
cat("MCSE^2 / MSE (current):", range(s$mc1^2 / s$rmse^2), " MCSE / RMSE:", range(s$mc1 / s$rmse), "\n")
