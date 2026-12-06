## check_real.R -- authors' check that the pipeline reproduces the paper on the real SPACES data.
##   Rscript tools/check_real.R <cache_real> <output_real> <paper results dir> <paper figure dir>
## <paper results dir> holds the results of the original analysis (orbit_results.rds, ml_clock_<item>.rds); <paper figure dir>
## the PDF figures of the paper. Compares (1) the fitted models and predicted curves, (2) the summaries, (3) the numbers quoted
## in the paper, (4) the figures, rasterized at 100 dpi (needs pdftoppm).
## Schedule time and clock time must agree exactly. On hours since waking, the original ORBIT-R fits were started from an
## earlier version of the single-level fit, so the refits differ slightly (Sigma by < 2e-3); they are checked with tolerances
## and must give the same reported numbers (decomposition table and the two timing slopes of the supplement).
suppressPackageStartupMessages({ library(dplyr); library(orbit) })
source("R/spaces_data.R")
a <- commandArgs(TRUE); if (length(a) < 4) stop("usage: Rscript tools/check_real.R <cache_real> <output_real> <paper results dir> <paper figure dir>")
cache <- a[1]; out <- a[2]; rdir <- a[3]; fdir <- a[4]
r <- suppressWarnings(readRDS(file.path(rdir, "orbit_results.rds"))); fin <- r$final
md <- function(x, y) if (is.null(x) || is.null(y)) NA_real_ else max(abs(as.matrix(x) - as.matrix(y)), na.rm = TRUE)
rows <- list(); add <- function(what, d, tol) rows[[length(rows) + 1]] <<- data.frame(check = what, max_abs_diff = d, tolerance = tol, ok = !is.na(d) && d <= tol)

## (1) fits and predictions
for (it in SP$items) {
  s <- readRDS(file.path(cache, sprintf("fit_sched_%s.rds", it))); ref <- fin$sched_fits[[it]]; rp <- fin$sched_pred[[it]]
  add(sprintf("schedule, %s: ORBIT-R sigma, Sigma_Z, Sigma_X", it), max(md(s$joint$sigma, ref$joint$sigma), md(s$joint$SigmaZ, ref$joint$SigmaZ), md(s$joint$SigmaX, ref$joint$SigmaX)), 1e-10)
  add(sprintf("schedule, %s: ORBIT sigma, Sigma_Z, Sigma_X", it), max(md(s$two_step$sigma, ref$two_step$sigma), md(s$two_step$SigmaZ, ref$two_step$SigmaZ), md(s$two_step$SigmaX, ref$two_step$SigmaX)), 1e-10)
  add(sprintf("schedule, %s: thresholds and category probabilities", it), max(md(s$A, rp$A), md(s$P, rp$P)), 1e-10)
  add(sprintf("schedule, %s: predicted Z_i and X_ij (HMC)", it), max(md(s$Zhat, rp$Zhat[rownames(s$Zhat), ]), md(s$Xhat, rp$Xhat[rownames(s$Xhat), ])), 1e-8)
  w <- file.path(cache, sprintf("fit_wake_%s.rds", it))
  if (file.exists(w)) { s <- readRDS(w); ref <- r$mlS[[it]]; rp <- r$mlp[[it]]
    add(sprintf("waking, %s: ORBIT (two-step)", it), max(md(s$two_step$sigma, ref$two_step$sigma), md(s$two_step$SigmaZ, ref$two_step$SigmaZ)), 1e-10)
    add(sprintf("waking, %s: ORBIT-R (different starting value)", it), max(md(s$joint$sigma, ref$joint$sigma), md(s$joint$SigmaZ, ref$joint$SigmaZ), md(s$joint$SigmaX, ref$joint$SigmaX)), 2e-3)
    add(sprintf("waking, %s: predicted Z_i and X_ij (one short chain)", it), max(md(s$Zhat, rp$Zhat[rownames(s$Zhat), ]), md(s$Xhat, rp$Xhat[rownames(s$Xhat), ])), 0.05) }
  cl <- file.path(cache, sprintf("fit_clock_%s.rds", it)); rc <- file.path(rdir, sprintf("ml_clock_%s.rds", it))
  if (file.exists(cl) && file.exists(rc)) { s <- readRDS(cl); ref <- readRDS(rc)
    add(sprintf("clock, %s: ORBIT-R and ORBIT", it), max(md(s$joint$sigma, ref$mj$sigma), md(s$joint$SigmaZ, ref$mj$SigmaZ), md(s$joint$SigmaX, ref$mj$SigmaX),
                                                       md(s$two_step$sigma, ref$m2$sigma), md(s$two_step$SigmaZ, ref$m2$SigmaZ)), 1e-10) }
}

## (2) summaries
R <- readRDS(file.path(out, "spaces_results.rds"))$res
num_cols <- function(x) as.matrix(x[, vapply(x, is.numeric, TRUE), drop = FALSE])
dec_ref <- bind_rows(fin$decomp, fin$decomp_clock)
dec_new <- R$decomp[match(paste(dec_ref$axis, dec_ref$item), paste(R$decomp$axis, R$decomp$item)), ]
wk <- dec_ref$axis == "hours since waking"
add("decomposition table, schedule and clock time", md(num_cols(dec_new)[!wk, ], num_cols(dec_ref)[!wk, ]), 1e-8)
add("decomposition table, hours since waking", md(num_cols(dec_new)[wk, ], num_cols(dec_ref)[wk, ]), 2e-3)
tf_ref <- fin$timing_fit; tf_new <- R$timing_fit[match(paste(tf_ref$axis, tf_ref$item), paste(R$timing_fit$axis, R$timing_fit$item)), ]
cc <- c("slope_per_hour", "se", "p"); sch <- tf_ref$axis == "schedule time"; et <- tf_ref$item %in% c("energetic", "not tired")
add("timing regressions, schedule time", md(tf_new[sch, cc], tf_ref[sch, cc]), 1e-8)
add("timing regressions, hours since waking, energetic and not tired (reported)", md(tf_new[!sch & et, c("slope_per_hour", "se")], tf_ref[!sch & et, c("slope_per_hour", "se")]), 2e-3)
dp_ref <- fin$dep; dp_new <- R$dep[match(paste(dp_ref$axis, dp_ref$item), paste(R$dep$axis, R$dep$item)), ]; sch <- dp_ref$axis == "schedule time"
add("CES-DC regressions, schedule time", md(dp_new[sch, c("estimate", "lo", "hi", "p")], dp_ref[sch, c("estimate", "lo", "hi", "p")]), 1e-8)
of_ref <- fin$obsfit; of_new <- R$obsfit[match(paste(of_ref$item, of_ref$same, of_ref$bin), paste(R$obsfit$item, R$obsfit$same, R$obsfit$bin)), ]
add("model check: observed and fitted correlations, bootstrap bands", md(of_new[, c("pairs", "obs", "fit", "lo", "hi")], of_ref[, c("pairs", "obs", "fit", "lo", "hi")]), 1e-8)
bs_ref <- fin$by_schedule; bs_new <- R$by_schedule
add("daily pattern by schedule", if (nrow(bs_new) == nrow(bs_ref)) md(bs_new$EW, bs_ref$EW) else NA, 1e-8)

## (3) numbers quoted in the paper (text of Section 7 and of the SPACES supplement)
paper <- c(answers = "3,702", adolescents = "104", adolescent_days = "723", schedule_start_after_waking_h = "1.0 to 1.2",
  min_prompt_gap_min = "32", min_answer_gap_min = "23", days_gap_30min = "718 of 721", share_person = "43 to 58", share_momentary = "31 to 45",
  share_day = "11 to 13", within_person_day_share = "20 to 26", energetic_p45_usual_bad_good = "0.32, 0.16, 0.53",
  acf_person_end_energetic_nottired = "0.57, 0.71", person_pc1_min = "90%", day_pc1 = "66 to 84", timing_pc2_energetic_nottired = "7%, 8%",
  slope_sched_energetic = "0.30 (0.07)", slope_sched_nottired = "0.23 (0.07)", cesdc_per_sd = "0.21 to 0.45", median_answer_gap_min = "77",
  answers_wake = "3,645", wake_imputed_child_schedule_pct = "4%, 1%", slope_wake_energetic = "-0.03 (0.07)", slope_wake_nottired = "-0.11 (0.07)",
  woke_after_schedule_start = "10%, 18%, 32%", pairs_below_1h_energetic_nottired = "191, 191",
  adolescents_AB_wake_rel_h = "A -3.4, B 3.9", adolescents_AB_timing_score = "A -1.2, B 2.4")
num <- read.csv(file.path(out, "numbers.csv")); nv <- setNames(num$value, num$quantity)
numtab <- data.frame(quantity = names(paper), paper = unname(paper), pipeline = unname(nv[names(paper)]))
numtab$ok <- numtab$paper == numtab$pipeline
cat("\nNumbers in the paper and from the pipeline (person-level acf minima, day-level half and zero lags are listed in numbers.csv):\n")
print(numtab, row.names = FALSE)

## (4) figures: rasterize and compare
figs <- c("fig_intro.pdf", "fig_spaces_profile.pdf", "fig_spaces_acf.pdf", "fig_spaces_eigen.pdf", "fig_spaces_traj.pdf", "fig_supp_spaces_cov.pdf",
          "fig_supp_spaces_corr_check.pdf", "fig_supp_spaces_by_schedule.pdf", "fig_supp_spaces_timing.pdf", "fig_supp_spaces_timing_wake.pdf")
ras <- function(f) { p <- tempfile(); system2("pdftoppm", c("-png", "-r", "100", "-gray", "-singlefile", shQuote(f), p)); png::readPNG(paste0(p, ".png")) }
figtab <- bind_rows(lapply(figs, function(f) { x <- file.path(out, f); y <- file.path(fdir, f)
  if (!file.exists(x) || !file.exists(y)) return(data.frame(figure = f, differing_pixels = NA))
  A <- ras(x); B <- ras(y); if (!identical(dim(A), dim(B))) return(data.frame(figure = f, differing_pixels = NA))
  data.frame(figure = f, differing_pixels = sum(abs(A - B) > 0.02)) }))
cat("\nFigures (pixels differing by more than 2% grey at 100 dpi):\n"); print(figtab, row.names = FALSE)
chk <- bind_rows(rows); cat("\nFits and summaries:\n"); print(chk, row.names = FALSE, digits = 3)
cat(sprintf("\nSUMMARY: %d/%d fit and summary checks, %d/%d numbers, %d/%d identical figures\n", sum(chk$ok), nrow(chk), sum(numtab$ok, na.rm = TRUE),
            nrow(numtab), sum(figtab$differing_pixels == 0, na.rm = TRUE), nrow(figtab)))
