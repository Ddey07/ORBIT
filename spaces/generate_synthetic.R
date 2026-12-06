## generate_synthetic.R -- synthetic SPACES data with the structure of the real files, from the aggregate parameters in
## synthetic_params.rds (tools/extract_params.R). The real SPACES data are not public; the synthetic data let the whole
## analysis pipeline (spaces_pipeline.Rmd) run end to end. Numbers from the synthetic data differ from the paper.
##   Rscript generate_synthetic.R [output dir = synthetic_data] [seed = 20261205]
## Model (schedule time t in [0, 1], 12.5 hours): the answer of item j at time t on day d of adolescent i is
##   W = 1 + #{l : Z_ij(t) + X_ijd(t) + sigma_j eps > alpha_jl(t)},
## with Z_ij ~ GP(0, Sigma_Z,j), X_ijd ~ GP(0, Sigma_X,j) and eps ~ N(0, 1): the fitted ORBIT-R model of each item. The
## Karhunen-Loeve scores of PC1 and PC2 are correlated across the five items as in the fitted model (person and day level).
## Design: six prompts per day for 7 days (one at a random time in each 2-hour window of the schedule), schedules
## 8:00 / 9:00 / 10:00, completion and response delays as in the study. The accelerometer wake-up time of each day depends on
## the person-level PC2 (timing) score of energetic, and the CES-DC sum on the person-level PC1 score of happy. Same-day answers
## are at least 23 minutes apart, as in the study.
suppressPackageStartupMessages(library(orbit))
a <- commandArgs(TRUE); out <- if (length(a) >= 1) a[1] else "synthetic_data"; seed <- if (length(a) >= 2) as.integer(a[2]) else 20261205L
P <- readRDS("synthetic_params.rds"); set.seed(seed)
tg <- P$tg; w <- trap_w(tg); items <- P$items; J <- length(items); n <- P$n_child; ds <- P$design

## Karhunen-Loeve representation of each covariance on the grid (PC1 with positive mean, PC2 increasing)
kl <- function(S) { S <- (S + t(S)) / 2; e <- eigen(S * outer(sqrt(w), sqrt(w)), symmetric = TRUE); k <- which(e$values > 1e-8)
  psi <- e$vectors[, k, drop = FALSE] / sqrt(w); if (sum(w * psi[, 1]) < 0) psi[, 1] <- -psi[, 1]
  if (psi[length(w), 2] < psi[1, 2]) psi[, 2] <- -psi[, 2]
  list(psi = psi, lambda = e$values[k]) }
klZ <- lapply(P$model, function(m) kl(m$SigmaZ)); klX <- lapply(P$model, function(m) kl(m$SigmaX))
rmv <- function(m, R) matrix(rnorm(m * nrow(R)), m) %*% chol(R)                    # m draws, correlated across items
## curves on the grid for m units: scores of PC1 and PC2 correlated across items (R1, R2), later scores independent
curves <- function(m, KL, R1, R2) {
  xi1 <- rmv(m, R1); xi2 <- rmv(m, R2)
  out <- lapply(seq_len(J), function(j) { K <- KL[[j]]; r <- length(K$lambda)
    xi <- cbind(xi1[, j], xi2[, j], matrix(rnorm(m * max(r - 2, 0)), m))[, seq_len(r), drop = FALSE]
    (xi * rep(sqrt(K$lambda), each = m)) %*% t(K$psi) })
  list(curve = out, xi1 = xi1, xi2 = xi2) }
interp <- function(M, t) { i <- findInterval(t, tg, all.inside = TRUE); u <- (t - tg[i]) / (tg[i + 1] - tg[i]); (1 - u) * M[i] + u * M[i + 1] }
fmt_hm <- function(h) sprintf("%d:%02d", floor(h + 1e-9), round(60 * (h - floor(h + 1e-9))) %% 60)

## adolescents
sched <- sample(rep(1:3, ds$n_schedule)); year <- sample(rep(1:2, ds$n_year))
draw_tab <- function(tb, m) as.numeric(sample(names(tb), m, replace = TRUE, prob = as.vector(tb)))
ID <- 500L + seq_len(n); age <- draw_tab(ds$age, n); sex <- draw_tab(ds$sex, n); eth <- draw_tab(ds$ethnicity, n)
ndays <- draw_tab(ds$days, n); pcomp <- rbeta(n, ds$completion_beta[["a"]], ds$completion_beta[["b"]])
Zc <- curves(n, klZ, P$corr$Z1, P$corr$Z2)
## mean wake-up: schedule start minus the median offset of the schedule, plus a person effect linked to the timing score
je <- match("energetic", items); s2 <- Zc$xi2[, je]; rho <- P$wake$rho_pc2_energetic
wake_mean <- c(8, 9, 10)[sched] - P$wake$offset_median[sched] + P$wake$person_sd * (rho * s2 + sqrt(1 - rho^2) * rnorm(n))
## CES-DC sum linked to the usual level of happiness (PC1 score of happy)
jh <- match("happy", items); rd <- P$cesdc$rho_pc1_happy
zc <- rd * Zc$xi1[, jh] + sqrt(1 - rd^2) * rnorm(n)                                  # normal scores, mapped to the CES-DC quantiles
cesdc <- round(approx(P$cesdc$p, P$cesdc$q, pnorm(zc))$y)

## days, prompts and answers
start <- as.Date(c("2025-06-02", "2026-06-01"))[year] + sample(0:55, n, replace = TRUE)
fmt_date <- function(d) sprintf("%d/%d/%s", as.integer(format(d, "%m")), as.integer(format(d, "%d")), format(d, "%Y"))
prompt_rows <- list(); day_rows <- list()
for (i in seq_len(n)) {
  nd <- ndays[i]; s0 <- c(8, 9, 10)[sched[i]]; Xc <- curves(nd, klX, P$corr$X1, P$corr$X2)
  for (d in seq_len(nd)) {
    dt <- start[i] + d - 1
    repeat { nrel <- (seq_len(ds$prompts_per_day) - 1) * ds$window_h + runif(ds$prompts_per_day, 0, ds$window_h)
             nrel <- floor(60 * nrel) / 60; if (min(diff(nrel)) * 60 >= ds$min_gap_min) break }
    done <- runif(length(nrel)) < plogis(qlogis(pcomp[i]) + ds$slot_logit[seq_along(nrel)])
    repeat { delay <- floor(approx(seq(0, 1, 0.01), ds$delay_q, runif(length(nrel)))$y) / 60     # answers at least 23 minutes apart
             tans <- nrel + delay; if (sum(done) < 2 || min(diff(tans[done])) * 60 >= 23) break }
    tt <- pmin(tans / 12.5, 1)
    W <- sapply(seq_len(J), function(j) { m <- P$model[[j]]
      u <- interp(Zc$curve[[j]][i, ], tt) + interp(Xc$curve[[j]][d, ], tt) + m$sigma * rnorm(length(tt))
      A <- sapply(1:4, function(l) interp(m$A[, l], tt)); 1L + rowSums(u > matrix(A, length(tt))) })
    W <- matrix(W, length(tt)); colnames(W) <- items
    for (it in c("tired", "stressed")) W[, it] <- 6L - W[, it]                     # original direction of the two reversed items
    W[!done, ] <- NA
    prompt_rows[[length(prompt_rows) + 1]] <- data.frame(ID = ID[i], studyyear = year[i], schedule = sched[i],
      Notification.Time = paste(fmt_date(dt), fmt_hm(s0 + nrel)), date = fmt_date(dt),
      Session.Instance.Start.Time = ifelse(done, fmt_hm(s0 + tans), ""), Completed.Session = as.integer(done),
      studyday = d, Notification.No = seq_along(nrel), W[, c("happy", "tired", "energetic", "relaxed", "stressed")])
    wk <- wake_mean[i] + P$wake$within_sd * rnorm(1); if (runif(1) < P$wake$p_missing) wk <- NA
    day_rows[[length(day_rows) + 1]] <- data.frame(ID = ID[i], studyyear = year[i], date = fmt_date(dt), studyday = d,
      weekday = weekdays(dt), night_before_wakeup = round(wk + 24, 3))
  }
}
prm <- do.call(rbind, prompt_rows); dy <- do.call(rbind, day_rows)
per <- data.frame(ID = ID, studyyear = year, age = age, sex = sex, Ethnicity = eth, CESDC_sum = cesdc)
dir.create(out, showWarnings = FALSE)
write.csv(prm, file.path(out, "SPACES_Y1Y2_prompt_level_deid.csv"), row.names = FALSE, na = "")
write.csv(dy, file.path(out, "SPACES_Y1Y2_day_level_deid.csv"), row.names = FALSE, na = "")
write.csv(per, file.path(out, "SPACES_Y1Y2_person_level_deid.csv"), row.names = FALSE, na = "")
## the true values behind the synthetic data, for the recovery check
saveRDS(list(seed = seed, wake_mean = setNames(wake_mean, paste0(ID, "_y", year)), xiZ1 = Zc$xi1, xiZ2 = Zc$xi2, child = paste0(ID, "_y", year)),
        file.path(out, "truth.rds"))
cat(sprintf("synthetic data: %d adolescents, %d prompts, %d answered\n", n, nrow(prm), sum(prm$Completed.Session)))
