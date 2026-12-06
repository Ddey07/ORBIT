## spaces_results.R -- summaries of the fitted SPACES models used in Section 7 and its supplement.
## fits: output of fit_all() (fits$sched, fits$wake, fits$clock, each a list over items).

EW <- function(m, A, s) 1 + rowSums(pnorm((m - A) / s))                     # expected answer given the latent signal m(t)

decomposition <- function(fits, axis) {
  w <- trap_w(SP$tg)
  bind_rows(lapply(names(fits[[axis]]), function(it) { f <- fits[[axis]][[it]]; x <- f$joint
    bz <- fpc2(x$SigmaZ, w); bx <- fpc2(x$SigmaX, w); pz <- sum(w * diag(x$SigmaZ)); s2 <- x$sigma^2
    data.frame(axis = SP$axis_lab[[axis]], item = SP$lab[[it]], sigma = x$sigma, sigma_two_step = f$two_step$sigma,
               momentary = s2 / (1 + s2), person = pz / (1 + s2), day = (1 - pz) / (1 + s2), person_of_signal = pz,
               person_pc1 = bz$share[[1]], person_pc2 = bz$share[[2]], day_pc1 = bx$share[[1]], day_pc2 = bx$share[[2]]) }))
}

## size of the day-to-day part: P(answer 4 or 5) at hour 6 for an adolescent at the population average, on a usual day and
## on days one SD below and above usual along the day-level PC1; share of the within-person variance due to the day level
day_to_day <- function(fits, dec) {
  w <- trap_w(SP$tg); k6 <- which.min(abs(12.5 * SP$tg - 6))
  bind_rows(lapply(names(fits$sched), function(it) { f <- fits$sched[[it]]; x <- f$joint; A <- f$A; s <- x$sigma
    bx <- fpc2(x$SigmaX, w); mx <- sqrt(bx$lambda[1]) * bx$psi[, 1]
    d <- dec[dec$axis == "schedule time" & dec$item == SP$lab[[it]], ]
    data.frame(item = SP$lab[[it]], within_day_share = d$day / (d$day + d$momentary), p45_bad = 1 - pnorm((A[k6, 3] + mx[k6]) / s),
               p45_usual = 1 - pnorm(A[k6, 3] / s), p45_good = 1 - pnorm((A[k6, 3] - mx[k6]) / s)) }))
}

## average autocorrelation of each level: rho(Delta) = mean over t of the standardized covariance at lag Delta
acf_level <- function(S) { d <- sqrt(pmax(diag(S), 1e-12)); R <- S / outer(d, d); n <- nrow(R)
  vapply(0:(n - 1), function(k) { i <- 1:(n - k); mean(R[cbind(i, i + k)]) }, 0) }
autocorrelation <- function(fits) bind_rows(lapply(names(fits$sched), function(it) { x <- fits$sched[[it]]$joint
  data.frame(item = SP$nm[[it]], lag = 12.5 * (SP$tg - SP$tg[1]), person = acf_level(x$SigmaZ), day = acf_level(x$SigmaX)) }))

## person-level PC1 score and depressive symptoms (CES-DC), adjusted for age, sex and study year
depression <- function(fits, base, axis) {
  w <- trap_w(SP$tg)
  bind_rows(lapply(names(fits[[axis]]), function(it) { f <- fits[[axis]][[it]]; b <- fpc2(f$joint$SigmaZ, w)
    s <- data.frame(child = rownames(f$Zhat), sc = drop(f$Zhat %*% (b$psi[, 1] * w))) %>% inner_join(base, by = "child")
    m <- lm(scale(depression) ~ scale(sc) + age + female + year2, data = s); co <- summary(m)$coefficients[2, ]; ci <- confint(m)[2, ]
    data.frame(axis = SP$axis_lab[[axis]], item = SP$lab[[it]], estimate = co[[1]], lo = ci[[1]], hi = ci[[2]], p = co[[4]], n = nrow(s)) }))
}

## person-level PC2 (timing) score against average wake-up relative to the schedule group, within schedule group
timing <- function(fits, spd, axes = intersect(c("wake", "sched"), names(fits))) {
  w <- trap_w(SP$tg); sch <- spd$ans_al %>% distinct(child, schedule)
  wk <- spd$daycov %>% group_by(child) %>% summarise(wake = mean(wakeup, na.rm = TRUE), .groups = "drop") %>%
    inner_join(sch, by = "child") %>% group_by(schedule) %>% mutate(wake_rel = wake - median(wake, na.rm = TRUE)) %>% ungroup()
  sc_all <- list(); fit_all <- list()
  for (ax in axes) for (it in names(fits[[ax]])) {
    f <- fits[[ax]][[it]]; b <- fpc2(f$joint$SigmaZ, w); Z <- f$Zhat
    sc <- data.frame(axis = SP$axis_lab[[ax]], item = SP$lab[[it]], child = rownames(Z), pc1 = drop(Z %*% (b$psi[, 1] * w)),
                     pc2 = drop(Z %*% (b$psi[, 2] * w))) %>% inner_join(wk, by = "child") %>% mutate(pc2_sd = pc2 / sd(pc2))
    co <- summary(lm(pc2_sd ~ wake_rel + factor(schedule), data = sc))$coefficients["wake_rel", ]
    an <- anova(lm(pc2_sd ~ factor(schedule), data = sc))
    sc_all[[length(sc_all) + 1]] <- sc
    fit_all[[length(fit_all) + 1]] <- data.frame(axis = SP$axis_lab[[ax]], item = SP$lab[[it]], pc2_share = b$share[[2]], slope_per_hour = co[[1]],
                                                 se = co[[2]], p = co[[4]], p_schedule_differs = an$`Pr(>F)`[1], adolescents = nrow(sc))
  }
  offsets <- spd$daycov %>% inner_join(sch, by = "child") %>% mutate(offset = c(8, 9, 10)[schedule] - wakeup) %>%
    group_by(schedule) %>% summarise(adolescents = n_distinct(child), median = median(offset, na.rm = TRUE),
                                     woke_after_start = mean(offset < 0, na.rm = TRUE), .groups = "drop")
  list(scores = bind_rows(sc_all), fit = bind_rows(fit_all), offsets = offsets)
}

## daily pattern by schedule group (separate marginal models), schedule time
by_schedule <- function(spd) {
  d <- spd$ans_al %>% filter(in_sched)
  mk <- function(d, it) data.frame(id = paste(d$child, d$date), t = d$t_sched, W = as.integer(d[[it]]))[!is.na(d[[it]]), ]
  bind_rows(lapply(SP$items, function(it) bind_rows(lapply(1:3, function(s) { dd <- mk(filter(d, schedule == s), it)
    set.seed(1); fs <- fit_p(dd, SP$L); rg <- range(dd$t); g <- SP$tg[SP$tg >= rg[1] & SP$tg <= rg[2]]
    data.frame(item = SP$lab[[it]], schedule = c("8:00", "9:00", "10:00")[s], hours = 12.5 * g, EW = 5 - rowSums(fs$p(g))) }))))
}

## model check: observed and fitted correlation of two answers of the same adolescent by hours apart (schedule time)
obs_fit <- function(fits, B = 200) {
  tg <- SP$tg
  interp1 <- function(x, M) apply(M, 2, function(col) approx(tg, col, x, rule = 2)$y)
  interp2 <- function(S, x, y) { i <- findInterval(x, tg, all.inside = TRUE); j <- findInterval(y, tg, all.inside = TRUE)
    a <- (x - tg[i]) / (tg[i + 1] - tg[i]); b <- (y - tg[j]) / (tg[j + 1] - tg[j])
    (1 - a) * (1 - b) * S[cbind(i, j)] + a * (1 - b) * S[cbind(i + 1, j)] + (1 - a) * b * S[cbind(i, j + 1)] + a * b * S[cbind(i + 1, j + 1)] }
  lag_breaks <- c(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 12.5)
  out <- list(); set.seed(11)
  for (it in names(fits$sched)) {
    f <- fits$sched[[it]]; x <- f$joint; P <- f$P; d <- f$dat; cc <- 1 / (1 + x$sigma^2)
    Pa <- interp1(d$t, P); EWa <- 5 - rowSums(Pa)
    V <- sapply(seq_len(nrow(Pa)), function(k) { p <- Pa[k, ]; m <- outer(p, p, pmin) - outer(p, p); sum(m) })
    d$z <- (d$W - EWa) / sqrt(V); d$k <- seq_len(nrow(d))
    pr <- d %>% select(child, id, t, k, z) %>% inner_join(d %>% select(child, id2 = id, t2 = t, k2 = k, z2 = z), by = "child", relationship = "many-to-many") %>%
      filter(k < k2) %>% mutate(same = id == id2, lag = 12.5 * abs(t2 - t)) %>% filter(lag > 0)
    rho <- cc * (interp2(x$SigmaZ, pr$t, pr$t2) + ifelse(pr$same, interp2(x$SigmaX, pr$t, pr$t2), 0))
    q1 <- qnorm(pmin(pmax(interp1(pr$t, P), 1e-9), 1 - 1e-9)); q2 <- qnorm(pmin(pmax(interp1(pr$t2, P), 1e-9), 1 - 1e-9))
    p1 <- pnorm(q1); p2 <- pnorm(q2); cv <- 0
    for (l in 1:4) for (m in 1:4) cv <- cv + pbvn(q1[, l], q2[, m], rho) - p1[, l] * p2[, m]
    v1 <- rowSums(sapply(1:4, function(l) sapply(1:4, function(m) pmin(p1[, l], p1[, m]) - p1[, l] * p1[, m])) |> matrix(ncol = 16))
    v2 <- rowSums(sapply(1:4, function(l) sapply(1:4, function(m) pmin(p2[, l], p2[, m]) - p2[, l] * p2[, m])) |> matrix(ncol = 16))
    pr$fit <- cv / sqrt(v1 * v2); pr$obs <- pr$z * pr$z2; pr$bin <- cut(pr$lag, lag_breaks)
    est <- pr %>% group_by(same, bin) %>% summarise(pairs = n(), obs = mean(obs), fit = mean(fit), lag = mean(lag), .groups = "drop")
    ch <- unique(d$child); spl <- split(seq_len(nrow(pr)), pr$child)
    bs <- replicate(B, { ii <- unlist(spl[sample(ch, replace = TRUE)], use.names = FALSE)
      tapply(pr$obs[ii], interaction(pr$same[ii], pr$bin[ii]), mean) })
    qs <- apply(bs, 1, quantile, c(.025, .975), na.rm = TRUE); key <- as.character(interaction(est$same, est$bin))
    out[[it]] <- est %>% mutate(lo = qs[1, key], hi = qs[2, key], item = SP$lab[[it]], pair = ifelse(same, "Same day", "Different days"))
  }
  bind_rows(out)
}

## convergence of the HMC computation of the predicted trajectories (schedule time)
hmc_table <- function(fits) bind_rows(lapply(names(fits$sched), function(it) fits$sched[[it]]$hmc %>% mutate(item = SP$lab[[it]]))) %>%
  group_by(item) %>% summarise(adolescents = n(), max_rhat_Z = max(rhat_Z), max_rhat_X = max(rhat_X), min_ess_Z = min(ess_Z),
                               min_ess_X = min(ess_X), max_mcse_Z = max(mcse_Z), max_mcse_X = max(mcse_X), .groups = "drop")

## sample description: answers, days, gaps, delays
sample_summary <- function(spd) {
  a <- spd$ans_al %>% filter(in_sched)
  gaps <- a %>% arrange(child, date, clock) %>% group_by(child, date) %>% summarise(g = if (n() > 1) min(diff(clock)) else NA_real_, .groups = "drop")
  pr <- spd$pr; notif <- hm(sub(".* ", "", pr$Notification.Time))
  gn <- pr %>% mutate(notif = notif) %>% group_by(child, date) %>% filter(n() >= 2) %>% arrange(notif, .by_group = TRUE) %>%
    summarise(g = min(diff(notif)), .groups = "drop")
  gh <- spd$ans %>% group_by(child, date) %>% filter(n() >= 2) %>% arrange(clock, .by_group = TRUE) %>% summarise(g = min(diff(clock)), .groups = "drop")
  wk <- spd$ans_al %>% filter(in_wake)
  data.frame(adolescents = n_distinct(a$child), answers = nrow(a), days = n_distinct(paste(a$child, a$date)),
             min_prompt_gap_min = 60 * min(gn$g), min_answer_gap_min = 60 * min(gh$g), median_answer_gap_min = 60 * median(gaps$g, na.rm = TRUE),
             days_gap30 = sum(60 * gh$g >= 30), days_2plus = nrow(gh), answers_wake = nrow(wk),
             wake_child_median_pct = 100 * mean(wk$wake_src == "child median"), wake_schedule_median_pct = 100 * mean(wk$wake_src == "protocol median"))
}

compute_results <- function(fits, spd) {
  dec <- bind_rows(lapply(names(fits), function(ax) decomposition(fits, ax)))
  tm <- timing(fits, spd)
  list(sample = sample_summary(spd), decomp = dec, day_to_day = day_to_day(fits, dec), acf = autocorrelation(fits),
       dep = bind_rows(lapply(intersect(c("sched", "wake"), names(fits)), function(ax) depression(fits, spd$base, ax))),
       timing = tm$scores, timing_fit = tm$fit, offsets = tm$offsets, by_schedule = by_schedule(spd), obsfit = obs_fit(fits),
       hmc = hmc_table(fits))
}

## numbers quoted in Section 7 and in the SPACES supplement, in the order of the text
key_numbers <- function(res, fits, traj = NULL) {
  rng <- function(x, d = 0, s = 100) paste(sprintf(paste0("%.", d, "f"), s * range(x)), collapse = " to ")
  ds <- res$decomp %>% filter(axis == "schedule time"); sm <- res$sample; dd <- res$day_to_day
  ac <- res$acf %>% group_by(item) %>% summarise(person_min = min(person), person_end = person[n()], day_half = lag[which(day < 0.5)[1]],
                                                 day_zero = lag[which(day < 0)[1]], day_end = day[n()], .groups = "drop")
  tf <- res$timing_fit; sl <- function(ax, it) { x <- tf[tf$axis == SP$axis_lab[[ax]] & tf$item == SP$lab[[it]], ]; sprintf("%.2f (%.2f)", x$slope_per_hour, x$se) }
  dep <- res$dep %>% filter(axis == "schedule time"); e <- dd[dd$item == "energetic", ]
  pf <- function(it) ac[ac$item == SP$nm[[it]], ]
  out <- c(
    answers = format(sm$answers, big.mark = ","), adolescents = sm$adolescents, adolescent_days = sm$days,
    schedule_start_after_waking_h = rng(res$offsets$median, 1, 1),
    min_prompt_gap_min = sprintf("%.0f", sm$min_prompt_gap_min), min_answer_gap_min = sprintf("%.0f", sm$min_answer_gap_min),
    days_gap_30min = sprintf("%d of %d", sm$days_gap30, sm$days_2plus),
    max_abs_sigma_two_step_minus_orbitR = sprintf("%.2f", max(abs(ds$sigma_two_step - ds$sigma))),
    share_person = rng(ds$person), share_momentary = rng(ds$momentary), share_day = rng(ds$day),
    within_person_day_share = rng(dd$within_day_share),
    energetic_p45_usual_bad_good = sprintf("%.2f, %.2f, %.2f", e$p45_usual, e$p45_bad, e$p45_good),
    acf_person_min_happy_notstressed_relaxed = sprintf("%.2f, %.2f, %.2f", pf("happy")$person_min, pf("stressed")$person_min, pf("relaxed")$person_min),
    acf_person_end_energetic_nottired = sprintf("%.2f, %.2f", pf("energetic")$person_end, pf("tired")$person_end),
    acf_day_half_h = paste(sprintf("%s %.1f", ac$item, ac$day_half), collapse = "; "),
    acf_day_zero_h = paste(sprintf("%s %.1f", ac$item, ac$day_zero), collapse = "; "),
    acf_day_end_energetic_nottired_relaxed = sprintf("%.2f, %.2f, %.2f", pf("energetic")$day_end, pf("tired")$day_end, pf("relaxed")$day_end),
    person_pc1_min = sprintf("%.0f%%", 100 * min(ds$person_pc1)), day_pc1 = rng(ds$day_pc1),
    timing_pc2_energetic_nottired = sprintf("%.0f%%, %.0f%%", 100 * ds$person_pc2[ds$item == "energetic"], 100 * ds$person_pc2[ds$item == "not tired"]),
    slope_sched_energetic = sl("sched", "energetic"), slope_sched_nottired = sl("sched", "tired"),
    cesdc_per_sd = paste(sprintf("%.2f", sort(-range(dep$estimate))), collapse = " to "),
    median_answer_gap_min = sprintf("%.0f", sm$median_answer_gap_min))
  if ("wake" %in% names(fits)) out <- c(out, answers_wake = format(sm$answers_wake, big.mark = ","),
    wake_imputed_child_schedule_pct = sprintf("%.0f%%, %.0f%%", sm$wake_child_median_pct, sm$wake_schedule_median_pct),
    slope_wake_energetic = sl("wake", "energetic"), slope_wake_nottired = sl("wake", "tired"))
  out <- c(out, woke_after_schedule_start = paste(sprintf("%.0f%%", 100 * res$offsets$woke_after_start), collapse = ", "),
    pairs_below_1h_energetic_nottired = paste(res$obsfit$pairs[res$obsfit$item %in% SP$lab[c("energetic", "tired")] & res$obsfit$pair == "Same day" & res$obsfit$bin == "(0,1]"], collapse = ", "))
  if (!is.null(traj)) { sc <- res$timing %>% filter(axis == "schedule time", item == "energetic", child %in% traj$kids)
    sc <- sc[match(traj$kids, sc$child), ]
    out <- c(out, adolescents_AB_wake_rel_h = sprintf("A %.1f, B %.1f", sc$wake_rel[1], sc$wake_rel[2]),
             adolescents_AB_timing_score = sprintf("A %.1f, B %.1f", sc$pc2_sd[1], sc$pc2_sd[2])) }
  data.frame(quantity = names(out), value = unname(out))
}
