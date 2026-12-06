## spaces_figures.R -- figures and tables of Section 7 and of the SPACES supplement (same code as for the paper).
## Each function writes one file to `out` and returns the ggplot object (or the table lines).

sp_font <- function() Sys.getenv("SPACES_FONT", "Latin Modern Roman")
sp_theme <- function() theme_bw(base_size = 9, base_family = sp_font()) + theme(panel.grid = element_blank(), strip.background = element_blank(),
  strip.text = element_text(size = 9), legend.title = element_text(size = 9), legend.text = element_text(size = 8.5))
## grobs combined with gridExtra are sized on the current graphics device: build them on a pdf device, as when the paper's
## figures were made from Rscript, and not on the device of the R Markdown chunk
on_pdf <- function(expr) { grDevices::pdf(NULL); on.exit(grDevices::dev.off()); force(expr) }
sp_save <- function(p, file, width, height) { ggsave(file, p, width = width, height = height, device = cairo_pdf); invisible(p) }
## shares that round to 100% or 0% are shown as ">99%" and "<1%"
pct <- function(x, sign = "%") ifelse(round(100 * x) >= 100 & x < 1 - 1e-12, paste0(">99", sign),
                                      ifelse(round(100 * x) <= 0 & x > 1e-12, paste0("<1", sign), paste0(sprintf("%.0f", 100 * x), sign)))
item_f <- function(x) factor(SP$nm[match(x, SP$lab)], SP$nm[SP$items])        # "not tired" -> "Not tired", in display order

## Adolescents A and B of Figures 1 and 7: 25th and 80th percentiles of the usual level of energetic among the adolescents
## with seven study days (same selection in both figures)
pick_ab <- function(fits) { f <- fits$sched$energetic; w <- trap_w(SP$tg)
  zlev <- drop(f$Zhat %*% w); nd <- table(sub(" .*", "", rownames(f$Xhat)))
  cand <- names(zlev)[names(zlev) %in% names(nd)[nd == 7]]; zc <- sort(zlev[cand]); names(zc)[round(quantile(seq_along(zc), c(.25, .8)))] }

## ---------------- Table: the sample analysed
table_sample <- function(spd, file) {
  per <- spd$per; pr <- spd$pr; a <- spd$ans_al %>% filter(in_sched)
  f1 <- function(x, d = 1) sprintf(paste0("%.", d, "f"), x); msd <- function(x, d = 1) sprintf("%s (%s)", f1(mean(x, na.rm = TRUE), d), f1(sd(x, na.rm = TRUE), d))
  mq <- function(x, d = 0) { q <- quantile(x, c(.5, .25, .75), na.rm = TRUE); sprintf("%s (%s, %s)", f1(q[1], d), f1(q[2], d), f1(q[3], d)) }
  np <- function(k, n) sprintf("%d (%.0f)", k, 100 * k / n); N <- nrow(per)
  pc <- pr %>% group_by(child) %>% summarise(sent = n(), ans = sum(Completed.Session == 1, na.rm = TRUE), comp = 100 * ans / sent)
  ac <- a %>% group_by(child) %>% summarise(days = n_distinct(date), per_day = n() / n_distinct(date))
  gaps <- a %>% arrange(child, date, clock) %>% group_by(child, date) %>% summarise(g = if (n() > 1) min(diff(clock)) else NA_real_, .groups = "drop")
  sched <- pr %>% distinct(child, schedule) %>% count(schedule)
  it_raw <- c(happy = "Happy", energetic = "Energetic", relaxed = "Relaxed", tired = "Tired", stressed = "Stressed")
  dist <- sapply(names(it_raw), function(v) { x <- a[[v]]; x <- x[!is.na(x)]; if (v %in% SP$rev) x <- 6 - x; 100 * tabulate(x, 5) / length(x) })
  rows <- list(c("Adolescents", "", as.character(N)), c("Study year", "Year 1 / Year 2", sprintf("%d / %d", sum(per$studyyear == 1), sum(per$studyyear == 2))),
    c("Age (years)", "Mean (SD)", msd(per$age)), c("Girls", "n (\\%)", np(sum(per$sex == 2), N)),
    c("Prompt schedule", "8:00 / 9:00 / 10:00 start", paste(sched$n[order(sched$schedule)], collapse = " / ")),
    c("\\multicolumn{3}{l}{\\emph{Answers, per adolescent}}", NA, NA), c("Days with answers", "Median (IQR)", mq(ac$days)),
    c("Prompts answered", "Median (IQR)", mq(pc$ans)), c("Completion (\\%)", "Mean (SD)", msd(pc$comp)), c("Answers per day", "Mean (SD)", msd(ac$per_day)),
    c("Shortest same-day gap (minutes)", "Minimum / median", sprintf("%.0f / %.0f", 60 * min(gaps$g, na.rm = TRUE), 60 * median(gaps$g, na.rm = TRUE))),
    c("\\multicolumn{3}{l}{\\emph{Answers by category, \\% (1 = not at all, \\ldots, 5 = extremely)}}", NA, NA))
  for (v in names(it_raw)) rows[[length(rows) + 1]] <- c(it_raw[[v]], "1 / 2 / 3 / 4 / 5", paste(sprintf("%.0f", dist[, v]), collapse = " / "))
  rows[[length(rows) + 1]] <- c("\\multicolumn{3}{l}{\\emph{Baseline}}", NA, NA)
  rows[[length(rows) + 1]] <- c("CES-DC sum", "Mean (SD)", msd(per$CESDC_sum))
  t1 <- c("\\begin{table}[!t]", "\\centering",
    sprintf("\\caption{The SPACES sample analysed (%d adolescents, %s answers on %s adolescent-days). Answer summaries are first computed within each adolescent. Category percentages are in the original direction of each item. IQR denotes the interquartile range and CES-DC the Center for Epidemiologic Studies Depression Scale for Children.}",
            N, format(nrow(a), big.mark = ","), n_distinct(paste(a$child, a$date))),
    "\\label{tab:spaces-sample}", "\\small", "\\begin{tabular}{llr}", "\\toprule", "Characteristic & Summary & Value \\\\", "\\midrule",
    vapply(rows, function(x) if (is.na(x[2])) paste0(x[1], " \\\\") else paste(paste(x, collapse = " & "), "\\\\"), ""), "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(t1, file); invisible(t1)
}

## ---------------- Figure 1: raw ratings of adolescents A and B (energetic, happy) on clock time, one panel per day
fig_intro <- function(fits, spd, file) {
  suppressPackageStartupMessages(library(patchwork))
  kids <- pick_ab(fits)
  a <- spd$ans_al %>% filter(in_sched, child %in% kids)
  if (!all(a$sched_start == a$sched_start[1])) warning("adolescents A and B are on different prompt schedules")
  x <- a %>% mutate(who = factor(sprintf("Adolescent %s", LETTERS[match(child, kids)]), c("Adolescent A", "Adolescent B")),
                    d = as.Date(date, "%m/%d/%Y")) %>% group_by(child) %>% mutate(day = as.integer(d - min(d)) + 1L) %>% ungroup() %>%
    select(who, day, clock, happy, energetic) %>% tidyr::pivot_longer(c(energetic, happy), names_to = "item", values_to = "W") %>% filter(!is.na(W)) %>%
    mutate(item = factor(c(energetic = "Energetic", happy = "Happy")[item], c("Energetic", "Happy")), dayl = factor(sprintf("Day %d", day), sprintf("Day %d", 1:7)))
  s0 <- min(a$sched_start); th <- sp_theme(); lim <- c(s0 - 0.4, s0 + 12.4); br <- s0 + c(0, 4, 8, 12)   # the 12-hour prompt window
  blk <- function(itm, show_x) ggplot(x %>% filter(item == itm), aes(clock, W)) + geom_line(colour = "#8C510A", linewidth = 0.5) +
    geom_point(size = 1.1, colour = "grey20") + facet_grid(who ~ dayl) + scale_y_continuous(breaks = 1:5, limits = c(0.6, 5.4)) +
    scale_x_continuous(breaks = br, labels = as.character(br), limits = lim) +
    labs(x = if (show_x) "Time of day (hour)" else NULL, y = "Response category", title = itm) + th +
    theme(plot.title = element_text(size = 9.5, face = "italic", hjust = 0, margin = margin(0, 0, 2, 0)), panel.spacing.x = unit(2, "pt"),
          axis.text.x = if (show_x) element_text(size = 7) else element_blank(), axis.ticks.x = if (show_x) element_line() else element_blank())
  rule <- ggplot() + geom_hline(yintercept = 0, colour = "grey30", linewidth = 0.4) + theme_void()
  p <- blk("Energetic", FALSE) / rule / blk("Happy", TRUE) + plot_layout(heights = c(1, 0.04, 1))
  sp_save(p, file, 6.5, 4.8)
}

## ---------------- Figure 4: (A) category probabilities over the day, (B) variance shares of one latent answer
fig_profile <- function(fits, res, file) {
  th <- sp_theme(); tg <- SP$tg
  pat <- bind_rows(lapply(SP$items, function(i) { P <- cbind(0, fits$sched[[i]]$P, 1); pr5 <- t(apply(P, 1, diff))
    data.frame(item = SP$nm[[i]], hours = 12.5 * tg, cat = rep(as.character(1:5), each = length(tg)), p = c(pr5)) })) %>%
    mutate(item = factor(item, SP$nm[SP$items]), cat = factor(cat, as.character(5:1)))
  pA <- ggplot(pat, aes(hours, p, fill = cat)) + geom_area(colour = "white", linewidth = 0.15) + facet_wrap(~item, nrow = 1) +
    scale_fill_manual(values = c(`1` = "#B2182B", `2` = "#EF8A62", `3` = "#E0E0E0", `4` = "#67A9CF", `5` = "#2166AC"), breaks = as.character(1:5),
                      labels = c("1 (worst)", "2", "3", "4", "5 (best)")) +
    scale_x_continuous(breaks = c(0, 4, 8, 12)) + scale_y_continuous(labels = function(x) paste0(100 * x, "%")) +
    labs(x = "Hours since schedule start", y = "Probability", fill = "Answer", tag = "A") + th + theme(legend.position = "right")
  dsh <- res$decomp %>% filter(axis == "schedule time") %>% transmute(item = item_f(item), Momentary = momentary, `Day-to-day` = day, Person = person) %>%
    tidyr::pivot_longer(-item, names_to = "part", values_to = "share") %>% mutate(part = factor(part, c("Momentary", "Day-to-day", "Person")))
  pB <- ggplot(dsh, aes(share, item, fill = part)) + geom_col(width = 0.65, colour = "white", linewidth = 0.2) +
    geom_text(aes(label = sprintf("%.0f%%", 100 * share), colour = part), position = position_stack(vjust = 0.5), size = 2.6, family = sp_font(), show.legend = FALSE) +
    scale_colour_manual(values = c(Person = "white", `Day-to-day` = "grey10", Momentary = "grey10"), guide = "none") +
    scale_fill_manual(values = c(Person = "#35978F", `Day-to-day` = "#DFC27D", Momentary = "grey80"), breaks = c("Person", "Day-to-day", "Momentary")) +
    scale_y_discrete(limits = rev) + scale_x_continuous(labels = function(x) paste0(100 * x, "%"), expand = c(0, 0)) +
    labs(x = "Share of the variance of one latent answer", y = NULL, fill = "Part", tag = "B") + th +
    theme(legend.position = "right", panel.border = element_blank(), axis.ticks.y = element_blank())
  p <- on_pdf(gridExtra::arrangeGrob(pA, pB, ncol = 1, heights = c(1.15, 1))); ggsave(file, p, width = 6.5, height = 4.4, device = cairo_pdf); invisible(p)
}

## ---------------- Figure 5: average autocorrelation of the person and day levels
fig_acf <- function(res, file) {
  acf_tab <- res$acf %>% mutate(item = factor(item, SP$nm[SP$items]))
  acf_day <- acf_tab %>% group_by(item) %>% reframe({ fx <- approxfun(lag, day); g <- seq(0, 12.5, length.out = 501); data.frame(lag = g, y = fx(g)) }) %>%
    group_by(item) %>% mutate(sign = ifelse(y >= 0, "Day level, positive", "Day level, negative"), seg = cumsum(c(0, diff(y >= 0) != 0))) %>% ungroup()
  p <- ggplot() + geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
    geom_line(data = acf_tab, aes(lag, person, colour = "Person level"), linewidth = 0.7) +
    geom_line(data = acf_day, aes(lag, y, colour = sign, group = interaction(item, seg)), linewidth = 0.7) + facet_wrap(~item, nrow = 1) +
    scale_colour_manual(values = c(`Person level` = "#35978F", `Day level, positive` = "#BF812D", `Day level, negative` = "#8073AC"),
                        breaks = c("Person level", "Day level, positive", "Day level, negative"), name = NULL) +
    scale_x_continuous(breaks = c(0, 4, 8, 12)) + scale_y_continuous(limits = c(-1, 1), breaks = c(-1, -0.5, 0, 0.5, 1)) +
    labs(x = expression("Lag " * Delta * " (hours)"), y = "Average correlation") + sp_theme() + theme(legend.position = "bottom")
  sp_save(p, file, 6.5, 2.6)
}

## ---------------- Figure 6: PC1 and PC2 eigenfunctions of the person-level and day-level covariances
fig_eigen <- function(fits, file) {
  w <- trap_w(SP$tg); lv <- c(SigmaZ = "Person level", SigmaX = "Day level")
  ef <- bind_rows(lapply(SP$items, function(i) bind_rows(lapply(names(lv), function(l) { b <- fpc2(fits$sched[[i]]$joint[[l]], w)
    data.frame(item = SP$nm[[i]], level = lv[[l]], hours = 12.5 * SP$tg, comp = rep(c("PC1", "PC2"), each = length(SP$tg)), psi = c(b$psi),
               keep = rep(c(TRUE, b$share[2] >= 0.05), each = length(SP$tg)), lab = sprintf("PC1 %s\nPC2 %s", pct(b$share[1]), pct(b$share[2]))) })))) %>%
    mutate(item = factor(item, SP$nm[SP$items]), level = factor(level, lv))
  p <- ggplot(ef %>% filter(keep), aes(hours, psi, colour = comp, linetype = comp)) + geom_hline(yintercept = 0, colour = "grey75", linewidth = 0.3) +
    geom_line(linewidth = 0.7) + facet_grid(level ~ item) +
    geom_text(data = distinct(ef, item, level, lab), aes(x = 0.3, y = -3.65, label = lab), inherit.aes = FALSE, hjust = 0, vjust = 0, size = 2.3, family = sp_font(), lineheight = 0.9) +
    scale_colour_manual(values = c(PC1 = "#2166AC", PC2 = "#B2182B")) + scale_linetype_manual(values = c(PC1 = "solid", PC2 = "22")) +
    scale_x_continuous(breaks = c(0, 4, 8, 12)) + scale_y_continuous(breaks = -2:2) + coord_cartesian(ylim = c(-3.7, 2.5)) +
    labs(x = "Hours since schedule start", y = "Eigenfunction", colour = NULL, linetype = NULL) + sp_theme() +
    theme(legend.position = "bottom", legend.margin = margin(0, 0, 0, 0))
  sp_save(p, file, 6.5, 3.9)
}

## ---------------- Figure 7: trajectories of energetic for adolescents A and B, and P(answer 4 or 5 | all answers)
## P(4 or 5 at t on day j) = E[ Phi{(S(t) - alpha_3(t)) / sigma} | W_i ], S = Z_i + X_ij, averaged over HMC draws of the latent
## answers U (4 chains x 500 after 1,000 burn-in; L'Ecuyer seed 7, 2 streams as in the paper).
fig_traj <- function(fits, file, cores = 1, streams = 2) {
  i0 <- "energetic"; f <- fits$sched[[i0]]; d0 <- f$dat; sg <- f$joint$sigma; Ath <- f$A; tg <- SP$tg; th <- sp_theme()
  kids <- pick_ab(fits)
  thr_at <- function(t) apply(Ath, 2, function(col) approx(tg, col, t)$y)
  ord_ids <- function(kid) { ids <- grep(paste0("^", kid, " "), rownames(f$Xhat), value = TRUE); ids[order(as.Date(sub("^\\S+ ", "", ids), "%m/%d/%Y"))] }
  tr <- bind_rows(lapply(seq_along(kids), function(k) { ids <- ord_ids(kids[k]); bind_rows(lapply(seq_along(ids), function(j) {
    m <- f$Zhat[kids[k], ] + f$Xhat[ids[j], ]
    data.frame(who = sprintf("Adolescent %s", LETTERS[k]), day = sprintf("Day %d", j), hours = 12.5 * tg, day_curve = m, usual = f$Zhat[kids[k], ],
               p45_plugin = 1 - pnorm((Ath[, 3] - m) / sg)) })) }))
  cZ <- cov_rep(f$joint$SigmaZ, tg); cX <- cov_rep(f$joint$SigmaX, tg)
  PZo <- sweep(cZ$psi, 2, cZ$lambda, "*"); PXo <- sweep(cX$psi, 2, cX$lambda, "*")
  RNGkind("L'Ecuyer-CMRG"); set.seed(7); tr$p45 <- NA_real_
  for (k in seq_along(kids)) { d <- d0[d0$child == kids[k], ]
    PZ <- interp_cols(tg, cZ$psi, d$t); PX <- interp_cols(tg, cX$psi, d$t); same <- outer(d$id, d$id, "==")
    C <- PZ %*% (t(PZ) * cZ$lambda) + same * (PX %*% (t(PX) * cX$lambda)) + diag(sg^2 + 1e-4, nrow(d))
    Am <- cbind(-Inf, thr_at(d$t), Inf); alo <- Am[cbind(seq_len(nrow(d)), d$W)]; ahi <- Am[cbind(seq_len(nrow(d)), d$W + 1)]
    Ud <- do.call(rbind, cond_chains_U(C, alo, ahi, n = 500, burn = 1000, chains = 4, cores = cores, streams = streams))
    Ci <- solve(C); ids <- ord_ids(kids[k])
    for (j in seq_along(ids)) { kk <- d$id == ids[j]; M <- matrix(0, ncol(PX), nrow(d)); M[, kk] <- t(PX[kk, , drop = FALSE])
      SST <- PZo %*% t(PZ) + PXo %*% M; K <- SST %*% Ci; mU <- Ud %*% t(K)
      v <- pmax(diag(f$joint$SigmaZ) + diag(f$joint$SigmaX) - rowSums(K * SST), 0)
      sel <- tr$who == sprintf("Adolescent %s", LETTERS[k]) & tr$day == sprintf("Day %d", j)
      tr$p45[sel] <- colMeans(1 - pnorm(sweep(-mU, 2, Ath[, 3], "+") / matrix(sqrt(sg^2 + v), nrow(mU), length(tg), byrow = TRUE))) } }
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  pts <- bind_rows(lapply(seq_along(kids), function(k) { ids <- ord_ids(kids[k])
    x <- d0 %>% filter(id %in% ids) %>% mutate(day = sprintf("Day %d", match(id, ids)), who = sprintf("Adolescent %s", LETTERS[k]))
    A <- cbind(-Inf, thr_at(x$t), Inf); lo <- A[cbind(seq_len(nrow(x)), x$W)]; hi <- A[cbind(seq_len(nrow(x)), x$W + 1)]
    sU <- sqrt(1 + sg^2); Fa <- pnorm(lo / sU); Fb <- pnorm(hi / sU); mu <- sU * (dnorm(lo / sU) - dnorm(hi / sU)) / (Fb - Fa)
    q <- function(pr) sU * qnorm(Fa + pr * (Fb - Fa))
    x %>% mutate(hours = 12.5 * t, mid = mu, lo = q(0.05), hi = q(0.95), high = W >= 4) }))
  thl <- bind_rows(lapply(1:4, function(l) data.frame(hours = 12.5 * tg, a = Ath[, l], l = l))); dlv <- sprintf("Day %d", 1:7)
  p4a <- ggplot() + geom_line(data = thl, aes(hours, a, group = l), colour = "grey80", linewidth = 0.3) +
    geom_linerange(data = pts, aes(hours, ymin = lo, ymax = hi), colour = "grey45", linewidth = 0.5) + geom_point(data = pts, aes(hours, mid), size = 1.1, colour = "grey20") +
    geom_line(data = tr, aes(hours, usual), colour = "#35978F", linetype = "22", linewidth = 0.5) + geom_line(data = tr, aes(hours, day_curve), colour = "#8C510A", linewidth = 0.7) +
    facet_grid(who ~ factor(day, dlv)) + scale_x_continuous(breaks = c(0, 6, 12)) + coord_cartesian(ylim = c(-3, 3)) + labs(x = NULL, y = "Latent energetic", tag = "A") + th
  p4b <- ggplot() + geom_line(data = tr, aes(hours, p45), colour = "#8C510A", linewidth = 0.7) +
    geom_point(data = pts, aes(hours, as.numeric(high), shape = high), size = 1.2, colour = "grey20") + scale_shape_manual(values = c(`TRUE` = 16, `FALSE` = 1), guide = "none") +
    facet_grid(who ~ factor(day, dlv)) + scale_x_continuous(breaks = c(0, 6, 12)) + scale_y_continuous(breaks = c(0, 0.5, 1)) +
    labs(x = "Hours since schedule start", y = "Probability of 4 or 5", tag = "B") + th
  g <- on_pdf(gridExtra::arrangeGrob(p4a, p4b, ncol = 1)); ggsave(file, g, width = 6.5, height = 5.8, device = cairo_pdf)
  invisible(list(kids = kids, traj = tr, points = pts, grob = g))
}

## ---------------- Supplement: decomposition on the three axes
table_axes <- function(res, file) {
  pc0 <- function(x) sprintf("%.0f", 100 * x)
  mk <- function(axl) { d <- res$decomp %>% filter(axis == axl); if (!nrow(d)) return(character(0))
    vapply(seq_len(nrow(d)), function(i) with(d[i, ], sprintf("%s & %.2f & %.2f & %s & %s & %s & %s & %s & %s \\\\", SP$nm[match(item, SP$lab)], sigma, sigma_two_step,
      pc0(momentary), pc0(person), pc0(day), sub(">", "$>$", sub("<", "$<$", pct(person_pc1, ""), fixed = TRUE), fixed = TRUE), pc0(day_pc1), pc0(day_pc2))), "") }
  sec <- function(axl, title) { r <- mk(axl); if (length(r)) c(sprintf("\\multicolumn{9}{l}{\\emph{%s}} \\\\", title), r) else character(0) }
  t3 <- c("\\begin{table}[!t]", "\\centering",
    "\\caption{Decomposition of one latent answer on three time axes: schedule time (main analysis), hours since waking (accelerometer wake-up, 0 to 15 hours) and clock time (7:00 to 22:00). Momentary, person and day give the shares of $1+\\widehat\\sigma^2$ due to $\\widehat\\sigma^2$, $\\int\\widehat\\Sigma_Z(t,t)\\,dt$ and $\\int\\widehat\\Sigma_X(t,t)\\,dt$. PC1 and PC2 give the shares of variance explained by the first two functional principal components of $\\widehat\\Sigma_Z$ (person) and $\\widehat\\Sigma_X$ (day). All columns use ORBIT-R except the third, from the two-step estimator ORBIT.}",
    "\\label{tab:supp-spaces-axes}", "\\small", "\\setlength{\\tabcolsep}{4pt}", "\\begin{tabular}{lcccccccc}", "\\toprule",
    " & \\multicolumn{2}{c}{$\\widehat\\sigma$} & \\multicolumn{3}{c}{Share of one answer (\\%)} & Person & \\multicolumn{2}{c}{Day (\\%)} \\\\",
    "\\cmidrule(lr){2-3}\\cmidrule(lr){4-6}\\cmidrule(lr){8-9}", "Item & ORBIT-R & ORBIT & Momentary & Person & Day & PC1 (\\%) & PC1 & PC2 \\\\", "\\midrule",
    sec("schedule time", "Schedule time"), sec("hours since waking", "Hours since waking"), sec("clock time", "Clock time"), "\\bottomrule", "\\end{tabular}", "\\end{table}")
  writeLines(t3, file); invisible(t3)
}

## ---------------- Supplement: fitted covariance surfaces (schedule time)
fig_cov <- function(fits, file) {
  lv <- c(SigmaZ = "Person level", SigmaX = "Day level"); tg <- SP$tg; th <- sp_theme()
  hh <- bind_rows(lapply(SP$items, function(i) bind_rows(lapply(names(lv), function(l)
    expand.grid(s = 12.5 * tg, t = 12.5 * tg) %>% mutate(item = SP$nm[[i]], level = lv[[l]], v = as.vector(fits$sched[[i]]$joint[[l]])))))) %>%
    mutate(item = factor(item, SP$nm[SP$items]), level = factor(level, lv))
  hm <- function(dd, cols, vals, lim, brk, ttl, top, bottom) ggplot(dd, aes(s, t, z = v)) + geom_raster(aes(fill = v)) +
    geom_contour(breaks = setdiff(round(seq(-0.4, 1, by = 0.1), 1), 0), colour = "grey20", linewidth = 0.15, alpha = 0.6) +
    geom_contour(breaks = 0, colour = "grey20", linewidth = 0.3, linetype = "22") + facet_grid(level ~ item) + coord_equal(expand = FALSE) +
    scale_fill_gradientn(colours = cols, values = scales::rescale(vals, from = lim), limits = lim, breaks = brk, oob = scales::squish) +
    scale_x_continuous(breaks = c(0, 6, 12)) + scale_y_continuous(breaks = c(0, 6, 12)) +
    labs(x = if (bottom) "Hours since schedule start" else NULL, y = "Hours", fill = ttl) + th +
    theme(panel.spacing = unit(0.5, "lines"), legend.key.height = unit(0.9, "lines"),
          strip.text.x = if (top) element_text(size = 9) else element_blank(), axis.text.x = if (bottom) element_text() else element_blank())
  pz <- hm(hh %>% filter(level == lv[["SigmaZ"]]), c("#F5F5F5", "#C7EAE5", "#80CDC1", "#35978F", "#01665E", "#003C30"), c(0, 0.2, 0.4, 0.6, 0.8, 1),
           c(0, 1), c(0, 0.5, 1), "Person level", TRUE, FALSE)
  px <- hm(hh %>% filter(level == lv[["SigmaX"]]), c("#8073AC", "#F7F7F7", "#F6E8C3", "#DFC27D", "#BF812D", "#8C510A"), c(-0.2, 0, 0.1, 0.2, 0.35, 0.5),
           c(-0.2, 0.5), c(-0.2, 0, 0.2, 0.4), "Day level", FALSE, TRUE)
  sp_save(patchwork::wrap_plots(pz, px, ncol = 1), file, 6.5, 3.3)
}

## ---------------- Supplement: model check on the answer scale
fig_corr_check <- function(res, file) {
  of <- res$obsfit %>% mutate(item = item_f(item), pair = factor(pair, c("Same day", "Different days")))
  p <- ggplot(of, aes(lag, colour = pair, fill = pair, shape = pair)) + geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.15, colour = NA) + geom_point(aes(y = obs), size = 1.3) + geom_line(aes(y = fit), linewidth = 0.7) +
    facet_wrap(~item, nrow = 1) + scale_colour_manual(values = c(`Same day` = "#B2182B", `Different days` = "#2166AC")) +
    scale_fill_manual(values = c(`Same day` = "#B2182B", `Different days` = "#2166AC")) + scale_shape_manual(values = c(`Same day` = 16, `Different days` = 17)) +
    scale_x_continuous(breaks = c(0, 4, 8, 12)) + labs(x = "Hours between the two answers", y = "Correlation of the two answers", colour = NULL, fill = NULL, shape = NULL) +
    sp_theme() + theme(legend.position = "bottom")
  sp_save(p, file, 6.5, 2.8)
}

## ---------------- Supplement: timing direction (energetic, not tired) on schedule time or hours since waking
fig_timing <- function(fits, res, axis = c("sched", "wake"), file) {
  axis <- match.arg(axis); Hh <- SP$H[[axis]]; axl <- SP$axis_lab[[axis]]; th <- sp_theme(); w <- trap_w(SP$tg)
  xlab <- if (axis == "sched") "Hours since schedule start" else "Hours since waking"
  L <- bind_rows(lapply(c("energetic", "tired"), function(i) { f <- fits[[axis]][[i]]; x <- f$joint; A <- f$A
    b <- fpc2(x$SigmaZ, w); m <- 2 * sqrt(b$lambda[2]) * b$psi[, 2]
    data.frame(item = SP$nm[[i]], hours = Hh * SP$tg, curve = rep(c("Population average", "Later timing", "Earlier timing"), each = length(SP$tg)),
               y = c(EW(0 * m, A, x$sigma), EW(m, A, x$sigma), EW(-m, A, x$sigma)), share = b$share[2]) })) %>%
    mutate(item = factor(item, SP$nm[c("energetic", "tired")]), curve = factor(curve, c("Earlier timing", "Population average", "Later timing")))
  S <- res$timing %>% filter(axis == axl, item %in% SP$lab[c("energetic", "tired")]) %>%
    mutate(item = factor(SP$nm[match(item, SP$lab)], SP$nm[c("energetic", "tired")]), sched_lab = factor(c("8:00", "9:00", "10:00")[schedule], c("8:00", "9:00", "10:00")))
  fitl <- res$timing_fit %>% filter(axis == axl, item %in% SP$lab[c("energetic", "tired")]) %>% mutate(item = factor(SP$nm[match(item, SP$lab)], levels(S$item)),
    lab = sprintf("%.2f SD per hour (p %s)", slope_per_hour, ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))))
  shr <- L %>% distinct(item, share) %>% mutate(lab = sprintf("PC2: %.0f%% of person-level variance", 100 * share))
  pl <- ggplot(L, aes(hours, y, colour = curve, linetype = curve)) + geom_line(linewidth = 0.7) + facet_wrap(~item, ncol = 1) +
    geom_text(data = shr, aes(x = 0.2, y = 1.15, label = lab), inherit.aes = FALSE, hjust = 0, size = 2.6, family = sp_font()) +
    scale_colour_manual(values = c("Earlier timing" = "#80CDC1", "Population average" = "black", "Later timing" = "#01665E")) +
    scale_linetype_manual(values = c("Earlier timing" = "22", "Population average" = "solid", "Later timing" = "solid")) +
    scale_y_continuous(limits = c(1, 5), breaks = 1:5) + labs(x = xlab, y = "Expected answer (1 to 5)", colour = NULL, linetype = NULL) + th +
    theme(legend.position = "bottom", legend.key.width = unit(1.2, "lines")) +
    guides(colour = guide_legend(nrow = 2, byrow = TRUE), linetype = guide_legend(nrow = 2, byrow = TRUE))
  pr <- ggplot(S, aes(wake_rel, pc2_sd)) + geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
    geom_point(aes(shape = sched_lab, colour = sched_lab), size = 1.4, alpha = 0.85) +
    geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black", linewidth = 0.6, fill = "grey80") +
    geom_text(data = fitl, aes(x = -2.3, y = 3.1, label = lab), inherit.aes = FALSE, hjust = 0, size = 2.6, family = sp_font()) + facet_wrap(~item, ncol = 1) +
    scale_colour_manual(values = c("8:00" = "#1B9E77", "9:00" = "#7570B3", "10:00" = "#D95F02")) + coord_cartesian(ylim = c(-3, 3.3)) +
    labs(x = "Wake-up relative to schedule group (hours)", y = "Standardized person-level PC2 score", colour = "Schedule", shape = "Schedule") + th +
    theme(legend.position = "bottom")
  g <- on_pdf(gridExtra::arrangeGrob(pl, pr, ncol = 2, widths = c(1, 1.1))); ggsave(file, g, width = 6.5, height = 4.6, device = cairo_pdf); invisible(g)
}

## ---------------- Supplement: daily pattern by schedule group
fig_by_schedule <- function(res, file) {
  bys <- res$by_schedule %>% mutate(item = item_f(item), schedule = factor(schedule, c("8:00", "9:00", "10:00")))
  p <- ggplot(bys, aes(hours, EW, colour = schedule, linetype = schedule)) + geom_line(linewidth = 0.7) + facet_wrap(~item, nrow = 1) +
    scale_colour_manual(values = c("8:00" = "#1B9E77", "9:00" = "#7570B3", "10:00" = "#D95F02")) + scale_x_continuous(breaks = c(0, 4, 8, 12)) +
    labs(x = "Hours since schedule start", y = "Expected answer (1 to 5)", colour = "Schedule start", linetype = "Schedule start") + sp_theme() +
    theme(legend.position = "bottom")
  sp_save(p, file, 6.5, 2.7)
}
