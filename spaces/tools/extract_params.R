## extract_params.R -- aggregate parameters of the real SPACES data and of its fitted model, used to generate the synthetic
## data (generate_synthetic.R). Run by the authors on the real data; the result, synthetic_params.rds, is in the repository.
## It holds population-level quantities only: the fitted covariance surfaces, noise standard deviations and thresholds on
## schedule time, correlation matrices of principal component scores across items, and summaries of the design (schedule
## and study-year counts, distributions of age, sex, completion, response delay and wake-up time). No individual record.
##   Rscript tools/extract_params.R <real data dir> <cache dir of the real-data fits (schedule time)>
suppressPackageStartupMessages({ library(dplyr); library(orbit) })
source("R/spaces_data.R")
a <- commandArgs(TRUE); if (length(a) < 2) stop("usage: Rscript tools/extract_params.R <data dir> <cache dir>")
spd <- read_spaces(a[1]); tg <- SP$tg; w <- trap_w(tg)
fits <- setNames(lapply(SP$items, function(it) readRDS(file.path(a[2], sprintf("fit_sched_%s.rds", it)))), SP$items)

## model on schedule time
model <- lapply(fits, function(f) list(sigma = f$joint$sigma, SigmaZ = f$joint$SigmaZ, SigmaX = f$joint$SigmaX, A = f$A))
## correlation across items of the person-level (Z) and day-level (X) scores on PC1 and PC2
score <- function(f, lev, k) { b <- fpc2(f$joint[[if (lev == "Z") "SigmaZ" else "SigmaX"]], w)
  M <- if (lev == "Z") f$Zhat else f$Xhat; drop(M %*% (b$psi[, k] * w)) }
cmat <- function(lev, k) { S <- sapply(fits, score, lev = lev, k = k); cor(S) }
corr <- list(Z1 = cmat("Z", 1), Z2 = cmat("Z", 2), X1 = cmat("X", 1), X2 = cmat("X", 2))

## design
pr <- spd$pr %>% mutate(sched_start = c(8, 9, 10)[schedule], nrel = hm(sub(".* ", "", Notification.Time)) - sched_start,
                        slot = pmin(floor(nrel / 2) + 1, 6), done = Completed.Session == 1 & !is.na(happy))
comp <- pr %>% group_by(child) %>% summarise(p = mean(done))
m <- mean(comp$p); v <- var(comp$p); k <- m * (1 - m) / v - 1
slot_rate <- pr %>% group_by(slot) %>% summarise(rate = mean(done))
ans <- spd$ans
delay <- 60 * (ans$clock - hm(sub(".* ", "", ans$Notification.Time)))
notif <- pr %>% group_by(child, date) %>% arrange(nrel, .by_group = TRUE) %>% summarise(g = min(diff(nrel)), .groups = "drop")
per <- spd$per
design <- list(
  n_year = as.vector(table(factor(per$studyyear, 1:2))),
  age = table(per$age), sex = table(per$sex), ethnicity = table(per$Ethnicity),
  days = table(tapply(pr$date, pr$child, function(x) length(unique(x)))),
  prompts_per_day = 6L, window_h = 2, min_gap_min = 60 * min(notif$g, na.rm = TRUE),
  completion_beta = c(a = m * k, b = (1 - m) * k),
  slot_logit = qlogis(slot_rate$rate) - qlogis(mean(pr$done)),
  delay_q = quantile(delay, seq(0, 1, 0.01), names = FALSE))
sch <- spd$pr %>% distinct(child, schedule)
design$n_schedule <- as.vector(table(factor(sch$schedule, 1:3)))

## wake-up and its link with the person-level PC2 (timing) score of energetic, within schedule group
wk <- spd$daycov %>% inner_join(sch, by = "child") %>% mutate(offset = c(8, 9, 10)[schedule] - wakeup)
pm <- wk %>% group_by(child, schedule) %>% summarise(wake = mean(wakeup, na.rm = TRUE), .groups = "drop") %>%
  group_by(schedule) %>% mutate(wake_rel = wake - median(wake, na.rm = TRUE)) %>% ungroup()
within_sd <- wk %>% group_by(child) %>% mutate(d = wakeup - mean(wakeup, na.rm = TRUE)) %>% pull(d) %>% sd(na.rm = TRUE)
s2 <- score(fits$energetic, "Z", 2); s2 <- data.frame(child = names(s2), s2 = s2 / sd(s2)) %>% inner_join(pm, by = "child")
wake <- list(offset_median = tapply(wk$offset, wk$schedule, median, na.rm = TRUE), person_sd = sd(pm$wake_rel, na.rm = TRUE),
             within_sd = within_sd, p_missing = mean(is.na(wk$wakeup)), rho_pc2_energetic = cor(s2$s2, s2$wake_rel, use = "complete.obs"))
## CES-DC and the person-level PC1 score of happy
s1 <- score(fits$happy, "Z", 1); dd <- data.frame(child = names(s1), s1 = s1) %>% inner_join(spd$base, by = "child")
cesdc <- list(mean = mean(per$CESDC_sum, na.rm = TRUE), sd = sd(per$CESDC_sum, na.rm = TRUE), max = 60,
              p = seq(0, 1, by = 0.05), q = quantile(per$CESDC_sum, seq(0, 1, by = 0.05), na.rm = TRUE, names = FALSE),
              rho_pc1_happy = cor(dd$s1, dd$depression, use = "complete.obs"))

params <- list(tg = tg, items = SP$items, n_child = nrow(per), model = model, corr = corr, design = design, wake = wake, cesdc = cesdc,
               note = "Aggregate parameters of the SPACES data and of the fitted multilevel ORBIT-R model on schedule time; no individual records.")
saveRDS(params, "synthetic_params.rds")
str(params[c("n_child", "design", "wake", "cesdc")], max.level = 2)
