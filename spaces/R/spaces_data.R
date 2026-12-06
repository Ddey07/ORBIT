## spaces_data.R -- read the three SPACES files (real or synthetic) and prepare the answers exactly as in the paper.
## The real files are not public. The synthetic files in spaces/synthetic_data/ have the same names and columns.

SP <- list(
  items = c("happy", "energetic", "relaxed", "tired", "stressed"),            # display order
  rev   = c("tired", "stressed"),                                            # reversed so that 5 = best state
  lab   = c(happy = "happy", energetic = "energetic", relaxed = "relaxed", tired = "not tired", stressed = "not stressed"),
  nm    = c(happy = "Happy", energetic = "Energetic", relaxed = "Relaxed", tired = "Not tired", stressed = "Not stressed"),
  tg    = seq(0, 1, length.out = 51),
  L     = 5L,
  H     = c(sched = 12.5, wake = 15, clock = 15),                             # hours per unit of t on each axis
  exclude = "267_y2"                                                          # real data: two study days only
)
SP$axis_lab <- c(sched = "schedule time", wake = "hours since waking", clock = "clock time")

hm <- function(x) { z <- strsplit(as.character(x), ":"); vapply(z, function(v) as.numeric(v[1]) + as.numeric(v[2]) / 60, 0) }

## Schedule time: hours since the start of the family's 12-hour prompt schedule (8:00, 9:00 or 10:00), answers up to
## 12.5 h after the start, mapped to [0, 1].
add_sched_time <- function(a, end_h = 12.5) {
  a$sched_start <- c(8, 9, 10)[a$schedule]
  a$t_sched_h <- a$clock - a$sched_start
  a$in_sched <- !is.na(a$t_sched_h) & a$t_sched_h >= 0 & a$t_sched_h <= end_h
  a$t_sched <- a$t_sched_h / end_h
  a
}

## First two functional principal components of a covariance surface on a grid with quadrature weights w.
## PC1 has a positive integral (higher = better state); PC2 increases over the day.
fpc2 <- function(S, w) {
  S <- (S + t(S)) / 2; Sw <- S * outer(sqrt(w), sqrt(w)); e <- eigen(Sw, symmetric = TRUE)
  psi <- e$vectors[, 1:2] / sqrt(w); n <- length(w)
  if (sum(w * psi[, 1]) < 0) psi[, 1] <- -psi[, 1]
  if (psi[n, 2] < psi[1, 2]) psi[, 2] <- -psi[, 2]
  colnames(psi) <- c("pc1", "pc2")
  list(psi = psi, share = setNames(pmax(e$values[1:2], 0) / sum(pmax(e$values, 0)), c("pc1", "pc2")), lambda = pmax(e$values[1:2], 0))
}

## read_spaces(dir): prompts (pr), answered prompts on the three time axes (ans: original direction; ans_al: tired and
## stressed reversed, with schedule time), baseline (base), day-level wake-up (daycov) and the person file (per).
read_spaces <- function(dir, exclude = SP$exclude) {
  rd <- function(f) read.csv(file.path(dir, f), check.names = TRUE)
  pr  <- rd("SPACES_Y1Y2_prompt_level_deid.csv") %>% mutate(child = paste0(ID, "_y", studyyear)) %>% filter(!child %in% exclude)
  day <- rd("SPACES_Y1Y2_day_level_deid.csv")
  per <- rd("SPACES_Y1Y2_person_level_deid.csv") %>% mutate(child = paste0(ID, "_y", studyyear)) %>% filter(!child %in% exclude)
  ans <- pr %>% filter(Completed.Session == 1, !is.na(happy)) %>%
    mutate(clock = hm(Session.Instance.Start.Time), protocol = factor(schedule, 1:3, c("8:00-20:00", "9:00-21:00", "10:00-22:00")))
  ## wake-up time of each adolescent-day (accelerometer, hours after midnight of the previous day); outside 3:00-16:00 missing
  day <- day %>% mutate(child = paste0(ID, "_y", studyyear), wake = as.numeric(night_before_wakeup) - 24,
                        wake = ifelse(wake >= 3 & wake <= 16, wake, NA))
  ans <- ans %>% left_join(day %>% select(child, date, wake), by = c("child", "date"))
  ## missing wake-up: the adolescent's median over the other days, else the median of the schedule
  ans <- ans %>% group_by(child) %>% mutate(wake_child = median(wake, na.rm = TRUE)) %>%
    group_by(protocol) %>% mutate(wake_proto = median(wake, na.rm = TRUE)) %>% ungroup() %>%
    mutate(wake_src = ifelse(!is.na(wake), "measured", ifelse(!is.na(wake_child), "child median", "protocol median")),
           wake_use = coalesce(wake, wake_child, wake_proto),
           t_clock = (clock - 7) / 15, t_wake = (clock - wake_use) / 15,
           in_clock = t_clock >= 0 & t_clock <= 1, in_wake = t_wake >= 0 & t_wake <= 1)
  ans_al <- ans
  for (it in SP$rev) ans_al[[it]] <- 6 - ans_al[[it]]
  ans_al <- add_sched_time(ans_al)
  base <- per %>% transmute(child, age, female = as.integer(sex == 2), year2 = as.integer(studyyear == 2), depression = CESDC_sum)
  daycov <- day %>% transmute(child, date, wakeup = as.numeric(night_before_wakeup) - 24) %>%
    mutate(wakeup = ifelse(wakeup >= 3 & wakeup <= 16, wakeup, NA))
  list(pr = pr, ans = ans, ans_al = ans_al, per = per, base = base, daycov = daycov)
}

## answers of one item on one axis: child, id (adolescent-day), t in [0, 1], W in 1..5
axis_data <- function(a, item, axis) {
  a <- a[!is.na(a[[item]]), ]
  a <- a[switch(axis, sched = a$in_sched, wake = a$in_wake, clock = a$in_clock), ]
  data.frame(child = a$child, id = paste(a$child, a$date), t = switch(axis, sched = a$t_sched, wake = a$t_wake, clock = a$t_clock),
             W = as.integer(a[[item]]))
}
