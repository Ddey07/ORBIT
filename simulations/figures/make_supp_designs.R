## make_supp_designs.R -- supplementary figure of the visit designs: visit times of 12 simulated subjects under each
## design (uniform 5-10 visits, front-loaded, clustered, minimum gap 0.10, six and four prompts per day).
## Each panel has its own axis; the two prompt-schedule panels also show the clock time of the simulated day (7:00 to 22:00).
inp <- function(f) file.path(Sys.getenv("SIM_RESULTS", "stored"), f)
outp <- function(f) { d <- Sys.getenv("SIM_OUTPUT", "output"); dir.create(d, showWarnings = FALSE, recursive = TRUE); file.path(d, f) }
suppressPackageStartupMessages({ library(orbit); library(ggplot2); library(dplyr) })
source("R/dgp.R")
set.seed(20261201); ns <- 12
des <- list(Uniform = c("S2", "T1"), `Front-loaded` = c("S2", "T2"), Clustered = c("S2", "T3"), `Minimum gap 0.10` = c("S2", "T4"),
            `Six prompts` = c("E6", "EMA"), `Four prompts` = c("E4", "EMA"))
pts <- bind_rows(lapply(names(des), function(nm) { d <- des[[nm]]
  tt <- lapply(seq_len(ns), function(i) if (d[2] == "EMA") draw_ema(d[1]) else draw_times(draw_m(1, d[1]), d[2], delta = if (d[2] == "T4") 0.10 else NA))
  data.frame(design = nm, subject = rep(seq_len(ns), lengths(tt)), t = unlist(tt)) })) %>% mutate(design = factor(design, names(des)))
fam <- "Latin Modern Roman"
panel <- function(nm, bottom, left) {
  ema <- grepl("prompts", nm)
  ggplot(pts %>% filter(design == nm), aes(t, subject)) + geom_hline(yintercept = 1:ns, colour = "grey88", linewidth = 0.3) +
    geom_point(size = 1.1, colour = "#1f77b4") + scale_y_continuous(breaks = c(1, 6, 12), limits = c(0.5, ns + 0.5), expand = c(0, 0)) +
    scale_x_continuous(breaks = c(0, 0.25, 0.5, 0.75, 1), labels = c("0.00", "0.25", "0.50", "0.75", "1.00"), limits = c(-0.02, 1.02), expand = c(0, 0),
                       sec.axis = if (ema) sec_axis(~ 7 + 15 * ., breaks = c(7, 12, 17, 22), labels = c("7:00", "12:00", "17:00", "22:00")) else waiver()) +
    labs(x = if (bottom) expression("Time " * italic(t)) else NULL, y = if (left) "Subject" else NULL, title = nm) +
    theme_bw(base_size = 9, base_family = fam) +
    theme(panel.grid = element_blank(), plot.margin = margin(2, 9, 2, 2), plot.title = element_text(size = 9, hjust = 0.5, margin = margin(0, 0, if (ema) 1 else 4, 0)),
          axis.text.x = if (bottom || ema) element_text(size = 7) else element_blank(), axis.text.x.bottom = if (bottom) element_text(size = 7) else element_blank(),
          axis.ticks.x.bottom = if (bottom) element_line() else element_blank(), axis.text.y = if (left) element_text(size = 7) else element_blank(),
          axis.ticks.y = if (left) element_line() else element_blank())
}
nms <- levels(pts$design)
p <- patchwork::wrap_plots(lapply(seq_along(nms), function(k) panel(nms[k], bottom = k > 3, left = k %in% c(1, 4))), nrow = 2)
ggsave(outp("sim_supp_designs.pdf"), p, width = 6.5, height = 3.6, device = cairo_pdf)
