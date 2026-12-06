## settings.R -- the simulation settings of the manuscript. Each row is one setting with a stable ID; the seed of
## replicate r is setting_seed(seed_id, r).
##   SM  main study (Section 6, Figures 1-3, Table 1 Gaussian rows; supplementary non-Gaussian, rank, Dey et al. tables)
##   SL  logistic errors (Table 1, logistic rows)
##   SX  further designs and covariances (supplement)
## Covariance codes: A1 = covariance A (rank 3), C = covariance B (rank 5), B = covariance C (Matern), R9, R15.
## Seeds: settings that were first run in an earlier block of the project keep that block's seed, so that the same
## data are generated (seed_id: SM_ -> F_ for covariances B and C with Gaussian errors; SX_ -> F_ or EMA_ for B, C, R9, R15).
build_settings <- function(R = 100) {
  mk <- function(block, cov, sigma, mdesign, tdesign = "T1", delta = NA, G_true = "G1", n = c(100, 300, 600), thr = "i") {
    x <- expand.grid(block = block, cov = cov, thr = thr, sigma = sigma, mdesign = mdesign, tdesign = tdesign, delta = delta,
                     G_true = G_true, n = n, stringsAsFactors = FALSE)
    x$G_fit <- x$G_true; x$contam <- "none"; x$pc <- 0; x }
  s3 <- c(0.25, 0.5, 1); s4 <- c(0, 0.25, 0.5, 1); cs <- c("A1", "C", "B")
  sm <- rbind(mk("SM", cs, s4, "S2", "T1"), mk("SM", cs, s3, "S2", "T1", G_true = c("G2", "G3")),
              mk("SM", cs, s4, "S2", "T4", delta = 0.10))
  sx <- rbind(mk("SX", cs, s4, c("S1", "M", "D"), "T1"), mk("SX", cs, s4, "S2", c("T2", "T3")),
              mk("SX", cs, s4, c("E6", "E4"), "EMA"), mk("SX", c("R9", "R15"), s4, "S2", "T1"),
              mk("SX", c("R9", "R15"), s4, "S2", "T4", delta = 0.10))
  sl <- mk("SL", cs, c(0.25, 1), "S2", "T1", G_true = "G2", n = c(100, 600))
  S <- rbind(sm, sx, sl)
  S$ID <- with(S, paste(block, cov, thr, sprintf("s%.2f", sigma), mdesign, ifelse(is.na(delta), tdesign, sprintf("%s%.2f", tdesign, delta)),
                        G_true, paste0("fit", G_fit), paste0("n", n), sep = "_"))
  S$seed_id <- with(S, ifelse(block == "SM" & cov %in% c("B", "C") & G_true == "G1", sub("^SM_", "F_", ID),
                       ifelse(block == "SX" & cov %in% c("B", "C", "R9", "R15"), paste0(ifelse(tdesign == "EMA", "EMA_", "F_"), sub("^SX_", "", ID)), ID)))
  stopifnot(!anyDuplicated(S$ID)); S$R <- R
  S
}
get_setting <- function(ID, S = build_settings()) { s <- S[S$ID == ID, ]; if (nrow(s) != 1) stop("unknown setting ID: ", ID); as.list(s) }
## stable integer seed from a setting ID and the replicate index
setting_seed <- function(ID, rep) {
  h <- sum(utf8ToInt(ID) * seq_along(utf8ToInt(ID)) * 31L) %% 100003L
  as.integer((h * 10007 + rep) %% .Machine$integer.max)
}
