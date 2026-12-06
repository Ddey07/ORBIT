## install.R -- install everything needed to reproduce the paper (run once from the repository root: Rscript install.R).
## 1. CRAN packages for orbit, the figures and the SPACES pipeline, and the dependencies of the Dey et al. packages.
## 2. The two packages of Dey et al. (2024) used as the comparison method, at the versions used for the paper
##    (SGCTools 1.1.5, M2FPCA 0.1.3), from the source tarballs in vendor/.
## 3. The orbit package (this repository).
lib <- Sys.getenv("R_LIBS_USER"); if (nzchar(lib)) dir.create(lib, showWarnings = FALSE, recursive = TRUE)
cran <- c("Rcpp", "mgcv", "quadprog", "mvtnorm", "posterior", "testthat",                  # orbit
          "dplyr", "tidyr", "ggplot2", "patchwork", "gridExtra", "scales", "png",           # figures and tables
          "rmarkdown", "knitr",                                                              # SPACES pipeline
          "Matrix", "fMultivar", "fda", "minpack.lm", "mixedCCA", "numDeriv", "tmvtnorm")   # SGCTools and M2FPCA
need <- setdiff(cran, rownames(installed.packages()))
if (length(need)) install.packages(need, repos = "https://cloud.r-project.org")
install.packages("vendor/SGCTools_1.1.5.tar.gz", repos = NULL, type = "source")
install.packages("vendor/M2FPCA_0.1.3.tar.gz", repos = NULL, type = "source")
install.packages("orbit", repos = NULL, type = "source")
for (p in c("orbit", "SGCTools", "M2FPCA")) cat(p, as.character(packageVersion(p)), "\n")
