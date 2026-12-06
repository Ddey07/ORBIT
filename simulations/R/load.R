## load.R -- load the orbit package, the Dey et al. packages and the simulation modules (run from simulations/)
suppressPackageStartupMessages({ library(orbit); library(SGCTools); library(M2FPCA) })
for (f in c("dgp.R", "helpers.R", "dey.R", "settings.R", "replicate_main.R", "replicate_logis.R", "replicate_supp.R"))
  source(file.path("R", f))
