# ORBIT: An ORdinal BrIdge to noisy latent Trajectories

Code and reproduction materials for the paper

> **ORBIT: An ORdinal BrIdge to noisy latent Trajectories**  
> Ana-Maria Staicu (North Carolina State University), Debangan Dey (Texas A&M University),
> Mihai Nicola (Stevens Institute of Technology) and Tyler Prochnow (Texas A&M University).  
> Manuscript in preparation.

Repository: https://github.com/Ddey07/ORBIT. Maintainer of the R package: Debangan Dey (debangan@tamu.edu).

The repository contains

| Folder | Content |
|---|---|
| `orbit/` | The R package `orbit`: ORBIT (two-step estimator under full coverage), ORBIT-R (joint estimator under a minimum time gap), their multilevel versions, and prediction of latent trajectories by exact Hamiltonian Monte Carlo (HMC). |
| `vendor/` | Source tarballs of the two R packages of Dey et al. (2024) used as the comparison method, at the versions used for the paper: `SGCTools_1.1.5.tar.gz` and `M2FPCA_0.1.3.tar.gz`. |
| `simulations/` | Simulation study (Section 6 and Supplementary Section B): data generation, one replicate per seed, cluster scripts, the stored results of all replicates, and the scripts that draw every simulation figure and table. |
| `spaces/` | Analysis of the SPACES data (Section 7 and Supplementary Section C) as an R Markdown pipeline, with synthetic data that have the structure of the real files. |

## Installation

R 4.1 or later and a C++ compiler (for `Rcpp`).

```sh
git clone https://github.com/Ddey07/ORBIT.git
cd ORBIT
Rscript install.R
```

This installs the CRAN dependencies, the two vendored packages of Dey et al., and `orbit`. The package tests
(`R CMD check orbit` or `testthat::test_local("orbit")`) take about 30 seconds.
To install only the package: `remotes::install_github("Ddey07/ORBIT", subdir = "orbit")`.

A minimal example with the package:

```r
library(orbit)
## dat: one row per answer, with columns id (subject), t (time in [0, 1]) and W (category 1, ..., L)
fit  <- orbit(dat, L = 5)              # ORBIT: sigma, Sigma, thresholds, under full coverage
fitR <- orbit_r(dat, L = 5)            # ORBIT-R under a minimum time gap
pred <- predict_orbit(fit, newdata, L = 5)
```

## Simulations (Section 6, Supplementary Section B)

All commands are run from `simulations/`.

**Figures and tables from the stored results (a few minutes).** `stored/` holds one row per simulated data set for
every setting of the paper (`stream_replicates.csv`, `deyc2_replicates.csv`, `logis_replicates.csv`,
`supp_replicates.csv`) and the HMC check (`hmc_diag.rds`).

```sh
for f in make_sim_figures make_supp_sim make_supp_further make_supp_designs table_hmc; do Rscript figures/$f.R; done
```

The figures and LaTeX tables are written to `output/` (set `SIM_OUTPUT` to change it; set `SIM_RESULTS=results` to use
results from a rerun).

**Rerunning the replicates.** Each replicate is identified by its setting and replicate number, which fix its seed
(`R/settings.R`). The full study has 438 settings with 100 replicates each and took about 1,750 CPU hours.

```sh
Rscript make_manifest.R all 10                       # one line per task: setting, first and last replicate
mkdir -p logs
sbatch --array=1-$(wc -l < slurm/manifest_all.txt) slurm/submit_array.sh slurm/manifest_all.txt
Rscript summarize.R results results                  # collect the replicates into the CSV files
SIM_RESULTS=results Rscript figures/make_sim_figures.R
```

A single replicate runs with `Rscript run_one.R <setting ID> <first rep> <last rep>`.
`Rscript check_reproduction.R quick` reruns eight replicates that cover every block, design and method and compares
them with the stored results (about 10 minutes on one core).

## SPACES analysis (Section 7, Supplementary Section C)

**Data availability.** The SPACES data are not publicly available. For questions about the data, please contact
Tyler Prochnow (Texas A&M University), principal investigator of the SPACES study. So that the analysis can be run
end to end, this repository includes synthetic data with the same files and variables (below).

**Synthetic data.** `spaces/synthetic_data/` holds synthetic versions of the three study files
(`SPACES_Y1Y2_{prompt,day,person}_level_deid.csv`), with the same columns that the analysis uses. They were generated
by `generate_synthetic.R` from `synthetic_params.rds`, which holds only population-level quantities of the real data
and of the fitted model: the fitted covariance surfaces, noise levels and thresholds of the five items, correlations
of principal component scores across items, and summaries of the design (schedules, completion, response delays,
wake-up times, age, sex and CES-DC distribution). No record of a participant is included. The synthetic data have
104 adolescents with six prompts per day for 7 days, as in the study.

**Pipeline.** From `spaces/`:

```sh
Rscript -e 'rmarkdown::render("spaces_pipeline.Rmd")'                            # synthetic data
Rscript -e 'rmarkdown::render("spaces_pipeline.Rmd", params = list(data = "real", data_dir = "/path/to/SPACES/Data"),
                              output_file = "spaces_pipeline_real.html")'           # real data
```

The pipeline fits the multilevel ORBIT and ORBIT-R models of the five items on three time axes (15 fits, about two
hours on one core; they are cached in `cache_<data>/` and reused), predicts the person-level and day-level
trajectories by HMC, and writes every SPACES figure and table of the paper, and a list of the numbers quoted in the
text (`numbers.csv`), to `output_<data>/`. `Rscript run_fits.R <data dir> <cache dir> <axes> <items>` runs the fits
outside R Markdown, for example in parallel processes.

With the real data, `tools/check_real.R` compares the pipeline with the original analysis. The fits and HMC
predictions on schedule time and clock time agree exactly, and so do all 28 numbers quoted in Section 7 and the
supplement and both SPACES tables. On hours since waking (supplement only), the original ORBIT-R fits were started
from an earlier version of the single-level fit, so the refits differ in the fourth decimal; every reported number
is unchanged. With the synthetic data, the numbers differ from the paper, and the document compares the estimates
with the values that generated the data.

## Where each result comes from

| Paper | File | Script |
|---|---|---|
| Figure 1 | `fig_intro.pdf` | `spaces/spaces_pipeline.Rmd` (`fig_intro`) |
| Figure 2 | `sim_sigma.pdf` | `simulations/figures/make_sim_figures.R` |
| Figures 3, 4 | `sim_mise_fullcov.pdf`, `sim_mise_gap.pdf` | `simulations/figures/make_sim_figures.R` |
| Table 1 | `table_sim_pred.tex` | `simulations/figures/make_sim_figures.R` |
| Figure 5 | `fig_spaces_profile.pdf` | `spaces/spaces_pipeline.Rmd` (`fig_profile`) |
| Figure 6 | `fig_spaces_acf.pdf` | `spaces/spaces_pipeline.Rmd` (`fig_acf`) |
| Figure 7 | `fig_spaces_eigen.pdf` | `spaces/spaces_pipeline.Rmd` (`fig_eigen`) |
| Figure 8 | `fig_spaces_traj.pdf` | `spaces/spaces_pipeline.Rmd` (`fig_traj`) |
| Supplement: covariances, designs, noise | `sim_supp_covariances.pdf`, `sim_supp_designs.pdf`, `sim_supp_noise.pdf` | `make_supp_sim.R`, `make_supp_designs.R` |
| Supplement: non-Gaussian errors, rank, Dey et al. target, Adjusted Dey et al. | `table_supp_nongauss.tex`, `table_supp_rank.tex`, `table_supp_dey_target.tex`, `table_supp_adjdey.tex` | `make_supp_sim.R`, `make_sim_figures.R` |
| Supplement: prediction figure | `sim_pred_fullcov.pdf`, `sim_pred_gap.pdf` | `make_sim_figures.R` |
| Supplement: HMC check | `table_supp_hmc.tex` | `table_hmc.R` (from `stored/hmc_diag.rds`; rerun with `diag_hmc.R`) |
| Supplement: further designs and covariances, Dey et al. failures | `table_supp_further_{A,B,C,R}.tex`, `table_supp_dey_fail.tex` | `make_supp_further.R` |
| Supplement: SPACES sample, three time axes | `table_spaces_sample.tex`, `table_supp_spaces_axes.tex` | `spaces/spaces_pipeline.Rmd` |
| Supplement: SPACES covariances, model check, schedules, timing | `fig_supp_spaces_{cov,corr_check,by_schedule,timing,timing_wake}.pdf` | `spaces/spaces_pipeline.Rmd` |

## Reproducibility notes

* Every random step is seeded. A simulation replicate uses the seed of its setting and replicate number; the SPACES
  fits use fixed seeds in `spaces/R/spaces_fit.R`.
* The HMC chains use L'Ecuyer random-number streams. The draws depend on the number of streams (`streams = 2` in the
  paper), not on the number of cores, so the predictions are the same on any machine, including Windows.
* The simulated latent processes are drawn from the eigendecomposition of each covariance. Eigenvectors are only
  defined up to sign, and linear algebra libraries (and even their number of threads) differ in the sign they return.
  `simulations/R/eigen_signs.R` fixes the signs to those of the runs behind the stored results, so that a replicate
  gives the same data on every platform. The estimates then agree with the stored results to floating-point
  precision (`check_reproduction.R`); a choice made by comparing two nearly equal criteria, such as the number of basis
  functions that Dey et al. select by BIC, can occasionally flip on another platform.
* Software versions of the runs behind the paper are listed in `sessionInfo.txt`.

## License

GPL (>= 3), the license of the vendored packages SGCTools and M2FPCA. See `LICENSE`.
