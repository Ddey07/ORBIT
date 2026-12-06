## eigen_signs.R -- signs of the eigenvectors of the simulation covariances in the runs behind the stored results.
## make_kl_sampler() draws the latent processes from the eigendecomposition of each covariance on a 401-point grid.
## Eigenvectors are defined only up to sign, and the sign returned depends on the linear algebra library and its number of
## threads. For eigenvector v_k, the sign is s_k = sign(sum(g * v_k)) with g = seq(1, 2, length.out = 401)^1.3, and
## make_kl_sampler() turns every eigenvector to these signs, so that a seed gives the same simulated data on every platform.
## Source: tools/eigen_signs.R (output tools/eigen_signs_cluster.rds) run on the cluster as the simulation tasks were (Slurm, one CPU, OMP/OPENBLAS/FLEXIBLAS
## threads = 1; FlexiBLAS OpenBLAS, LAPACK 3.11.0). The signs of A1, C and R9 were also verified independently by matching
## replicates against the stored results.
EIGEN_SIGNS <- list(
  A1 = c(1, -1, 1),
  C = c(-1, 1, 1, -1, 1),
  B = c(1, 1, -1, 1, -1, -1, -1, 1, -1, 1, -1, 1, -1, -1, 1, 1, -1, 1, -1, 1, -1, -1, 1, 1, -1, 1, 1, -1, 1, 1, 1,
        -1, 1, -1, -1, 1, -1, 1, -1, -1, 1, -1, -1, -1, 1, -1, 1, -1, 1, -1, -1, -1, -1, 1, -1, -1, 1, -1, 1,
        1, 1, -1, 1, -1, 1, 1, -1, -1, 1, 1, -1, 1, 1, -1, 1, 1, 1, -1, 1, -1, 1, -1, 1, 1, -1, -1, 1, 1, -1,
        -1, 1, 1, -1, -1, 1, 1, 1, -1, 1, -1, 1, -1, -1, 1, 1, 1, -1, 1, -1, 1, 1, -1, -1, -1, 1, 1, 1, -1,
        1, -1, -1, 1, 1, -1, 1, -1, -1, -1, -1, 1, 1, 1, 1, -1, -1, -1, -1, 1, -1, 1, -1, 1, 1, -1, -1, -1,
        -1, -1, -1, -1, 1, 1, 1, 1, 1, -1, 1, 1, 1, 1, 1, 1, -1, 1, -1, 1, -1, -1, -1, -1, -1, 1, -1, 1, 1,
        -1, 1, -1, -1, -1, 1, -1, 1, -1, 1, 1, 1, 1, 1, 1, 1, 1, -1, -1, -1, -1, -1, -1, 1, -1, 1, 1, 1, 1,
        -1, -1, -1, -1, -1, -1, -1, 1, 1, 1, -1, 1, -1, -1, -1, 1, 1, -1, -1, -1, -1, 1, -1, 1, -1, -1, -1,
        -1, 1, 1, -1, -1, 1, -1, 1, 1, 1, -1, -1, -1, 1, -1, -1, -1, 1, 1, -1, 1, -1, 1, 1, -1, -1, -1),
  R9 = c(-1, 1, 1, 1, 1, -1, 1, -1, 1),
  R15 = c(-1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1, -1, 1)
)
