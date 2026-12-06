// Exact HMC for z ~ N(0, I_d) restricted to F z + g >= 0 (Pakman & Paninski 2014, JCGS 23:518-542).
// hmc_tmvn_mean_cpp returns the mean of n draws after burn-in, hmc_tmvn_draws_cpp the draws. Uses R's RNG (reproducible with set.seed).
#include <Rcpp.h>
#include <cmath>
#include <limits>
using namespace Rcpp;

static void hmc_run(const NumericMatrix& F, const NumericVector& g, const NumericVector& z0, int n, int burn, double Tt,
                    int max_bounce, std::vector<double>& mean, NumericMatrix* draws) {
  const int q = F.nrow(), d = F.ncol();
  const double two_pi = 2.0 * M_PI, eps = 1e-10, INF = std::numeric_limits<double>::infinity();
  std::vector<double> z(z0.begin(), z0.end()), a(d), b(d), x(d), v(d), Fa(q), Fb(q), Fx(q), Fv(q),
                      ff(q), FFt((size_t)q * q);
  mean.assign(d, 0.0);
  for (int j = 0; j < q; j++) { double s = 0; for (int k = 0; k < d; k++) s += F(j, k) * F(j, k); ff[j] = s; }
  for (int i = 0; i < q; i++) for (int j = 0; j < q; j++) {
    double s = 0; for (int k = 0; k < d; k++) s += F(i, k) * F(j, k); FFt[(size_t)i * q + j] = s; }
  for (int it = 0; it < n + burn; it++) {
    for (int k = 0; k < d; k++) { a[k] = R::norm_rand(); b[k] = z[k]; }
    for (int j = 0; j < q; j++) { double sa = 0, sb = 0;
      for (int k = 0; k < d; k++) { sa += F(j, k) * a[k]; sb += F(j, k) * b[k]; } Fa[j] = sa; Fb[j] = sb; }
    double tl = Tt; int last = -1, nb = 0;
    while (true) {
      double tmin = INF; int jmin = -1;
      for (int j = 0; j < q; j++) {
        double u = std::sqrt(Fa[j] * Fa[j] + Fb[j] * Fb[j]);
        if (u <= std::fabs(g[j])) continue;
        double phi = std::atan2(Fa[j], Fb[j]), r = -g[j] / u; if (r > 1) r = 1; if (r < -1) r = -1;
        double ac = std::acos(r), lo = (j == last) ? 1e-7 : eps, hi = two_pi - eps;
        double t1 = std::fmod(phi + ac, two_pi); if (t1 < 0) t1 += two_pi;
        double t2 = std::fmod(phi - ac, two_pi); if (t2 < 0) t2 += two_pi;
        if (t1 >= lo && t1 <= hi && t1 < tmin) { tmin = t1; jmin = j; }
        if (t2 >= lo && t2 <= hi && t2 < tmin) { tmin = t2; jmin = j; }
      }
      if (jmin < 0 || tmin >= tl || nb >= max_bounce) {
        double s = std::sin(tl), c = std::cos(tl);
        for (int k = 0; k < d; k++) x[k] = a[k] * s + b[k] * c;
        break;
      }
      double s = std::sin(tmin), c = std::cos(tmin);
      for (int k = 0; k < d; k++) { x[k] = a[k] * s + b[k] * c; v[k] = a[k] * c - b[k] * s; }
      for (int j = 0; j < q; j++) { Fx[j] = Fa[j] * s + Fb[j] * c; Fv[j] = Fa[j] * c - Fb[j] * s; }
      double coef = 2.0 * Fv[jmin] / ff[jmin];                       // reflect v off wall jmin
      for (int k = 0; k < d; k++) v[k] -= coef * F(jmin, k);
      for (int j = 0; j < q; j++) Fv[j] -= coef * FFt[(size_t)j * q + jmin];
      for (int k = 0; k < d; k++) { a[k] = v[k]; b[k] = x[k]; }
      for (int j = 0; j < q; j++) { Fa[j] = Fv[j]; Fb[j] = Fx[j]; }
      tl -= tmin; last = jmin; nb++;
    }
    bool feas = true;                                                 // guard against round-off escapes
    for (int j = 0; j < q && feas; j++) { double s = g[j];
      for (int k = 0; k < d; k++) s += F(j, k) * x[k]; if (s < -1e-8) feas = false; }
    if (feas) for (int k = 0; k < d; k++) z[k] = x[k];
    if (it >= burn) { for (int k = 0; k < d; k++) mean[k] += z[k];
      if (draws) for (int k = 0; k < d; k++) (*draws)(it - burn, k) = z[k]; }
  }
  for (int k = 0; k < d; k++) mean[k] /= n;
}

// Mean of n draws after burn-in.
// [[Rcpp::export]]
NumericVector hmc_tmvn_mean_cpp(NumericMatrix F, NumericVector g, NumericVector z0,
                                int n, int burn, double Tt, int max_bounce) {
  std::vector<double> mean; hmc_run(F, g, z0, n, burn, Tt, max_bounce, mean, nullptr);
  return NumericVector(mean.begin(), mean.end());
}

// The n draws after burn-in (n x d), for convergence diagnostics.
// [[Rcpp::export]]
NumericMatrix hmc_tmvn_draws_cpp(NumericMatrix F, NumericVector g, NumericVector z0,
                                 int n, int burn, double Tt, int max_bounce) {
  NumericMatrix draws(n, F.ncol()); std::vector<double> mean;
  hmc_run(F, g, z0, n, burn, Tt, max_bounce, mean, &draws);
  return draws;
}
