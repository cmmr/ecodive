// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// The negative binomial (NB) log-likelihood of one count and its
// derivatives in the dispersion, written from the NB density
//
//   P(y) = Gamma(y + 1/a) / (Gamma(1/a) y!) (1 / (1 + a mu))^(1/a)
//          (a mu / (1 + a mu))^y,    Var(y) = mu + a mu^2,
//
// in forms that stay accurate as a -> 0 (the Poisson limit). Shared by
// deseq2.c and, later, the edgeR and limma ports (plans/edger.md). Only
// whole counts y >= 0 are handled. Threads may call every function here.

#include "ecodive.h"
#include "special.h"


// G(y, a) = lgamma(y + 1/a) - lgamma(1/a) + y log(a), which for whole y is
// sum_{k < y} log(1 + k a), and its first two derivatives in a. For small
// a (below 1e-2) and counts up to NB_SMALL, the sums themselves (exact as a
// -> 0, where the differences below cancel); otherwise the differences of
// lgamma, digamma and trigamma (to about 1e-12 there).
#define NB_SMALL 64

void nb_gterms (double y, double a, double *g, double *g1, double *g2) {

  if (y < 1) { *g = 0; *g1 = 0; *g2 = 0; return; }

  if (y <= NB_SMALL && a < 1e-2) {
    double s = 0, s1 = 0, s2 = 0;
    int m = (int) y;
    for (int k = 1; k < m; k++) {
      double u = 1 + k * a;
      s  += log1p(k * a);
      s1 += k / u;
      s2 -= (k / u) * (k / u);
    }
    *g = s; *g1 = s1; *g2 = s2;
    return;
  }

  double r  = 1 / a;
  double d1 = sp_digamma(y + r) - sp_digamma(r);
  double t1 = sp_trigamma(y + r) - sp_trigamma(r);
  *g  = sp_lgamma(y + r) - sp_lgamma(r) + y * log(a);
  *g1 = y / a - d1 / (a * a);
  *g2 = -y / (a * a) + 2 * d1 / (a * a * a) + t1 / (a * a * a * a);
}


// h(x) = log(1 + x) - x / (1 + x), and k(x) = x^2 / (1 + x)^2 - 2 h(x),
// by their series for small x (where the differences cancel).
static double nb_h (double x) {
  if (x < 1e-2) {
    double s = 0, p = x;
    for (int k = 2; k <= 14; k++) {
      p *= x;
      double t = (double) (k - 1) / k * p;
      s += (k % 2) ? -t : t;
    }
    return s;
  }
  return log1p(x) - x / (1 + x);
}

static double nb_k (double x) {
  if (x < 1e-2) {
    double s = 0, p = x * x;
    for (int k = 3; k <= 16; k++) {
      p *= x;
      double t = (double) (k - 1) * (k - 2) / k * p;
      s += (k % 2) ? -t : t;
    }
    return s;
  }
  double q = x / (1 + x);
  return q * q - 2 * nb_h(x);
}


// The log density of NB(y; mu, a), with lgamma(y + 1) (lgy1; NaN to
// compute it).
double nb_logdens (double y, double mu, double a, double lgy1) {
  if (ISNAN(lgy1)) lgy1 = sp_lgamma(y + 1);
  double g = 0;
  if (y >= 1) {
    if (y <= NB_SMALL && a < 1e-4) {
      int m = (int) y;
      for (int k = 1; k < m; k++) g += log1p(k * a);
    }
    else g = sp_lgamma(y + 1 / a) - sp_lgamma(1 / a) + y * log(a);
  }
  double lm = y > 0 ? y * log(mu) : 0;
  return g - lgy1 + lm - (y + 1 / a) * log1p(a * mu);
}


// The log density's first and second derivatives in a (not log a), mu
// fixed. Its value (without lgamma(y + 1)) through *ll when ll isn't NULL.
void nb_logdens_da (double y, double mu, double a, double *ll, double *d1, double *d2) {
  double g, g1, g2;
  nb_gterms(y, a, &g, &g1, &g2);
  double x = a * mu, u = 1 + x;
  if (ll) *ll = g + (y > 0 ? y * log(mu) : 0) - (y + 1 / a) * log1p(x);
  *d1 = g1 - y * mu / u + nb_h(x) / (a * a);
  *d2 = g2 + y * (mu / u) * (mu / u) + nb_k(x) / (a * a * a);
}

