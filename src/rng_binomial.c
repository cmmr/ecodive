// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Binomial, multinomial and hypergeometric draws on PCG (rng_unif() in
// rng_dist.c), for hill_extrapolation()'s bootstrap and the count null models
// of null_models.c. Ported from NumPy 2.3.5: random_binomial(),
// random_binomial_btpe(), random_binomial_inversion() and
// random_multinomial() in numpy/random/src/distributions/distributions.c;
// random_hypergeometric(), hypergeometric_sample() and hypergeometric_hrua()
// in numpy/random/src/distributions/random_hypergeometric.c; and
// logfactorial() in numpy/random/src/distributions/logfactorial.c. Changes
// for ecodive: rng_unif() replaces next_double(), and rng_below() (in
// ecodive.h: a bounded draw without modulo bias) replaces random_interval(); the setup
// that NumPy caches between calls with the same n and p (binomial_t) is
// recomputed on each call, as each multinomial category has its own p; and
// a ratio that rounding pushes past 1 in rng_multinom() is clamped. Those
// files are covered by this license:
//
//   Copyright (c) 2005-2025, NumPy Developers.
//   All rights reserved.
//
//   Redistribution and use in source and binary forms, with or without
//   modification, are permitted provided that the following conditions are
//   met:
//
//       * Redistributions of source code must retain the above copyright
//          notice, this list of conditions and the following disclaimer.
//
//       * Redistributions in binary form must reproduce the above
//          copyright notice, this list of conditions and the following
//          disclaimer in the documentation and/or other materials provided
//          with the distribution.
//
//       * Neither the name of the NumPy Developers nor the names of any
//          contributors may be used to endorse or promote products derived
//          from this software without specific prior written permission.
//
//   THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
//   "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
//   LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
//   A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE COPYRIGHT
//   OWNER OR CONTRIBUTORS BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
//   SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT
//   LIMITED TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE,
//   DATA, OR PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY
//   THEORY OF LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT
//   (INCLUDING NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE
//   OF THIS SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
//
//   rng_binom      Binomial(n, p): inversion for n min(p, 1 - p) <= 30,
//                  else the BTPE algorithm of Kachitvichyanukul & Schmeiser
//                  (1988).
//   rng_multinom   Multinomial(n, p[0 .. d-1]) by conditional binomials:
//                  O(d) draws rather than O(n).
//   rng_hypergeom  Hypergeometric(good, bad, sample): the number of good
//                  items among `sample` drawn without replacement. Draws
//                  one by one for sample < 10 (or within 10 of the total),
//                  else Stadlober's ratio-of-uniforms algorithm HRUA.
//   rng_below64    A uniform integer in 0 .. bound - 1, for bound >= 2^32.
//
// Kachitvichyanukul, V., & Schmeiser, B. W. (1988). Binomial random variate
// generation. Communications of the ACM, 31, 216-222.
//
// Stadlober, E. (1990). The ratio of uniforms approach for generating
// discrete random variates. Journal of Computational and Applied
// Mathematics, 31, 181-189.

#include "ecodive.h"


// BTPE, for 0 < p <= 0.5 and n p > 30.
static int64_t binom_btpe (rng_t *rng, int64_t n, double p) {

  double r, q, fm, p1, xm, xl, xr, c, laml, lamr, p2, p3, p4;
  double a, u, v, s, F, rho, t, A, nrq, x1, x2, f1, f2, z, z2, w, w2, x;
  int64_t m, y, k, i;

  r    = (p < 1.0 - p) ? p : 1.0 - p;
  q    = 1.0 - r;
  fm   = n * r + r;
  m    = (int64_t) floor(fm);
  p1   = floor(2.195 * sqrt(n * r * q) - 4.6 * q) + 0.5;
  xm   = m + 0.5;
  xl   = xm - p1;
  xr   = xm + p1;
  c    = 0.134 + 20.5 / (15.3 + m);
  a    = (fm - xl) / (fm - xl * r);
  laml = a * (1.0 + a / 2.0);
  a    = (xr - fm) / (xr * q);
  lamr = a * (1.0 + a / 2.0);
  p2   = p1 * (1.0 + 2.0 * c);
  p3   = p2 + c / laml;
  p4   = p3 + c / lamr;

Step10:
  nrq = n * r * q;
  u = rng_unif(rng) * p4;
  v = rng_unif(rng);
  if (u > p1)
    goto Step20;
  y = (int64_t) floor(xm - p1 * v + u);
  goto Step60;

Step20:
  if (u > p2)
    goto Step30;
  x = xl + (u - p1) / c;
  v = v * c + 1.0 - fabs(m - x + 0.5) / p1;
  if (v > 1.0)
    goto Step10;
  y = (int64_t) floor(x);
  goto Step50;

Step30:
  if (u > p3)
    goto Step40;
  y = (int64_t) floor(xl + log(v) / laml);
  if ((y < 0) || (v == 0.0))
    goto Step10;
  v = v * (u - p2) * laml;
  goto Step50;

Step40:
  y = (int64_t) floor(xr - log(v) / lamr);
  if ((y > n) || (v == 0.0))
    goto Step10;
  v = v * (u - p3) * lamr;

Step50:
  k = (y > m) ? y - m : m - y;
  if ((k > 20) && (k < ((nrq) / 2.0 - 1)))
    goto Step52;

  s = r / q;
  a = s * (n + 1);
  F = 1.0;
  if (m < y) {
    for (i = m + 1; i <= y; i++) F *= (a / i - s);
  }
  else if (m > y) {
    for (i = y + 1; i <= m; i++) F /= (a / i - s);
  }
  if (v > F)
    goto Step10;
  goto Step60;

Step52:
  rho = (k / (nrq)) * ((k * (k / 3.0 + 0.625) + 0.16666666666666666) / nrq + 0.5);
  t   = -k * k / (2 * nrq);
  A   = log(v);
  if (A < (t - rho))
    goto Step60;
  if (A > (t + rho))
    goto Step10;

  x1 = y + 1;
  f1 = m + 1;
  z  = n + 1 - m;
  w  = n - y + 1;
  x2 = x1 * x1;
  f2 = f1 * f1;
  z2 = z * z;
  w2 = w * w;
  if (A > (xm * log(f1 / x1) + (n - m + 0.5) * log(z / w) +
           (y - m) * log(w * r / (x1 * q)) +
           (13680. - (462. - (132. - (99. - 140. / f2) / f2) / f2) / f2) / f1 / 166320. +
           (13680. - (462. - (132. - (99. - 140. / z2) / z2) / z2) / z2) / z  / 166320. +
           (13680. - (462. - (132. - (99. - 140. / x2) / x2) / x2) / x2) / x1 / 166320. +
           (13680. - (462. - (132. - (99. - 140. / w2) / w2) / w2) / w2) / w  / 166320.)) {
    goto Step10;
  }

Step60:
  if (p > 0.5) y = n - y;
  return y;
}


// Inversion, for 0 < p <= 0.5 and n p <= 30.
static int64_t binom_inversion (rng_t *rng, int64_t n, double p) {
  double  q     = 1.0 - p;
  double  qn    = exp(n * log(q));
  double  np    = n * p;
  double  b     = np + 10.0 * sqrt(np * q + 1);
  int64_t bound = (int64_t) ((double) n < b ? (double) n : b);
  int64_t X     = 0;
  double  px    = qn;
  double  U     = rng_unif(rng);
  while (U > px) {
    X++;
    if (X > bound) {  // # nocov start: past np + 10 sd, or past n by rounding; about 1e-20 per draw
      X  = 0;
      px = qn;
      U  = rng_unif(rng);
    }                 // # nocov end
    else {
      U -= px;
      px = ((n - X + 1) * p * px) / (X * q);
    }
  }
  return X;
}


int64_t rng_binom (rng_t *rng, int64_t n, double p) {
  if (n <= 0 || !(p > 0)) return 0;
  if (p >= 1) return n;
  if (p <= 0.5) {
    return (p * n <= 30.0) ? binom_inversion(rng, n, p) : binom_btpe(rng, n, p);
  }
  double q = 1.0 - p;
  return n - ((q * n <= 30.0) ? binom_inversion(rng, n, q) : binom_btpe(rng, n, q));
}


// n draws over the d categories with probabilities p (summing to 1), into
// out[0 .. d-1].
void rng_multinom (rng_t *rng, int64_t n, const double *p, int d, int64_t *out) {
  double  remaining_p = 1.0;
  int64_t dn = n;
  for (int j = 0; j < d; j++) out[j] = 0;
  for (int j = 0; j < d - 1; j++) {
    double pj = (remaining_p > 0) ? p[j] / remaining_p : 1.0;
    if (pj > 1) pj = 1;
    out[j] = rng_binom(rng, dn, pj);
    dn -= out[j];
    if (dn <= 0) break;
    remaining_p -= p[j];
  }
  if (dn > 0) out[d - 1] = dn;
}



//======================================================
// Hypergeometric draws (NumPy's random_hypergeometric()).
//======================================================

// A uniform integer in 0 .. bound - 1, for bound >= 2^32 (rng_below() in
// ecodive.h for smaller ones): 64 bits from two outputs, by rejection.
uint64_t rng_below64 (rng_t *rng, uint64_t bound) {  // # nocov start: 2^32 reads
  uint64_t threshold = (0u - bound) % bound;
  for (;;) {
    uint64_t r = ((uint64_t) pcg32_random_r(&rng->pcg) << 32) | pcg32_random_r(&rng->pcg);
    if (r >= threshold) return r % bound;
  }
}                                                    // # nocov end


// log(k!) for k = 0, 1, 2, ..., 125 (NumPy's logfact[]).
static const double logfact[] = {
  0,
  0,
  0.69314718055994529,
  1.791759469228055,
  3.1780538303479458,
  4.7874917427820458,
  6.5792512120101012,
  8.5251613610654147,
  10.604602902745251,
  12.801827480081469,
  15.104412573075516,
  17.502307845873887,
  19.987214495661885,
  22.552163853123425,
  25.19122118273868,
  27.89927138384089,
  30.671860106080672,
  33.505073450136891,
  36.395445208033053,
  39.339884187199495,
  42.335616460753485,
  45.380138898476908,
  48.471181351835227,
  51.606675567764377,
  54.784729398112319,
  58.003605222980518,
  61.261701761002001,
  64.557538627006338,
  67.88974313718154,
  71.257038967168015,
  74.658236348830158,
  78.092223553315307,
  81.557959456115043,
  85.054467017581516,
  88.580827542197682,
  92.136175603687093,
  95.719694542143202,
  99.330612454787428,
  102.96819861451381,
  106.63176026064346,
  110.32063971475739,
  114.03421178146171,
  117.77188139974507,
  121.53308151543864,
  125.3172711493569,
  129.12393363912722,
  132.95257503561632,
  136.80272263732635,
  140.67392364823425,
  144.5657439463449,
  148.47776695177302,
  152.40959258449735,
  156.3608363030788,
  160.3311282166309,
  164.32011226319517,
  168.32744544842765,
  172.35279713916279,
  176.39584840699735,
  180.45629141754378,
  184.53382886144948,
  188.6281734236716,
  192.7390472878449,
  196.86618167289001,
  201.00931639928152,
  205.1681994826412,
  209.34258675253685,
  213.53224149456327,
  217.73693411395422,
  221.95644181913033,
  226.1905483237276,
  230.43904356577696,
  234.70172344281826,
  238.97838956183432,
  243.26884900298271,
  247.57291409618688,
  251.89040220972319,
  256.22113555000954,
  260.56494097186322,
  264.92164979855278,
  269.29109765101981,
  273.67312428569369,
  278.06757344036612,
  282.4742926876304,
  286.89313329542699,
  291.32395009427029,
  295.76660135076065,
  300.22094864701415,
  304.68685676566872,
  309.1641935801469,
  313.65282994987905,
  318.1526396202093,
  322.66349912672615,
  327.1852877037752,
  331.71788719692847,
  336.26118197919845,
  340.81505887079902,
  345.37940706226686,
  349.95411804077025,
  354.53908551944079,
  359.1342053695754,
  363.73937555556347,
  368.35449607240474,
  372.97946888568902,
  377.61419787391867,
  382.25858877306001,
  386.91254912321756,
  391.57598821732961,
  396.24881705179155,
  400.93094827891576,
  405.6222961611449,
  410.32277652693733,
  415.03230672824964,
  419.75080559954472,
  424.47819341825709,
  429.21439186665157,
  433.95932399501481,
  438.71291418612117,
  443.47508812091894,
  448.24577274538461,
  453.02489623849613,
  457.81238798127816,
  462.60817852687489,
  467.4121995716082,
  472.22438392698058,
  477.04466549258564,
  481.87297922988796
};


static double logfactorial (int64_t k) {
  const double halfln2pi = 0.9189385332046728;
  if (k < (int64_t) (sizeof(logfact) / sizeof(logfact[0]))) return logfact[k];
  // The Stirling series, truncated at the 1/k^3 term.
  return (k + 0.5) * log((double) k) - k +
    (halfln2pi + (1.0 / k) * (1 / 12.0 - 1 / (360.0 * k * k)));
}


// Items drawn one at a time; sample <= total / 2 is assumed, the opposite
// case being drawn as its complement.
static int64_t hypergeom_sample (rng_t *rng, int64_t good, int64_t bad, int64_t sample) {

  int64_t total = good + bad;
  int64_t computed_sample = (sample > total / 2) ? total - sample : sample;
  int64_t remaining_total = total, remaining_good = good;

  while (computed_sample > 0 && remaining_good > 0 && remaining_total > remaining_good) {
    // A uniform integer in 0 .. remaining_total - 1.
    if ((int64_t) rng_below(rng, (uint64_t) remaining_total) < remaining_good)
      --remaining_good;
    --remaining_total;
    --computed_sample;
  }

  // Only good choices are left.
  if (remaining_total == remaining_good) remaining_good -= computed_sample;

  return (sample > total / 2) ? remaining_good : good - remaining_good;
}


// D1 = 2 sqrt(2/e), D2 = 3 - 2 sqrt(3/e)
#define HG_D1 1.7155277699214135
#define HG_D2 0.8989161620588988

// Stadlober's (1989) algorithm HRUA: ratio of uniforms. The names a, b,
// c, g, h, m, p, q, K, T, U and X follow his thesis.
static int64_t hypergeom_hrua (rng_t *rng, int64_t good, int64_t bad, int64_t sample) {

  int64_t popsize         = good + bad;
  int64_t computed_sample = sample < popsize - sample ? sample : popsize - sample;
  int64_t mingoodbad      = good < bad ? good : bad;
  int64_t maxgoodbad      = good < bad ? bad  : good;

  double p   = ((double) mingoodbad) / popsize;
  double q   = ((double) maxgoodbad) / popsize;
  double mu  = computed_sample * p;                     // the mean
  double a   = mu + 0.5;
  double var = ((double) (popsize - computed_sample) * computed_sample * p * q / (popsize - 1));
  double c   = sqrt(var + 0.5);
  double h   = HG_D1 * c + HG_D2;                       // 2 s_hat

  int64_t m = (int64_t) floor((double) (computed_sample + 1) * (mingoodbad + 1) / (popsize + 2));
  double  g = logfactorial(m) + logfactorial(mingoodbad - m) +
              logfactorial(computed_sample - m) + logfactorial(maxgoodbad - computed_sample + m);

  // The upper bound: the end of the support, or 16 sds above the mean.
  double b1 = (double) ((computed_sample < mingoodbad ? computed_sample : mingoodbad) + 1);
  double b2 = floor(a + 16 * c);
  double b  = b1 < b2 ? b1 : b2;

  int64_t K;
  for (;;) {
    double U = rng_unif(rng);
    double V = rng_unif(rng);
    double X = a + h * (V - 0.5) / U;

    if (X < 0.0 || X >= b) continue;                    // fast rejection

    K = (int64_t) floor(X);
    double gp = logfactorial(K) + logfactorial(mingoodbad - K) +
                logfactorial(computed_sample - K) + logfactorial(maxgoodbad - computed_sample + K);
    double T = g - gp;

    if (U * (4.0 - U) - 3.0 <= T) break;               // fast acceptance
    if (U * (U - T) >= 1) continue;                     // fast rejection
    if (2.0 * log(U) <= T) break;                       // acceptance
  }

  if (good > bad)               K = computed_sample - K;
  if (computed_sample < sample) K = good - K;
  return K;
}


// The number of good items among `sample` drawn without replacement from
// `good` good and `bad` bad ones (all >= 0, sample <= good + bad).
int64_t rng_hypergeom (rng_t *rng, int64_t good, int64_t bad, int64_t sample) {
  if (sample <= 0 || good <= 0) return 0;
  if (bad <= 0) return sample;
  if (sample >= 10 && sample <= good + bad - 10)
    return hypergeom_hrua(rng, good, bad, sample);
  return hypergeom_sample(rng, good, bad, sample);
}
