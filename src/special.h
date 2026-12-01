// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Special functions without state, so that threads may call them (R's
// own are not documented as thread-safe). Moved from dmm.c; used by
// dmm.c, nb_glm.c and ebayes.c.

#ifndef ECODIVE_SPECIAL_H
#define ECODIVE_SPECIAL_H

#include <math.h>

//======================================================
// digamma and trigamma for x > 0: the recurrences
// psi(x) = psi(x + 1) - 1/x and psi1(x) = psi1(x + 1) +
// 1/x^2 up to x >= 10, then the asymptotic series
// (Abramowitz & Stegun 6.3.18 and 6.4.12), to about
// 1e-16 relative. No state, so threads may call them.
//======================================================

static inline double sp_digamma (double x) {
  double r = 0;
  while (x < 10) { r -= 1 / x; x += 1; }
  double f = 1 / (x * x);
  double t = f * (-1.0 / 12 + f * (1.0 / 120 + f * (-1.0 / 252 + f * (1.0 / 240 +
             f * (-1.0 / 132 + f * (691.0 / 32760 + f * (-1.0 / 12)))))));
  return r + log(x) - 0.5 / x + t;
}

static inline double sp_trigamma (double x) {
  double r = 0;
  while (x < 10) { r += 1 / (x * x); x += 1; }
  double f = 1 / (x * x);
  double t = f * (1.0 / 6 + f * (-1.0 / 30 + f * (1.0 / 42 + f * (-1.0 / 30 +
             f * (5.0 / 66 + f * (-691.0 / 2730 + f * (7.0 / 6)))))));
  return r + (1 + t) / x + 0.5 * f;
}


// The tetragamma function psi''(x) for x > 0: psi''(x) = psi''(x + 1) -
// 2/x^3 up to x >= 10, then the derivative of trigamma's series. Used by
// ebayes.c's inverse trigamma (Newton's method).
static inline double sp_tetragamma (double x) {
  double r = 0;
  while (x < 10) { r -= 2 / (x * x * x); x += 1; }
  double f = 1 / (x * x);
  double t = f * (-0.5 + f * (1.0 / 6 + f * (-1.0 / 6 + f * (3.0 / 10 +
             f * (-5.0 / 6 + f * (691.0 / 210 + f * (-35.0 / 2)))))));
  return r - f - f / x + f * t;
}


// lgamma(x) for x > 0: the recurrence lgamma(x) = lgamma(x + n) -
// log(x (x + 1) ... (x + n - 1)) up to x >= 10, then Stirling's series
// (Abramowitz & Stegun 6.1.41), to about 1e-15 absolute. No state.
static inline double sp_lgamma (double x) {
  double p = 1;
  while (x < 10) { p *= x; x += 1; }
  double f = 1 / (x * x);
  double t = (1.0 / 12 + f * (-1.0 / 360 + f * (1.0 / 1260 + f * (-1.0 / 1680 +
             f * (1.0 / 1188 + f * (-691.0 / 360360 + f * (1.0 / 156))))))) / x;
  return (x - 0.5) * log(x) - x + 0.91893853320467274178 + t - log(p);
}

#endif
