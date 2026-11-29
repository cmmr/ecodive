// Copyright (c) 2026 ecodive authors
// Licensed under the MIT License: https://opensource.org/license/mit
//
// Cumulative-sum scaling (src/norm_css.c, a port of metagenomeSeq's
// cumNormStatFast(), cumNormStat() and calcNormFactors(); Artistic-2.0,
// see that file).

#ifndef ECODIVE_NORM_CSS_H
#define ECODIVE_NORM_CSS_H

#define CSS_FAST 0   // cumNormStatFast(): size_factors(norm = 'css')
#define CSS_STAT 1   // cumNormStat(qFlag = TRUE): MaAsLin 2's CSS

#define CSS_ERR_EMPTY  1
#define CSS_ERR_ONE    2
#define CSS_ERR_FACTOR 3

int    css_factors(int n, int n_features, const int *beg, const int *end,
                   const double *val, int variant, int n_threads,
                   double *p, double *norm_factors, int *bad);
double css_quantile7(const double *s, int m, double p);
double css_median(double *v, int n);

#endif
