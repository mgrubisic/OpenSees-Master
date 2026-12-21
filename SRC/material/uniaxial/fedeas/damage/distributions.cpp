/* Provided under the Zero-Clause BSD (0BSD) License
 * Copyright (C) 2021 by Claudio Perez
 */
#ifndef _USE_MATH_DEFINES
#define _USE_MATH_DEFINES
#endif
#include <cmath>
#include "distributions.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_SQRT1_2
#define M_SQRT1_2 0.70710678118654752440
#endif

#define STOP 1.0e-8
#define TINY 1.0e-30

static inline double beta_fn(double a, double b) {
  return std::tgamma(a) * std::tgamma(b) / std::tgamma(a + b);
}

static double incbeta(double x, double a, double b) {
  if (x <= 0.0)
    return 0.0;
  if (x >= 1.0)
    return 1.0;

  if (x > (a + 1.0) / (a + b + 2.0)) {
    return (1.0 - incbeta(1.0 - x, b, a));
  }

  const double lbeta_ab = std::lgamma(a) + std::lgamma(b) - std::lgamma(a + b);
  const double front = std::exp(std::log(x) * a + std::log(1.0 - x) * b - lbeta_ab) / a;

  double f = 1.0, c = 1.0, d = 0.0;
  for (int i = 0; i <= 200; ++i) {
    int m = i / 2;
    double numerator;
    if (i == 0) {
      numerator = 1.0;
    } else if (i % 2 == 0) {
      numerator = (m * (b - m) * x) /
                  ((a + 2.0 * m - 1.0) * (a + 2.0 * m));
    } else {
      numerator = -((a + m) * (a + b + m) * x) /
                  ((a + 2.0 * m) * (a + 2.0 * m + 1.0));
    }

    d = 1.0 + numerator * d;
    if (std::fabs(d) < TINY)
      d = TINY;
    d = 1.0 / d;

    c = 1.0 + numerator / c;
    if (std::fabs(c) < TINY)
      c = TINY;

    const double cd = c * d;
    f *= cd;

    if (std::fabs(1.0 - cd) < STOP) {
      return front * (f - 1.0);
    }
  }
  return front * (f - 1.0);
}

extern "C" {

double betapdf(double x, double a, double b) {
  if ((x > 0.0) && (x < 1.0) && (a > 0.0) && (b > 0.0))
    return std::pow(x, a - 1.0) * std::pow(1.0 - x, b - 1.0) / beta_fn(a, b);
  if ((x == 0.0 && a == 1.0) || (x == 1.0 && b == 1.0))
    return 1.0 / beta_fn(a, b);
  return 0.0;
}

double betacdf(double x, double a, double b) {
  if (x <= 0.0)
    return 0.0;
  if (x >= 1.0)
    return 1.0;
  double ans = incbeta(x, a, b);
  return ans > 1.0 ? 1.0 : (ans < 0.0 ? 0.0 : ans);
}

static inline double std_normpdf(double x) {
  return std::exp(-0.5 * x * x) / std::sqrt(2.0 * M_PI);
}

static inline double std_normcdf(double x) {
  return 0.5 * std::erfc(-x * M_SQRT1_2);
}

double lognpdf(double x, double mean, double stddev) {
  if (x <= 0.0 || stddev <= 0.0)
    return 0.0;
  const double z = (std::log(x) - mean) / stddev;
  return std_normpdf(z) / (x * stddev);
}

double logncdf(double x, double mean, double stddev) {
  if (x <= 0.0 || stddev <= 0.0)
    return 0.0;
  return std_normcdf((std::log(x) - mean) / stddev);
}

double wblpdf(double x, double scale, double shape) {
  if ((x > 0.0) && (shape > 0.0) && (scale > 0.0))
    return (shape / scale) * std::pow(x / scale, shape - 1.0) *
           std::exp(-std::pow(x / scale, shape));
  return 0.0;
}

double wblcdf(double x, double a, double b) {
  if ((x > 0.0) && (a > 0.0) && (b > 0.0))
    return -std::expm1(-std::pow(x / a, b));
  return 0.0;
}

} // extern "C"
