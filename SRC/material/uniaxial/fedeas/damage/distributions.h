/* Provided under the Zero-Clause BSD (0BSD) License
 * Copyright (C) 2021 Claudio Perez
 */
#ifndef FEDEAS_DAMAGE_DISTRIBUTIONS_H
#define FEDEAS_DAMAGE_DISTRIBUTIONS_H

#ifdef __cplusplus
extern "C" {
#endif

double wblpdf(double x, double a, double b);
double wblcdf(double x, double a, double b);

double lognpdf(double x, double mean, double stddev);
double logncdf(double x, double mean, double stddev);

double betapdf(double x, double a, double b);
double betacdf(double x, double a, double b);

#ifdef __cplusplus
}
#endif

#endif // FEDEAS_DAMAGE_DISTRIBUTIONS_H
