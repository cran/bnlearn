#include "../include/rcore.h"
#include "../include/globals.h"
#include "./hypergeometric.h"
#include "./hyperpoisson.h"

/* iteration cap for the inverse-CDF sampler, in case the terms do not
 * vanish. */
#define MAXITER_RHYPOIS 10000000

/* density of a hyper-Poisson random variable. */
double dhypois(double x, double intensity, double dispersion, bool give_log) {

double logf = 0;

  if (ISNAN(x) || ISNAN(intensity) || ISNAN(dispersion))
    return NA_REAL;

  /* counts are non-negative. */
  if (x < 0)
    return give_log ? R_NegInf : 0;

  logf = -log1F1(1, dispersion, intensity);

  if (x > 0)
    logf += x * log(intensity) -
              (lgammafn(dispersion + x) - lgammafn(dispersion));

  return give_log ? logf : exp(logf);

}/*DHYPOIS*/

/* mean and variance of a hyper-Poisson random variable, in closed form. */
void hypois_moments(double intensity, double dispersion, double *mu,
    double *var) {

double lf = 0, p0 = 0, q0 = 0, m = 0, v = 0;

  /* singular distribution with a spike at zero. */
  if (intensity < MACHINE_TOL) {

    *mu = 0;
    *var = 0;
    return;

  }/*THEN*/

  /* p0 and 1 - p0, the latter without cancellation when 1F1 is close to 1. */
  lf = log1F1(1, dispersion, intensity);
  p0 = exp(-lf);
  q0 = -expm1(-lf);
  m = intensity - (dispersion - 1) * q0;
  v = intensity - (dispersion - 1) * p0 * m;

  *mu = m;
  *var = (v > 0) ? v : 0;

}/*HYPOIS_MOMENTS*/

/* mean of a hyper-Poisson random variable, stable for large dispersions. */
double hypois_mean(double intensity, double dispersion) {

  return (intensity / dispersion) *
           exp(log1F1(2, dispersion + 1, intensity) -
               log1F1(1, dispersion, intensity));

}/*HYPOIS_MEAN*/

/* random sampling from a hyper-Poisson random variable. */
double rhypois(double intensity, double dispersion) {

int x = 0;
double log_u = 0, log_p = R_NegInf, log_pmf = 0, log_f11 = 0, log_eps = 0;
double log_lambda = 0;

  if (ISNAN(intensity) || ISNAN(dispersion))
    return NA_REAL;

  /* singular distribution with a spike at zero. */
  if (intensity < MACHINE_TOL)
    return 0;

  /* dispersion ~= 1: standard Poisson. */
  if (fabs(dispersion - 1) < MACHINE_TOL)
    return rpois(intensity);

  /* dispersion = 0: shifted Poisson, X - 1 ~ Poisson(intensity). */
  if (dispersion == 0)
    return rpois(intensity) + 1;

  /* the general case needs a uniform draw and the normalizing constant. */
  log_u = log(unif_rand());
  log_f11 = log1F1(1, dispersion, intensity);
  log_eps = log(DBL_EPSILON);
  log_lambda = log(intensity);

  /* walk through the log-CDF to find the quantile of the uniform variate,
   * starting from P(X = 0) = 1 / 1F1(1; dispersion; intensity). */
  log_pmf = -log_f11;

  while (log_p < log_u) {

    log_p = logspace_add(log_p, log_pmf);
    x++;

    /* stop once the current term no longer changes the cumulative probability,
     * or at the iteration cap. */
    if ((log_pmf - log_p < log_eps) || (x > MAXITER_RHYPOIS))
      break;

    /* P(X = x) / P(X = x - 1) = intensity / (dispersion + x - 1). */
    log_pmf += log_lambda - log(dispersion + x - 1);

  }/*WHILE*/

  return x - 1;

}/*RHYPOIS*/
