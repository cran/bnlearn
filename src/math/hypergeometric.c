#include "../include/rcore.h"
#include "./hypergeometric.h"

/* convergence tolerance and maximum number of terms of the 1F1 series. */
#define TOL_1F1 1e-8
#define MAXITER_1F1 10000

/* below this z, sum the 1F1 series in linear space instead of log space. */
#define LIN_1F1_MAX 700.0

/* above this z (if z >> b), use the large-argument asymptotic of 1F1. */
#define ASYMP_1F1_MIN 50.0
#define ASYMP_1F1_K   8.0

/* large-argument asymptotic of log 1F1(a; b; z), exact for a = 1 and a = 2 up
 * to an exponentially small term when z >> b. */
static double log1F1_asymptotic(double a, double b, double z) {

  return lgammafn(b) - lgammafn(a) + z + (a - b) * log(z) +
           log1p((b - a) * (1 - a) / z);

}/*LOG1F1_ASYMPTOTIC*/

/* large-argument asymptotic of d/db log 1F1(1; b; z). */
static double dlog1F1_db_asymptotic(double b, double z) {

  return digamma(b) - log(z);

}/*DLOG1F1_DB_ASYMPTOTIC*/

/* confluent hypergeometric function 1F1(a; b; z), on the log scale. */
double log1F1(double a, double b, double z) {

double a0 = a, b0 = b;
long double fac = 0, temp = 0, series = 0;

  /* 1F1 diverges as z -> +Inf. */
  if (z == R_PosInf)
    return R_PosInf;

  /* large z with z >> b: use the O(1) large-argument asymptotic directly. */
  if (z > ASYMP_1F1_MIN && z > ASYMP_1F1_K * b)
    return log1F1_asymptotic(a0, b0, z);

  /* moderate z: exact linear-space running-product summation. */
  if (z >= 0 && z < LIN_1F1_MAX) {

    long double t = 1, sum = 1;

    for (int n = 1; n < MAXITER_1F1 + 1; n++) {

      t *= (long double)(a + n - 1) * z / ((long double)(b + n - 1) * n);
      sum += t;

      if (t <= sum * TOL_1F1)
        return (double) logl(sum);

    }/*FOR*/

  }/*THEN*/

  /* large z: log-space series with a large-argument asymptotic fallback. */
  for (int n = 1; n < MAXITER_1F1 + 1; n++) {

    fac += log(a) - log(b) + log(z) - log(n);
    series = logspace_add(temp, fac);

    /* temp is already on the log scale, compare it with TOL_1F1 directly. */
    if (!R_FINITE(series) || (fabsl(series - temp) < TOL_1F1))
      return series;

    temp = series;
    a++;
    b++;

  }/*FOR*/

  /* for large z the series peaks around n = z and does not converge: fall back
   * to the large-argument asymptotic. */
  return log1F1_asymptotic(a0, b0, z);

}/*LOG1F1*/

/* d/db of log 1F1(1; b; z), in log space to avoid overflows. */
double dlog1F1_db(double b, double z) {

double b0 = b, logz = log(z);
long double psi = 0, logt = 0, logden = 0, lognum = R_NegInf, newden = 0;

  /* large z with z >> b: use the O(1) large-argument asymptotic directly. */
  if (z > ASYMP_1F1_MIN && z > ASYMP_1F1_K * b)
    return dlog1F1_db_asymptotic(b0, z);

  /* moderate z: exact linear-space running-product summation. */
  if (z >= 0 && z < LIN_1F1_MAX) {

    long double t = 1, den = 1, num = 0, ps = 0;

    for (int n = 1; n < MAXITER_1F1 + 1; n++) {

      ps += 1 / (long double)(b + n - 1);
      t *= z / (long double)(b + n - 1);
      num += ps * t;
      den += t;

      if (t <= den * TOL_1F1)
        return -(double)(num / den);

    }/*FOR*/

  }/*THEN*/

  /* large z: log-space series with a digamma asymptotic fallback. */
  for (int n = 1; n < MAXITER_1F1 + 1; n++) {

    /* advance log(t_n) = log(z^n / (b)_n) and psi_n = sum_{k < n} 1 / (b + k);
     * d/db log 1F1 = -sum_{n >= 1} psi_n t_n / sum_{n >= 0} t_n. */
    logt += logz - log(b);
    psi += 1 / b;

    lognum = logspace_add(lognum, log(psi) + logt);
    newden = logspace_add(logden, logt);

    if (!R_FINITE(newden) || (fabsl(newden - logden) < TOL_1F1))
      return -exp(lognum - newden);

    logden = newden;
    b++;

  }/*FOR*/

  /* no convergence for large z: fall back to the large-argument asymptotic. */
  return dlog1F1_db_asymptotic(b0, z);

}/*DLOG1F1_DB*/
