#include "../include/rcore.h"
#include "../include/globals.h"
#include "./xnegbin.h"

/* density of a negative binomial with a real-valued failures. */
double dxnegbin(double x, double p, double fails, bool give_log) {

double logf = 0;

  if (ISNAN(x) || ISNAN(p) || ISNAN(fails))
    return NA_REAL;

  /* counts are non-negative. */
  if (x < 0)
    return give_log ? R_NegInf : 0;

  logf = fails * log1p(-p);

  if (x > 0)
    logf += lgammafn(fails + x) - lgammafn(fails) - lgammafn(x + 1) +
              x * log(p);

  return give_log ? logf : exp(logf);

}/*DXNEGBIN*/

/* mean of a negative binomial. */
double negbin_mean(double p, double fails) {

  return fails * p / (1 - p);

}/*NEGBIN_MEAN*/

/* random sampling from a negative binomial with real-valued failures. */
double rxnegbin(double p, double fails) {

  if (ISNAN(p) || ISNAN(fails))
    return NA_REAL;
  if (fails < MACHINE_TOL)
    return 0;
  if (p < MACHINE_TOL)
    return 0;
  if (p > 1 - MACHINE_TOL)
    return R_PosInf;

  /* use the gamma-Poisson mixture representation, as rnbinom() does. */
  return rpois(rgamma(fails, p / (1 - p)));

}/*RXNEGBIN*/
