#ifndef PARAMETER_LEARNING_HEADER
#define PARAMETER_LEARNING_HEADER

/* enum for the parameter estimators. */
typedef enum {
  ENOEST      =  0, /* error code, no such estimator. */

  /* estimators for discrete data. */
  MLE         =  1, /* maximum likelihood. */
  BAYES       =  2, /* Bayesian (posterior) Dirichlet. */
  HDIR        =  3, /* hierarchical Dirichlet. */
  HARD_EM     =  4, /* hard expectation-maximization. */

  /* estimators for Gaussian data. */
  MLE_G       =  5, /* maximum likelihood. */
  HARD_EM_G   =  6, /* hard expectation-maximization. */

  /* estimators for conditional Gaussian (mixed) data. */
  MLE_CG      =  7, /* maximum likelihood. */
  HARD_EM_CG  =  8, /* hard expectation-maximization. */

  /* estimators for zero-inflated count data. */
  MLE_ZIHP    =  9, /* zero-inflated hyper-Poisson. */
  MLE_ZINB    = 10  /* zero-inflated negative binomial. */
} estimator_e;

estimator_e estimator_to_enum(const char *label);

/* matrix with elements stored in column-major order. */
typedef struct {

  int nrows;  /* first dimension. */
  int ncols;  /* second dimension. */
  int *el;    /* matrix elements, in column-major order. */

} cmcmap;

/* error bit-field for the hierarchical Dirichlet parameter estimation, which
 * flags possible convergence failures. */
typedef struct {

  unsigned char outer_em_convergence_fail  : 1;  /* EM outer loop. */
  unsigned char kappa_tau_convergence_fail : 1;  /* kappa, tau Newton step. */
  unsigned char tau_convergence_fail       : 1;  /* tau Newton step. */
  unsigned char tau_is_zero                : 1;  /* tau hit zero, restart. */
  unsigned char kappa_convergence_fail     : 1;  /* kappa Newton step. */
  unsigned char padding                    : 3;  /* pad to 1 byte. */

} hdstatus;

void c_classic_discrete_parameters(int *counts, double *cpt, int nrows,
    int ncols, double alpha, bool replace);
hdstatus c_hierarchical_dirichlet_parameters(cmcmap counts, double alpha0,
    double s, bool debugging, double *nu);

#endif

