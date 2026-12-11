#ifndef REWEIGHTED_LEAST_SQUARES_HEADER
#define REWEIGHTED_LEAST_SQUARES_HEADER

/* GLM family for IRLS. */
typedef enum {
  GLM_NEGBIN = 0,        /* negative binomial (NB2 parameterization). */
  GLM_HYPERPOISSON = 1   /* hyper-Poisson. */
} glm_family_e;

/* scratch buffers for one IRLS fit, allocated once by the caller and reused
 * across calls. */
typedef struct {

  double *w;         /* working weights (length n). */
  double *z;         /* working responses (length n). */
  double *beta_new;  /* coefficients of the current WLS fit (length p). */
  double *Xs;        /* sqrt(w)-scaled design matrix for the QR (n x p). */
  double *zs;        /* sqrt(w)-scaled working responses, then means (n). */

} irls_scratch;

/* inverse link and linear predictor, with the predictor clamped. */
double irls_inv_logit(double eta);
double irls_linpred(const double *X, int n, int p, const double *coef, int i);

/* weighted logistic regression (binomial family, logit link). */
int c_irls_logistic(const double *X, int n, int p, const double *y,
    const double *prior_w, double *beta, int max_iter, double tol,
    irls_scratch *ws);

/* weighted hyper-Poisson or negative binomial regression (log link). */
int c_irls_count(glm_family_e family, const double *X, int n, int p,
    const double *y, const double *prior_w, double *beta, double *dispersion,
    int max_iter, double tol, irls_scratch *ws);

#endif
