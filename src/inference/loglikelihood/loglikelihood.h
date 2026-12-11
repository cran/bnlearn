#ifndef LOGLIKELIHOOD_FUNCTIONS_HEADER
#define LOGLIKELIHOOD_FUNCTIONS_HEADER

/* from common.c */
bool check_locally_incomplete_data(fitted_bn bn, meta m, bool debugging);

/* from discrete.c */
void bysample_discrete_loglikelihood(fitted_bn bn, tabular dt, double *loglik,
    bool debugging);
double data_discrete_loglikelihood(fitted_bn bn, tabular dt, bool propagate,
    bool debugging);

/* from gaussian.c */
void bysample_gaussian_loglikelihood(fitted_bn bn, tabular dt, double *loglik,
    bool robust, bool debugging);
double data_gaussian_loglikelihood(fitted_bn bn, tabular dt, double *scratch,
    bool propagate, bool debugging);

/* from conditional.gaussian.c */
void bysample_clgaussian_loglikelihood(fitted_bn bn, tabular dt,
    double *loglik, bool robust, bool debugging);
double data_clgaussian_loglikelihood(fitted_bn bn, tabular dt, double *scratch,
    bool propagate, bool debugging);

/* from zero.inflated.c */
void bysample_zeroinflated_loglikelihood(fitted_bn bn, tabular dt,
    double *loglik, bool robust, bool debugging);
double data_zeroinflated_loglikelihood(fitted_bn bn, tabular dt,
    double *scratch, bool propagate, bool debugging);

#endif
