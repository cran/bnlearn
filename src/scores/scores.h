#ifndef NETWORK_SCORES_HEADER
#define NETWORK_SCORES_HEADER

#include "../core/contingency.tables.h"
#include "../core/data.table.h"
#include "../math/reweighted.least.squares.h"
#include "../math/sparse.amat.h"

/* enum for scores, to be matched from the label string passed down from R. */
typedef enum {
  ENOSCORE       =   0, /* error code, no such score. */

  /* scores for discrete data. */
  LOGLIK         =   1, /* log-likelihood. */
  PRED_LOGLIK    =   2, /* predictive log-likelihood. */
  AIC            =   3, /* AIC. */
  BIC            =   4, /* BIC. */
  EBIC           =   5, /* extended BIC. */
  BDE            =   6, /* Bayesian Dirichlet equivalent score. */
  BDS            =   7, /* Bayesian Dirichlet sparse score. */
  BDJ            =   8, /* Bayesian Dirichlet with Jeffreys' prior. */
  K2             =   9, /* K2 score. */
  MBDE           =  10, /* Bayesian Dirichlet equivalent for interventions. */
  FNML           =  11, /* Factorized Normalized Maximum Likelihood. */
  QNML           =  12, /* Quotient Normalized Maximum Likelihood. */
  NAL            =  13, /* node-average likelihood. */
  PNAL           =  14, /* penalized node-average likelihood. */

  /* scores for Gaussian data. */
  LOGLIK_G       = 100, /* log-likelihood. */
  PRED_LOGLIK_G  = 101, /* predictive log-likelihood. */
  AIC_G          = 102, /* AIC. */
  BIC_G          = 103, /* BIC. */
  EBIC_G         = 104, /* extended BIC. */
  BGE            = 105, /* Bayesian Gaussian equivalent score. */
  NAL_G          = 106, /* node-average likelihood. */
  PNAL_G         = 107, /* penalized node-average likelihood. */

  /* scores for zero-inflated count data. */
  LOGLIK_ZIHP    = 108, /* hyper-Poisson log-likelihood. */
  LOGLIK_ZINB    = 109, /* negative binomial log-likelihood. */
  AIC_ZIHP       = 110, /* hyper-Poisson AIC. */
  BIC_ZIHP       = 111, /* hyper-Poisson BIC. */
  AIC_ZINB       = 112, /* negative binomial AIC. */
  BIC_ZINB       = 113, /* negative binomial BIC. */
  NAL_ZIHP       = 114, /* hyper-Poisson node-average likelihood. */
  PNAL_ZIHP      = 115, /* hyper-Poisson penalized node-average likelihood. */
  NAL_ZINB       = 116, /* negative binomial node-average likelihood. */
  PNAL_ZINB      = 117, /* negative binomial penalized NAL. */

  /* scores for conditional Gaussian data. */
  LOGLIK_CG      = 200, /* log-likelihood. */
  PRED_LOGLIK_CG = 201, /* predictive log-likelihood. */
  AIC_CG         = 202, /* AIC. */
  BIC_CG         = 203, /* BIC. */
  EBIC_CG        = 204, /* extended BIC. */
  NAL_CG         = 205, /* node-average likelihood. */
  PNAL_CG        = 206, /* penalized node-average likelihood. */

  CUSTOM         = 300  /* user-provided score function. */
} score_e;

score_e score_to_enum(const char *label);

/* enum for the graph priors. */
typedef enum {
  ENOPRIOR  =  0, /* error code, no such graph prior. */
  UNIFORM   =  1, /* uniform prior. */
  VSP       =  2, /* variable selection prior. */
  CS        =  3, /* Castelo & Siebes prior. */
  MU        =  4  /* marginal uniform prior. */
} gprior_e;

gprior_e gprior_to_enum(const char *label);

/* from score.delta.c */
SEXP score_delta(SEXP arc, SEXP network, SEXP data, SEXP score,
    SEXP reference_score, SEXP op, SEXP extra, SEXP decomposable);
double score_delta_cs_core(SEXP arc, int tail_node, int head_node,
    sparse_amat base, SEXP data, SEXP score, SEXP reference_score,
    const char *op, SEXP extra, double *new);
double robust_score_difference(double old1, double old2, double new1,
    double new2);

/* from graph.priors.c */
double graph_prior_prob(SEXP prior, SEXP target, SEXP beta,
    sparse_amat parents_sam, bool debugging);

/* from per.node.score.c */
SEXP per_node_score(SEXP network, SEXP data, SEXP score, SEXP targets,
    SEXP extra_args, SEXP debug);
void c_per_node_score(sparse_amat sam, SEXP data, SEXP score,
    SEXP targets, SEXP extra_args, bool debugging, double *res);

/* from discrete.loglikelihood.c */
double dlik(counts1d marginal);
double cdlik(counts2d joint);
double loglik_dnode_root(int *x, int llx, int nobs, double *nparams);
double loglik_dnode_parents(int *x, int llx, int *y, int lly, int nobs,
    double *nparams);
double loglik_dnode(SEXP target, sparse_amat sam, tabular dt, double *nparams,
    int *nparents, bool debugging);

/* from discrete.predictive.loglikelihood.c */
double pdnode(int *x, int llx, int nobs, int *new_x, int new_nobs);
double cpdnode(int *x, int llx, int *y, int lly, int nobs, int *x2, int *y2,
    int new_nobs);
double predictive_loglik_dnode(SEXP target, sparse_amat sam, tabular dt,
    tabular newdt, bool debugging);

/* from gaussian.loglikelihood.c */
double glik(double *xx, int num, double *nparams);
double cglik(double *xx, int nrow, double **dd, int ncol, double *nparams);
double loglik_gnode(SEXP target, sparse_amat sam, tabular dt, double *nparams,
    int *nparents, bool debugging);

/* from gaussian.predictive.loglikelihood.c */
double pgnode(double *x, int nobs, double *new_x, int new_nobs);
double cpgnode(double *x, int nobs, double *new_x, int new_nobs, double **dd,
    double **dd2, int ncol);
double predictive_loglik_gnode(SEXP target, sparse_amat sam, tabular dt,
    tabular newdt, bool debugging);

/* from cg.loglikelihood.c */
double c_fast_ccgloglik(double *xx, double **gp, int ngp, int nobs,
    int *config, int nconfig);
double loglik_cgnode(SEXP target, sparse_amat sam, tabular dt, double *nparams,
    int *np, bool debugging);

/* from cg.predictive.loglikelihood.c */
double predictive_loglik_cgnode(SEXP target, sparse_amat sam, tabular dt,
    tabular newdt, bool debugging);

/* from dirichlet.posterior.c */
double dirichlet_node(SEXP target, sparse_amat sam, tabular dt, SEXP iss,
    bool per_cell, SEXP prior, SEXP beta, SEXP experimental, bool sparse,
    bool debugging);

/* from wishart.posterior.c */
double wishart_node(SEXP target, sparse_amat sam, tabular dt, SEXP iss,
    SEXP nu, SEXP iss_w, SEXP prior, SEXP beta, bool debugging);

/* from custom.score.c */
double custom_score_function(SEXP target, sparse_amat sam, SEXP data,
    SEXP custom_fn, SEXP custom_args, bool debugging);

/* from normalized.maximum.likelihood.c */
double fnml_node(SEXP target, sparse_amat sam, tabular dt, bool debugging);
double qnml_node(SEXP target, sparse_amat sam, tabular dt, bool debugging);

/* from discrete.nal.c */
double nal_dnode_root(int *x, int llx, int nobs, double k);
double nal_dnode_parents(int *x, int llx, int *y, int lly, int nobs,
    double k);
double nal_dnode(SEXP target, sparse_amat sam, tabular dt, double k,
    bool debugging);

/* from gaussian.nal.c */
double glik_incomplete(double *x, int nobs, double k);
double cglik_incomplete(double *x, int nobs, double **dd, int ncol, double k);
double nal_gnode(SEXP target, sparse_amat sam, tabular dt, double k,
    bool debugging);

/* from cg.nal.c */
double nal_cgnode(SEXP target, sparse_amat sam, tabular dt, double k,
    bool debugging);

/* from zero.inflated.em.c */
double em_irls_node(SEXP target, sparse_amat sam, tabular dt,
    double *estimates, double *nparams, bool pnal, double k, bool debugging,
    int em_max_iter, double em_tol, bool one_step, glm_family_e family);

/* from nml.regret.c and nml.regret.table.c */
#define MAX_REGRET_TABLE_N 1000
#define MAX_REGRET_TABLE_K 100
extern double *regret_table;

double nml_regret(double n, double k);
double *get_regret_table(int N, int K);

/* from zero.inflated.coefs.c */
void zihp_coefs_to_params(double *zinf_prob, double *zinf_coefs,
    double *intensity, double *inten_coefs, tabular data);
void zinb_coefs_to_params(double *zinf_prob, double *zinf_coefs,
    double *succ_prob, double *succ_coefs, tabular data);

#endif
