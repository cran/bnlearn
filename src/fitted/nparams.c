#include "../include/rcore.h"
#include "fitted.h"

/* number of parameters of the local distribution of a fitted node. */
double nparams_fitted_node(ldist ld, fitted_node_e type) {

int nrows = 0, nconfigs = 0;
double node_params = 0;

  switch(type) {

    /* ... if it's a discrete node: */
    case DNODE:
    case ONODE:

      nrows = ld.d.dims[0];
      nconfigs = ld.d.nconfigs;

      /* the number of rows minus one, for each parent configuration. */
      node_params = nrows * nconfigs - nconfigs;

      break;

    /* ... if it's a Gaussian node: */
    case GNODE:

      /* one coefficient for each parent, plus intercept and standard error. */
      node_params = ld.nparents + 2;

      break;

    /* ... if it's a conditional Gaussian node: */
    case CGNODE:

      nconfigs = ld.cg.nconfigs;
      nrows = ld.cg.ncoefs;

      /* continuous parents plus two, for each discrete configuration. */
      node_params = nconfigs * (nrows + 1);

      break;

    /* ... if it's a zero-inflated hyper-Poisson or negative binomial node: */
    case ZIHPNODE:
    case ZINBNODE:

      /* zero-inflation and position coefficients, plus scale/shape. */
      node_params = 2 * ld.nparents + 3;

      break;

    case ENOFIT:
    default:
      break;

  }/*SWITCH*/

  return node_params;

}/*NPARAMS_FITTED_NODE*/

