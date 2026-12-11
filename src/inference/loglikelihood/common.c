#include "../../include/rcore.h"
#include "../../core/data.table.h"
#include "../../fitted/fitted.h"
#include "loglikelihood.h"

/* are the data incomplete for any of the local distributions of interest? */
bool check_locally_incomplete_data(fitted_bn bn, meta m, bool debugging) {

  for (int i = 0; i < m.ncols; i++) {

    if (!m.flag[i].fixed)
      continue;

    /* the node itself and all its parents must be complete. */
    bool incomplete = !m.flag[i].complete;

    for (int j = 0; (j < bn.ldists[i].nparents) && !incomplete; j++)
      incomplete = !m.flag[bn.ldists[i].parents[j]].complete;

    if (incomplete) {

      if (debugging)
        Rprintf("* incomplete data for node %s, the log-likelihood is NA.\n",
          bn.labels[i]);

      return TRUE;

    }/*THEN*/

  }/*FOR*/

  return FALSE;

}/*CHECK_LOCALLY_INCOMPLETE_DATA*/
