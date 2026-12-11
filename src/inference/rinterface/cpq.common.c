#include "../../include/rcore.h"
#include "cpq.common.h"

/* environment binding a batch of generated observations, enclosed by the one
 * the query was called from; returned PROTECTed, the caller must UNPROTECT. */
SEXP make_data_env(SEXP data, SEXP eval_env) {

int i = 0, nc = length(data);
SEXP env, names;

  PROTECT(env = R_NewEnv(eval_env, TRUE, nc));
  names = getAttrib(data, R_NamesSymbol);
  for (i = 0; i < nc; i++)
    defineVar(installChar(STRING_ELT(names, i)), VECTOR_ELT(data, i), env);

  return env;

}/*MAKE_DATA_ENV*/
