#include "include/rcore.h"
#include "include/register.h"
#include "core/allocations.h"
#include <R_ext/Rdynload.h>

SEXP BN_ModelstringSymbol;
SEXP BN_NodesSymbol;
SEXP BN_ProbSymbol;
SEXP BN_MethodSymbol;
SEXP BN_WeightsSymbol;
SEXP BN_DsepsetSymbol;
SEXP BN_MetaDataSymbol;
SEXP BN_NobsSymbol;
SEXP BN_DfSymbol;
SEXP BN_CutpointsSymbol;
SEXP BN_MassesSymbol;
SEXP BN_LogscaleSymbol;
SEXP TRUESEXP, FALSESEXP;

double *regret_table;

/* set up the cached symbols and constants when the package is loaded. */
SEXP onLoad(void) {

  BN_ModelstringSymbol = install("modelstring");
  BN_NodesSymbol = install("nodes");
  BN_ProbSymbol = install("prob");
  BN_MethodSymbol = install("method");
  BN_WeightsSymbol = install("weights");
  BN_DsepsetSymbol = install("dsep.set");
  BN_MetaDataSymbol = install("metadata");
  BN_NobsSymbol = install("nobs");
  BN_DfSymbol = install("df");
  BN_CutpointsSymbol = install("cutpoints");
  BN_MassesSymbol = install("masses");
  BN_LogscaleSymbol = install("logscale");
  TRUESEXP = ScalarLogical(TRUE);
  R_PreserveObject(TRUESEXP);
  FALSESEXP = ScalarLogical(FALSE);
  R_PreserveObject(FALSESEXP);

  return R_NilValue;

}/*ONLOAD*/

/* release the cached constants when the package is unloaded. */
SEXP onUnload(void) {

  R_ReleaseObject(TRUESEXP);
  R_ReleaseObject(FALSESEXP);

  return R_NilValue;

}/*ONUNLOAD*/

#define CALL_ENTRY(fun, args) \
  {"call_"#fun,                (DL_FUNC) &fun,                 args}

static const R_CallMethodDef CallEntries[] = {
  CALL_ENTRY(alist2arcs, 2),
  CALL_ENTRY(all_equal_bn, 2),
  CALL_ENTRY(allsubs_test, 11),
  CALL_ENTRY(alpha_star, 3),
  CALL_ENTRY(amat2arcs, 2),
  CALL_ENTRY(aracne, 5),
  CALL_ENTRY(arcs_has_path, 5),
  CALL_ENTRY(arcs_rbind, 3),
  CALL_ENTRY(arcs2alist, 5),
  CALL_ENTRY(arcs2amat, 2),
  CALL_ENTRY(bootstrap_arc_coefficients, 2),
  CALL_ENTRY(bootstrap_reduce, 1),
  CALL_ENTRY(bootstrap_strength_counters, 4),
  CALL_ENTRY(cache_partial_structure, 4),
  CALL_ENTRY(cache_structure, 3),
  CALL_ENTRY(castelo_completion, 3),
  CALL_ENTRY(cgsd, 3),
  CALL_ENTRY(check_covariance, 1),
  CALL_ENTRY(chow_liu, 7),
  CALL_ENTRY(classic_discrete_parameters, 5),
  CALL_ENTRY(colliders, 5),
  CALL_ENTRY(completely_directed, 2),
  CALL_ENTRY(configurations, 3),
  CALL_ENTRY(connected_components, 2),
  CALL_ENTRY(count_observed_values, 1),
  CALL_ENTRY(cpdag, 9),
  CALL_ENTRY(dag2ug, 3),
  CALL_ENTRY(data_frame_finite, 1),
  CALL_ENTRY(data_type, 1),
  CALL_ENTRY(dedup, 3),
  CALL_ENTRY(empty_graph, 2),
  CALL_ENTRY(fit2arcs, 1),
  CALL_ENTRY(fitted_mb, 2),
  CALL_ENTRY(fitted_vs_data, 3),
  CALL_ENTRY(gaussian_ols_parameters, 5),
  CALL_ENTRY(get_test_counter, 0),
  CALL_ENTRY(has_pdag_path, 8),
  CALL_ENTRY(hc_to_be_added, 6),
  CALL_ENTRY(hierarchical_dirichlet_parameters, 7),
  CALL_ENTRY(ide_cozman_graph, 8),
  CALL_ENTRY(increment_test_counter, 1),
  CALL_ENTRY(indep_test, 9),
  CALL_ENTRY(is_acyclic, 5),
  CALL_ENTRY(is_listed, 4),
  CALL_ENTRY(is_row_equal, 2),
  CALL_ENTRY(joint_discretize, 7),
  CALL_ENTRY(logic_distribution, 7),
  CALL_ENTRY(logic_sampling, 7),
  CALL_ENTRY(loglikelihood_function, 6),
  CALL_ENTRY(marginal_discretize, 5),
  CALL_ENTRY(match_brace, 4),
  CALL_ENTRY(mean_strength, 3),
  CALL_ENTRY(mixture_gaussian_ols_parameters, 6),
  CALL_ENTRY(naivepred, 6),
  CALL_ENTRY(nparams_fitted, 2),
  CALL_ENTRY(nparams_structure, 4),
  CALL_ENTRY(num_arcs, 1),
  CALL_ENTRY(onLoad, 0),
  CALL_ENTRY(onUnload, 0),
  CALL_ENTRY(ordered_graph, 3),
  CALL_ENTRY(pdag_extension, 3),
  CALL_ENTRY(pdag2dag, 2),
  CALL_ENTRY(per_node_score, 6),
  CALL_ENTRY(predict_from_parents, 5),
  CALL_ENTRY(predict_map_lw, 7),
  CALL_ENTRY(rbn_master, 3),
  CALL_ENTRY(reset_test_counter, 0),
  CALL_ENTRY(root_nodes, 2),
  CALL_ENTRY(roundrobin_test, 8),
  CALL_ENTRY(score_delta, 8),
  CALL_ENTRY(search_state_create, 2),
  CALL_ENTRY(search_state_free, 0),
  CALL_ENTRY(shd, 3),
  CALL_ENTRY(sid, 3),
  CALL_ENTRY(smart_network_averaging, 3),
  CALL_ENTRY(subsets, 2),
  CALL_ENTRY(tabu_search_step, 17),
  CALL_ENTRY(tabu_step, 9),
  CALL_ENTRY(tiers, 2),
  CALL_ENTRY(topological_ordering, 4),
  CALL_ENTRY(tree_directions, 4),
  CALL_ENTRY(unique_arcs, 2),
  CALL_ENTRY(weighting_distribution, 5),
  CALL_ENTRY(weighting_sampling, 7),
  CALL_ENTRY(which_undirected, 2),
  CALL_ENTRY(zero_inflated_hyperpoisson_parameters, 9),
  CALL_ENTRY(zero_inflated_negative_binomial_parameters, 9),
  {NULL, NULL, 0}
};

/* register the C functions called from R. */
void R_init_bnlearn(DllInfo *dll) {

  R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
  R_useDynamicSymbols(dll, FALSE);

}/*R_INIT_BNLEARN*/

/* release the cached regret table when the package is unloaded. */
void R_unload_bnlearn(DllInfo *dll) {

  Free1D(regret_table);

}/*R_UNLOAD_BNLEARN*/

