#ifndef SEARCH_STATE_HEADER
#define SEARCH_STATE_HEADER

#include <stdint.h>
#include "../../include/rcore.h"
#include "../../math/sparse.amat.h"

/* persistent state for the search loop, held as a global variable. */
typedef struct {

  int nnodes;             /* number of nodes. */
  int narcs;              /* number of arcs in the current network. */
  int *coords;            /* current network, sorted arc coordinates. */
  uint64_t current_hash;  /* fingerprint of the current network. */
  double *cache;          /* nnodes x nnodes score-delta cache (col-major). */
  int tabu_size;          /* length of the tabu ring. */
  uint64_t *tabu_hashes;  /* per-slot network fingerprints. */
  bool *tabu_filled;      /* whether each ring slot has been written. */

} search_state;

/* the state of the score-based search currently running (if any). */
extern search_state *greedy_search;

/* R interface (registered in globals.c). */
SEXP search_state_create(SEXP nodes, SEXP tabu);
SEXP search_state_free(void);
SEXP tabu_search_step(SEXP arcs, SEXP nodes, SEXP current, SEXP hash,
    SEXP data, SEXP score, SEXP extra, SEXP reference, SEXP equivalence,
    SEXP decomposability, SEXP updated, SEXP whitelist, SEXP blacklist,
    SEXP nparents, SEXP maxp, SEXP baseline, SEXP debug);
SEXP tabu_step(SEXP nodes, SEXP reference, SEXP whitelist, SEXP blacklist,
    SEXP current, SEXP baseline, SEXP nparents, SEXP maxp, SEXP debug);

/* refresh the score-delta cache (called by tabu_search_step()). */
void score_cache_fill(SEXP nodes, SEXP data, SEXP score, SEXP extra,
    SEXP reference, SEXP equivalence, SEXP decomposability, SEXP updated,
    SEXP blacklist, SEXP debug);

/* network sync, arc-coordinate hash and tabu-ring access. */
void search_set_network(search_state *st, sparse_amat sam);
void search_hash(search_state *st, int cur);
uint64_t coord_hash(int coord);
int tabu_match(search_state *st, int cur, uint64_t hash);

/* the shared arc-addability predicate (from tabu.c). */
bool is_addable(sparse_amat sam, int i, int j, int *npars, double *mp,
    int *b, int nbl, int nnodes);

#endif
