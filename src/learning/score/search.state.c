#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../math/sparse.amat.h"
#include "search.state.h"

/* hash an arc coordinate into 64 bits (splitmix64 finalizer, a bijection). */
uint64_t coord_hash(int coord) {

uint64_t z = (uint64_t) coord + 0x9E3779B97F4A7C15ULL;

  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;

  return z ^ (z >> 31);

}/*COORD_HASH*/

/* network fingerprint: the XOR of the arc hashes, updated incrementally. */
static uint64_t network_hash(int *coords, int narcs) {

uint64_t h = 0;

  for (int k = 0; k < narcs; k++)
    h ^= coord_hash(coords[k]);

  return h;

}/*NETWORK_HASH*/

/* the state of the score-based search currently running (if any). */
search_state *greedy_search = NULL;

/* allocate the search state (tabu ring and score cache); no nesting. */
SEXP search_state_create(SEXP nodes, SEXP tabu) {

search_state *st = NULL;

  if (greedy_search)
    error("score-based searches cannot be nested.");

  st = Calloc1D(1, sizeof(search_state));
  st->nnodes = length(nodes);
  st->cache = Calloc1D((size_t) st->nnodes * st->nnodes, sizeof(double));
  /* the current network, at most nnodes * (nnodes - 1) directed arcs. */
  st->coords = Calloc1D((size_t) st->nnodes * (st->nnodes - 1), sizeof(int));
  st->narcs = 0;
  st->tabu_size = asInteger(tabu);
  st->tabu_hashes = Calloc1D(st->tabu_size, sizeof(uint64_t));
  /* all the ring slots start empty (never written). */
  st->tabu_filled = Calloc1D(st->tabu_size, sizeof(bool));

  /* make the state visible only once it is complete. */
  greedy_search = st;

  return R_NilValue;

}/*SEARCH_STATE_CREATE*/

/* release the search state, if any. */
SEXP search_state_free(void) {

  if (!greedy_search)
    return R_NilValue;

  Free1D(greedy_search->tabu_hashes);
  Free1D(greedy_search->tabu_filled);
  Free1D(greedy_search->cache);
  Free1D(greedy_search->coords);
  Free1D(greedy_search);

  return R_NilValue;

}/*SEARCH_STATE_FREE*/

/* sync the current network in the state from its sparse matrix. */
void search_set_network(search_state *st, sparse_amat sam) {

  st->narcs = sam.narcs;
  sparse_amat_coords(sam, st->coords);
  st->current_hash = network_hash(st->coords, st->narcs);

}/*SEARCH_SET_NETWORK*/

/* store the fingerprint of the current network in slot 'current'. */
void search_hash(search_state *st, int cur) {

  st->tabu_hashes[cur] = st->current_hash;
  st->tabu_filled[cur] = true;

}/*SEARCH_HASH*/

/* look up a network in the tabu ring: its 1-based slot, or 0 if absent. */
int tabu_match(search_state *st, int cur, uint64_t hash) {

int i = 0, ntabu = st->tabu_size, slot = 0;

  for (i = 0; i < ntabu; i++) {

    slot = (cur + i) % ntabu;

    /* an empty slot (never written) cannot match. */
    if (!st->tabu_filled[slot])
      continue;

    if (st->tabu_hashes[slot] == hash)
      return slot + 1;

  }/*FOR*/

  return 0;

}/*TABU_MATCH*/
