#ifndef SPARSE_AMAT_HEADER
#define SPARSE_AMAT_HEADER

#include <Rinternals.h>
#include <stdbool.h>

/* compressed sparse row representation of a square adjacency matrix. */
typedef struct {

  int dim;              /* number of rows, equal to the number of columns. */
  int narcs;            /* number of nonzero entries (directed arcs). */
  int *rowptr;          /* per-row offsets into colidx (length dim + 1). */
  int *colidx;          /* concatenated column indexes (length narcs). */
  const char **labels;  /* row/column labels (length dim), or NULL. */

} sparse_amat;

sparse_amat new_sparse_amat(int *from, int *to, int narcs, int nnodes);
sparse_amat sparse_amat_from_SEXP(SEXP bn, bool transpose);
sparse_amat sparse_amat_from_arcs(SEXP arcs, SEXP nodes, bool transpose);
sparse_amat sparse_amat_from_coords(int *coords, int narcs, SEXP nodes,
    bool transpose);
void sparse_amat_coords(sparse_amat sam, int *coords);
bool coord_set_member(int *coords, int ncoords, int coord);
bool has_arc(sparse_amat sam, int from, int to);
int sparse_amat_node(sparse_amat sam, const char *name);
void sparse_amat_candidate(sparse_amat base, sparse_amat *cand, int row,
    int val, bool add);
void FreeSparseAMAT(sparse_amat sam);

#endif
