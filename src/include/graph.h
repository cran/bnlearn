#ifndef GRAPH_HEADER
#define GRAPH_HEADER

#include "../math/sparse.amat.h"

/* from rinterface/filter.arcs.c */
SEXP which_undirected(SEXP arcs, SEXP nodes);
SEXP c_unique_arcs(SEXP arcs, SEXP nodes);

/* from tiers.c */
SEXP tiers(SEXP nodes, SEXP debug);

/* from rinterface/nodes.and.arcs.c */
SEXP root_nodes(SEXP bn, SEXP leaves);

/* from topological.ordering.c */
SEXP topological_ordering(SEXP bn, SEXP root_nodes, SEXP reverse,
    SEXP debug);

/* from path.c */
bool c_has_path(int start, int stop, int *amat, int n, SEXP nodes,
    bool ugraph, bool notdirect, int *path, int *counter, bool debugging);
bool c_has_path_sparse(sparse_amat sam, int start, int stop, bool notdirect,
    int *stack, int *visited);
bool c_directed_path(int start, int stop, int *amat, int n, SEXP nodes,
    int *path, int *counter, bool debugging);
int c_uptri3_path(short int *uptri, int *depth, int from, int to, int nnodes,
    SEXP nodes, bool debugging);

/* from rinterface/arcs2amat.c */
SEXP arcs2amat(SEXP arcs, SEXP nodes);
SEXP amat2arcs(SEXP amat, SEXP nodes);
SEXP arcs2coords(SEXP arcs, SEXP nodes, bool uptri);

/* from arcs2amat.c */
void c_arcs2coords(int narcs, int nnodes, int *from, int *to, int *coords,
    bool uptri);

#endif
