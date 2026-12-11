#ifndef BN_STRUCTURE_HEADER
#define BN_STRUCTURE_HEADER

/* cached structure of all the nodes, from a dense adjacency matrix. */
SEXP amat_cache_structure(SEXP nodes, SEXP amat, SEXP debug);
/* cached structure of a single node, from a dense adjacency matrix. */
SEXP amat_cache_node_structure(int cur, SEXP nodes, int *amat, int nrow,
    int *status, bool debugging);

#endif
