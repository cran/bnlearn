#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../core/sampling.h"
#include "../../include/bn.h"
#include "../../include/globals.h"
#include "../../include/graph.h"
#include "../../minimal/common.h"
#include "../../minimal/strings.h"

static SEXP bn_base_structure(SEXP nodes, SEXP args, SEXP arcs, SEXP cached,
    double ntests, char *test, char *algo);
static SEXP ic_2nodes(SEXP nodes, SEXP num, SEXP burn_in, SEXP max_in_degree,
    SEXP max_out_degree, SEXP max_degree, SEXP connected, SEXP debug);
static SEXP c_ide_cozman(SEXP nodes, SEXP num, SEXP burn_in,
    SEXP max_in_degree, SEXP max_out_degree, SEXP max_degree, SEXP connected,
    SEXP debug);
static bool ic_logic(int *amat, SEXP nodes, int *nnodes, int *arc, int *work,
    int *degree, double *max, int *in_degree, double *max_in, int *out_degree,
    double *max_out, bool cozman, int *path, int *scratch, bool debugging);
static void print_modelstring(SEXP bn);

/* generate an empty graph. */
SEXP empty_graph(SEXP nodes, SEXP num) {

int i = 0, nnodes = length(nodes), *n = INTEGER(num);
SEXP list, res, args, arcs, cached;
SEXP elnames, base, base2;

  /* an empty list of optional arguments. */
  PROTECT(args = allocVector(VECSXP, 0));

  /* names for the cached information. */
  PROTECT(elnames = mkStringVec(4, "mb", "nbr", "parents", "children"));

  /* allocate and initialize the arc set. */
  PROTECT(arcs = allocMatrix(STRSXP, 0, 2));
  setDimNames(arcs, R_NilValue, mkStringVec(2, "from", "to"));

  /* allocate and initialize nodes' cached information. */
  PROTECT(base2 = allocVector(STRSXP, 0));
  PROTECT(base = allocVector(VECSXP, 4));
  setAttrib(base, R_NamesSymbol, elnames);

  PROTECT(cached = allocVector(VECSXP, nnodes));
  setAttrib(cached, R_NamesSymbol, nodes);

  for (i = 0; i < 4; i++)
    SET_VECTOR_ELT(base, i, base2);
  for (i = 0; i < nnodes; i++)
    SET_VECTOR_ELT(cached, i, base);

  /* generate the "bn" structure. */
  PROTECT(res = bn_base_structure(nodes, args, arcs, cached,
          0, "none", "empty"));

  /* return a list if more than one bn is generated. */
  if (*n > 1) {

    PROTECT(list = allocVector(VECSXP, *n));
    for (i = 0; i < *n; i++)
      SET_VECTOR_ELT(list, i, res);

    UNPROTECT(8);
    return list;

  }/*THEN*/
  else {

    UNPROTECT(7);
    return res;

  }/*ELSE*/

}/*EMPTY_GRAPH*/

/* generate a graph with given node ordering and arc probability. */
SEXP ordered_graph(SEXP nodes, SEXP num, SEXP prob) {

int i = 0, j = 0, k = 0, nnodes = length(nodes), *a = NULL, *n = INTEGER(num);
double *p = REAL(prob);
SEXP list, res, args, amat, arcs, cached, null, temp;

  /* the list of optional arguments. */
  PROTECT(args = allocVector(VECSXP, 1));
  setAttrib(args, R_NamesSymbol, mkString("prob"));
  SET_VECTOR_ELT(args, 0, prob);

  /* allocate and initialize the adjacency matrix. */
  PROTECT(amat = allocMatrix(INTSXP, nnodes, nnodes));
  a = INTEGER(amat);
  memset(a, '\0', nnodes * nnodes * sizeof(int));

  GetRNGstate();

#define ORDERED_AMAT(prob) \
  do { \
      for (i = 0; i < nnodes; i++) \
        for (j = i + 1; j < nnodes; j++) \
          if (unif_rand() < prob) \
            a[CMC(i, j, nnodes)] = 1; \
          else \
            a[CMC(i, j, nnodes)] = 0; \
  } while (0)
  /* return a list if more than one network is generated. */
  if (*n > 1) {

    PROTECT(list = allocVector(VECSXP, *n));
    PROTECT(null = allocVector(NILSXP, 1));

    /* generate the "bn" structure, filling "arcs" and "nodes" later. */
    PROTECT(res = bn_base_structure(nodes, args, null, null,
            0, "none", "ordered"));

    for (k = 0; k < *n; k++) {

      /* sample the arcs in the upper triangle, preserving the ordering. */
      ORDERED_AMAT(*p);

      /* generate the arc set and the cached information. */
      PROTECT(arcs = amat2arcs(amat, nodes));
      PROTECT(cached = amat_cache_structure(nodes, amat, FALSESEXP));
      SET_VECTOR_ELT(res, 1, cached);
      SET_VECTOR_ELT(res, 2, arcs);

      /* save the structure in the list. */
      PROTECT(temp = duplicate(res));
      SET_VECTOR_ELT(list, k, temp);

      UNPROTECT(3);

    }/*FOR*/

    PutRNGstate();

    UNPROTECT(5);
    return list;

  }/*THEN*/
  else {

    /* sample the arcs in the upper triangle, preserving the ordering. */
    ORDERED_AMAT(*p);

    /* generate the arc set and the cached information. */
    PROTECT(arcs = amat2arcs(amat, nodes));
    PROTECT(cached = amat_cache_structure(nodes, amat, FALSESEXP));

    /* generate the "bn" structure. */
    PROTECT(res = bn_base_structure(nodes, args, arcs, cached,
            0, "none", "ordered"));

    PutRNGstate();

    UNPROTECT(5);
    return res;

  }/*ELSE*/

}/*ORDERED_GRAPH*/

#undef ORDERED_AMAT

/* generate a uniform connected graph, with constraints on the degrees. */
SEXP ide_cozman_graph(SEXP nodes, SEXP num, SEXP burn_in, SEXP max_in_degree,
    SEXP max_out_degree, SEXP max_degree, SEXP connected, SEXP debug) {

SEXP graphlist;

  switch(length(nodes)) {

    case 1:

      /* there is only one graph with 1 node, and it's empty. */
      graphlist = empty_graph(nodes, num);
      break;

    case 2:
      /* Ide-Cozman does not mix with 2 nodes, use i.i.d. sampling. */
      if (isTRUE(connected)) {

        graphlist = ic_2nodes(nodes, num, burn_in, max_in_degree,
                      max_out_degree, max_degree, connected, debug);
        break;

      }/*THEN*/

    default:

      graphlist = c_ide_cozman(nodes, num, burn_in, max_in_degree,
                    max_out_degree, max_degree, connected, debug);

  }/*SWITCH*/

  return graphlist;

}/*IDE_COZMAN_GRAPH*/

/* an Ide-Cozman alternative for 2-nodes graphs. */
static SEXP ic_2nodes(SEXP nodes, SEXP num, SEXP burn_in, SEXP max_in_degree,
    SEXP max_out_degree, SEXP max_degree, SEXP connected, SEXP debug) {

int i = 0, *n = INTEGER(num), *a = NULL;
double u = 0;
bool debugging = isTRUE(debug);
SEXP list, resA, resB, arcsA, arcsB, cachedA, cachedB;
SEXP amatA, amatB, args;

  /* the list of optional arguments. */
  PROTECT(args = allocVector(VECSXP, 4));
  setAttrib(args, R_NamesSymbol,
    mkStringVec(4, "burn.in", "max.in.degree", "max.out.degree",
      "max.degree"));
  SET_VECTOR_ELT(args, 0, burn_in);
  SET_VECTOR_ELT(args, 1, max_in_degree);
  SET_VECTOR_ELT(args, 2, max_out_degree);
  SET_VECTOR_ELT(args, 3, max_degree);

  /* allocate and initialize the two adjacency matrices. */
  PROTECT(amatA = allocMatrix(INTSXP, 2, 2));
  a = INTEGER(amatA);
  memset(a, '\0', sizeof(int) * 4);
  a[2] = 1;
  PROTECT(amatB = allocMatrix(INTSXP, 2, 2));
  a = INTEGER(amatB);
  memset(a, '\0', sizeof(int) * 4);
  a[1] = 1;
  /* generate the arc sets. */
  PROTECT(arcsA = amat2arcs(amatA, nodes));
  PROTECT(arcsB = amat2arcs(amatB, nodes));
  /* generate the cached node information. */
  PROTECT(cachedA = amat_cache_structure(nodes, amatA, FALSESEXP));
  PROTECT(cachedB = amat_cache_structure(nodes, amatB, FALSESEXP));
  /* generate the two "bn" structures. */
  PROTECT(resA = bn_base_structure(nodes, args, arcsA, cachedA,
          0, "none", "ic-dag"));
  PROTECT(resB = bn_base_structure(nodes, args, arcsB, cachedB,
          0, "none", "ic-dag"));

  if (debugging)
    Rprintf("* no burn-in required.\n");

  GetRNGstate();

  /* return a list if more than one bn is generated. */
  if (*n > 1) {

    PROTECT(list = allocVector(VECSXP, *n));
    for (i = 0; i < *n; i++) {

      if (debugging)
        Rprintf("* current model (%d):\n", i + 1);

      /* sample which graph to return. */
      u = unif_rand();

      if (u <= 0.5) {

        /* pick the graph with A -> B. */
        SET_VECTOR_ELT(list, i, resA);

        /* print the model string for debugging. */
        if (debugging)
          print_modelstring(resA);

      }/*THEN*/
      else {

        /* pick the graph with B -> A. */
        SET_VECTOR_ELT(list, i, resB);

        /* print the model string for debugging. */
        if (debugging)
          print_modelstring(resB);

      }/*ELSE*/

    }/*FOR*/

    PutRNGstate();

    UNPROTECT(10);
    return list;

  }/*THEN*/
  else {

    if (debugging)
      Rprintf("* current model (1):\n");

    /* sample which graph to return. */
    u = unif_rand();

    PutRNGstate();

    if (u <= 0.5) {

      /* print the model string for debugging. */
      if (debugging)
        print_modelstring(resA);

      UNPROTECT(9);

      /* return the graph with A -> B. */
      return resA;

    }/*THEN*/
    else {

      /* print the model string for debugging. */
      if (debugging)
        print_modelstring(resB);

      UNPROTECT(9);

      /* return the graph with B -> A. */
      return resB;

    }/*ELSE*/

  }/*ELSE*/

}/*IC_2NODES*/

/* sample graphs with the Ide-Cozman or the Melancon Markov chain. */
static SEXP c_ide_cozman(SEXP nodes, SEXP num, SEXP burn_in,
    SEXP max_in_degree, SEXP max_out_degree, SEXP max_degree, SEXP connected,
    SEXP debug) {

int i = 0, k = 0, nnodes = length(nodes), *n = INTEGER(num);
int *work = NULL, *arc = NULL, *a = NULL, *burn = INTEGER(burn_in);
int *degree = NULL, *in_degree = NULL, *out_degree = NULL;
int *path = NULL, *scratch = NULL;
bool debugging = isTRUE(debug), cozman = isTRUE(connected), tree = FALSE;
bool changed = FALSE;
double *max_in = REAL(max_in_degree), *max_out = REAL(max_out_degree),
  *max = REAL(max_degree);
SEXP list, res, args, amat, arcs, cached, null, temp;
char *label = cozman ? "ic-dag" : "melancon";

  /* the list of optional arguments. */
  PROTECT(args = allocVector(VECSXP, 4));
  setAttrib(args, R_NamesSymbol,
    mkStringVec(4, "burn.in", "max.in.degree", "max.out.degree",
      "max.degree"));
  SET_VECTOR_ELT(args, 0, burn_in);
  SET_VECTOR_ELT(args, 1, max_in_degree);
  SET_VECTOR_ELT(args, 2, max_out_degree);
  SET_VECTOR_ELT(args, 3, max_degree);

  /* allocate and initialize the adjacency matrix. */
  PROTECT(amat = allocMatrix(INTSXP, nnodes, nnodes));
  a = INTEGER(amat);
  memset(a, '\0', nnodes * nnodes * sizeof(int));

  /* start from an ordered tree (all nodes but the first have one parent), or
   * from the empty graph if the tree violates the maximum degree. */
  tree = cozman || (*max >= 2);

  if (tree)
    for (i = 1; i < nnodes; i++)
      a[CMC(i - 1, i, nnodes)] = 1;

  /* allocate the arrays needed by SampleNoReplace. */
  arc = Calloc1D(2, sizeof(int));
  work = Calloc1D(nnodes, sizeof(int));

  /* allocate buffers for c_has_path(). */
  path = Calloc1D(nnodes, sizeof(int));
  scratch = Calloc1D(nnodes, sizeof(int));

  /* allocate and initialize the degree arrays. */
  degree = Calloc1D(nnodes, sizeof(int));
  in_degree = Calloc1D(nnodes, sizeof(int));
  out_degree = Calloc1D(nnodes, sizeof(int));

  if (tree) {

    for (i = 0; i < nnodes; i++) {

      in_degree[i] = out_degree[i] = 1;
      degree[i] = 2;

    }/*FOR*/
    in_degree[0] = out_degree[nnodes - 1] = 0;
    degree[0] = degree[nnodes - 1] = 1;

  }/*THEN*/

  GetRNGstate();

  /* wait for the Markov chain Monte Carlo simulation to reach stationarity. */
  for (k = 0; k < *burn; k++) {

    if (debugging)
      Rprintf("* current model (%d):\n", k + 1);

    changed = ic_logic(a, nodes, &nnodes, arc, work, degree, max, in_degree,
                max_in, out_degree, max_out, cozman, path, scratch, debugging);

    /* print the model string for debugging (slow, use with care). */
    if (debugging && changed) {

      PROTECT(null = allocVector(NILSXP, 1));
      PROTECT(res = bn_base_structure(nodes, args, null, null,
              0, "none", label));
      PROTECT(arcs = amat2arcs(amat, nodes));
      PROTECT(cached = amat_cache_structure(nodes, amat, FALSESEXP));
      SET_VECTOR_ELT(res, 1, cached);
      SET_VECTOR_ELT(res, 2, arcs);
      print_modelstring(res);
      UNPROTECT(4);

    }/*THEN*/

  }/*FOR*/

#define UPDATE_NODE_CACHE(cur) \
  do { \
    if (debugging) \
      Rprintf("  > updating cached information about node %s.\n", LABEL(nodes, cur)); \
    memset(work, '\0', nnodes * sizeof(int)); \
    PROTECT(temp = amat_cache_node_structure(cur, nodes, a, nnodes, work, \
                     FALSE)); \
    SET_VECTOR_ELT(cached, cur, temp); \
    UNPROTECT(1); \
  } while (0)

  /* return a list if more than one bn is generated. */
  if (*n > 1) {

    if (debugging)
      Rprintf("* end of the burn-in.\n");

    PROTECT(list = allocVector(VECSXP, *n));
    PROTECT(null = allocVector(NILSXP, 1));

    /* generate the "bn" structure, filling "arcs" and "nodes" later. */
    PROTECT(res = bn_base_structure(nodes, args, null, null,
            0, "none", label));

    for (k = 0; k < *n; k++) {

      if (debugging)
        Rprintf("* current model (%d):\n", *burn + k + 1);

      changed = ic_logic(a, nodes, &nnodes, arc, work, degree, max,
                  in_degree, max_in, out_degree, max_out, cozman, path,
                  scratch, debugging);

      if (changed || (k == 0)) {

        /* generate the arc set and the cached information. */
        if (k > 0) {

          /* reuse the cached information from the previous network, if any. */
          temp = VECTOR_ELT(VECTOR_ELT(list, k - 1), 1);
          PROTECT(cached = duplicate(temp));

          /* both sampled nodes gain or lose a parent or a child. */
          UPDATE_NODE_CACHE(arc[0] - 1);
          UPDATE_NODE_CACHE(arc[1] - 1);

          /* parents of the second node gain or lose the first as a spouse. */
          for (i = 0; i < nnodes; i++) {

            if ((i != arc[0] - 1) && (a[CMC(i, arc[1] - 1, nnodes)] == 1)) {

              UPDATE_NODE_CACHE(i);

            }/*THEN*/

          }/*FOR*/

        }/*THEN*/
        else {

          PROTECT(cached = amat_cache_structure(nodes, amat, FALSESEXP));

        }/*ELSE*/

        PROTECT(arcs = amat2arcs(amat, nodes));
        SET_VECTOR_ELT(res, 1, cached);
        SET_VECTOR_ELT(res, 2, arcs);

        /* print the model string for debugging. */
        if (debugging)
          print_modelstring(res);

        /* save the structure in the list. */
        PROTECT(temp = duplicate(res));
        SET_VECTOR_ELT(list, k, temp);

        UNPROTECT(3);

      }/*THEN*/
      else {

        /* the adjacency matrix is unchanged, copy the previous network. */
        SET_VECTOR_ELT(list, k, VECTOR_ELT(list, k - 1));

      }/*ELSE*/

    }/*FOR*/

    PutRNGstate();

    Free1D(path);
    Free1D(scratch);
    Free1D(arc);
    Free1D(work);
    Free1D(degree);
    Free1D(in_degree);
    Free1D(out_degree);

    UNPROTECT(5);
    return list;

  }/*THEN*/
  else {

    if (debugging) {

      Rprintf("* end of the burn-in.\n");
      Rprintf("* current model (%d):\n", *burn + 1);

    }/*THEN*/

    ic_logic(a, nodes, &nnodes, arc, work, degree, max, in_degree,
      max_in, out_degree, max_out, cozman, path, scratch, debugging);

    /* generate the arc set and the cached information. */
    PROTECT(arcs = amat2arcs(amat, nodes));
    PROTECT(cached = amat_cache_structure(nodes, amat, FALSESEXP));

    /* generate the "bn" structure. */
    PROTECT(res = bn_base_structure(nodes, args, arcs, cached,
            0, "none", label));

    /* print the model string for debugging. */
    if (debugging)
      print_modelstring(res);

    PutRNGstate();

    UNPROTECT(5);

    Free1D(path);
    Free1D(scratch);
    Free1D(arc);
    Free1D(work);
    Free1D(degree);
    Free1D(in_degree);
    Free1D(out_degree);

    return res;

  }/*ELSE*/

}/*C_IDE_COZMAN*/

#undef UPDATE_NODE_CACHE

/* build a 'bn' object from its arcs and cached structure. */
static SEXP bn_base_structure(SEXP nodes, SEXP args, SEXP arcs, SEXP cached,
    double ntests, char *test, char *algo) {

SEXP res, learning;

  /* allocate and initialize the "learning" element. */
  PROTECT(learning = allocVector(VECSXP, 6));
  setAttrib(learning, R_NamesSymbol,
    mkStringVec(6, "whitelist", "blacklist", "test", "ntests", "algo",
      "args"));
  SET_VECTOR_ELT(learning, 2, mkString(test));
  SET_VECTOR_ELT(learning, 3, ScalarReal(ntests));
  SET_VECTOR_ELT(learning, 4, mkString(algo));
  SET_VECTOR_ELT(learning, 5, args);

  /* allocate and initialize the main structure. */
  PROTECT(res = allocVector(VECSXP, 3));
  setAttrib(res, R_NamesSymbol,
    mkStringVec(3, "learning", "nodes", "arcs"));
  setAttrib(res, R_ClassSymbol, mkString("bn"));
  SET_VECTOR_ELT(res, 0, learning);
  SET_VECTOR_ELT(res, 1, cached);
  SET_VECTOR_ELT(res, 2, arcs);

  UNPROTECT(2);
  return res;

}/*BN_BASE_STRUCTURE*/

/* a single step of the Markov chain: add or remove a random arc. */
static bool ic_logic(int *amat, SEXP nodes, int *nnodes, int *arc, int *work,
    int *degree, double *max, int *in_degree, double *max_in, int *out_degree,
    double *max_out, bool cozman, int *path, int *scratch, bool debugging) {

bool path_exists = FALSE;

  /* sample an arc (that is, two nodes different from each other). */
  SampleNoReplace(2, *nnodes, arc, work);

  if (amat[CMC(arc[0] - 1, arc[1] - 1, *nnodes)] == 1) {

    /* delete the arc (i, j), if the graph stays connected. */
    if (debugging)
      Rprintf("  > arc %s -> %s is present.\n",
        LABEL(nodes, arc[0] - 1), LABEL(nodes, arc[1] - 1));

    /* Melancon's algorithm does not require connectedness. */
    if (cozman) {

      /* still connected if another path joins arc[0] and arc[1]. */
      amat[CMC(arc[0] - 1, arc[1] - 1, *nnodes)] = 0;
      path_exists = c_has_path(arc[0] - 1, arc[1] - 1, amat, *nnodes, nodes,
               TRUE, FALSE, path, scratch, FALSE);
      amat[CMC(arc[0] - 1, arc[1] - 1, *nnodes)] = 1;

    }/*THEN*/
    else {

      path_exists = TRUE;

    }/*ELSE*/

    if (path_exists) {

      if (debugging)
        Rprintf("  @ removing arc %s -> %s.\n",
          LABEL(nodes, arc[0] - 1), LABEL(nodes, arc[1] - 1));

      /* update the adjacency matrix. */
      amat[CMC(arc[0] - 1, arc[1] - 1, *nnodes)] = 0;

      /* update the {in,out,}degree counters. */
      in_degree[arc[1] - 1]--;
      out_degree[arc[0] - 1]--;
      degree[arc[0] - 1]--;
      degree[arc[1] - 1]--;

      return TRUE;

    }/*THEN*/
    else {

      if (debugging)
        Rprintf("  @ not removing arc %s -> %s (graph not connected).\n",
          LABEL(nodes, arc[0] - 1), LABEL(nodes, arc[1] - 1));

      return FALSE;

    }/*ELSE*/

  }/*THEN*/
  else {

    /* add the arc, provided that the underlying graph remains acyclic. */
    if (debugging)
      Rprintf("  > arc %s -> %s is not present.\n", LABEL(nodes, arc[0] - 1), LABEL(nodes, arc[1] - 1));

    /* do not add arcs that violate the constraints on the degrees. */
    if ((degree[arc[0] - 1] >= *max) || (degree[arc[1] - 1] >= *max) ||
        (out_degree[arc[0] - 1] >= *max_out) ||
        (in_degree[arc[1] - 1] >= *max_in)) {

      if (debugging) {

        if (degree[arc[0] - 1] >= *max)
          Rprintf("  > node %s already has degree %d, max is %lf.\n",
            LABEL(nodes, arc[0] - 1), degree[arc[0] - 1], *max);
        if (degree[arc[1] - 1] >= *max)
          Rprintf("  > node %s already has degree %d, max is %lf.\n",
            LABEL(nodes, arc[1] - 1), degree[arc[1] - 1], *max);
        if (out_degree[arc[0] - 1] >= *max_out)
          Rprintf("  > node %s already has out-degree %d, max is %lf.\n",
            LABEL(nodes, arc[0] - 1), out_degree[arc[0] - 1], *max_out);
        if (in_degree[arc[1] - 1] >= *max_in)
          Rprintf("  > node %s already has in-degree %d, max is %lf.\n",
            LABEL(nodes, arc[1] - 1), in_degree[arc[1] - 1], *max_in);

        Rprintf("  > not adding arc %s -> %s (constraints!).\n",
          LABEL(nodes, arc[0] - 1), LABEL(nodes, arc[1] - 1));

      }/*THEN*/

      return FALSE;

    }/*THEN*/

    /* do not add arc[0] -> arc[1] if there is a path from arc[1] to arc[0]. */
    path_exists = c_has_path(arc[1] - 1, arc[0] - 1, amat, *nnodes,
                    nodes, FALSE, FALSE, path, scratch, FALSE);

    if (!path_exists) {

      if (debugging)
        Rprintf("  @ adding arc %s -> %s.\n", LABEL(nodes, arc[0] - 1), LABEL(nodes, arc[1] - 1));

      /* update the adjacency matrix. */
      amat[CMC(arc[0] - 1, arc[1] - 1, *nnodes)] = 1;

      /* update the {in,out,}degree counters. */
      in_degree[arc[1] - 1]++;
      out_degree[arc[0] - 1]++;
      degree[arc[0] - 1]++;
      degree[arc[1] - 1]++;

      return TRUE;

    }/*THEN*/
    else {

      if (debugging)
        Rprintf("  > not adding arc %s -> %s (cycles!).\n",
          LABEL(nodes, arc[0] - 1), LABEL(nodes, arc[1] - 1));

      return FALSE;

    }/*ELSE*/

  }/*ELSE*/

}/*IC_LOGIC*/

/* print the model string for debugging purposes. */
static void print_modelstring(SEXP bn) {

SEXP s, t;

  /* call modelstring() on the network and print the result. */
  PROTECT(t = s = allocLang(2));
  SETCAR(t, BN_ModelstringSymbol);
  t = CDR(t);
  SETCAR(t, bn);
  PROTECT(t = eval(s, R_GlobalEnv));
  Rprintf("  > model string is:\n%s\n", CHAR(STRING_ELT(t, 0)));
  UNPROTECT(2);

}/*PRINT_MODELSTRING*/

