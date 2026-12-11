#include "../../include/rcore.h"
#include "../../core/allocations.h"
#include "../../include/graph.h"

#define ABSENT     0
#define PRESENT    1
#define FIXED      2
#define IMMUTABLE  3

static void scan_graph(int *a, SEXP nodes, int nnodes, bool *collider,
    bool debugging);
static void mark_colliders(int *a, SEXP nodes, int nnodes, bool *collider,
    bool debugging);
static void unmark_shielded(int *a, SEXP nodes, int nnodes, bool *collider,
    bool debugging);
static bool prevent_cycles(int *a, SEXP nodes, int nnodes, bool debugging);
static bool prevent_additional_vstructures(int *a, SEXP nodes, int nnodes,
    bool debugging);
static bool prevent_conflicts(int *a, SEXP nodes, int nnodes, bool *scratch,
    bool debugging);
static bool prevent_chains(int *a, SEXP nodes, int nnodes, bool debugging);
static void renormalize_amat(int *a, int nnodes);

/* fix the directions of all the directed arcs, or of those forced by the
 * whitelist and the blacklist; return whether all directed arcs are fixed. */
static bool fix_arcs(int *a, int nnodes, SEXP nodes, SEXP whitelist,
    SEXP blacklist, bool debugging) {

int i = 0, j = 0, *w = NULL, *b = NULL;
SEXP wl, bl;

  if ((whitelist == R_NilValue) && (blacklist == R_NilValue)) {

    /* skip STEP 2 and propagate the directed arcs (to preserve whitelists and
     * blacklists in learning algorithms). */

    for (i = 0; i < nnodes; i++) {

      for (j = 0; j < nnodes; j++) {

        if ((a[CMC(i, j, nnodes)] == PRESENT) &&
            (a[CMC(j, i, nnodes)] == ABSENT))
          a[CMC(i, j, nnodes)] = FIXED;
        if ((a[CMC(i, j, nnodes)] == ABSENT) &&
            (a[CMC(j, i, nnodes)] == PRESENT))
          a[CMC(j, i, nnodes)] = FIXED;

      }/*FOR*/

    }/*FOR*/

    return TRUE;

  }/*THEN*/
  else {

    /* fix the directions in the whitelist, drop the arcs in the blacklist. */

    if (whitelist != R_NilValue) {

      PROTECT(wl = arcs2amat(whitelist, nodes));
      w = INTEGER(wl);

      for (i = 0; i < nnodes; i++) {
        for (j = 0; j < nnodes; j++) {

          /* if a directed arc is in the whitelist, fix its direction. */
          if ((a[CMC(i, j, nnodes)] >= PRESENT) &&
              (a[CMC(j, i, nnodes)] == ABSENT) &&
              (w[CMC(i, j, nnodes)] == PRESENT)) {

            if (debugging)
              Rprintf("  > marking arc %s -> %s as immutable.\n", LABEL(nodes, i), LABEL(nodes, j));

            a[CMC(i, j, nnodes)] = IMMUTABLE;

          }/*THEN*/

        }/*FOR*/
      }/*FOR*/

      UNPROTECT(1);

    }/*THEN*/

    if (blacklist != R_NilValue) {

      PROTECT(bl = arcs2amat(blacklist, nodes));
      b = INTEGER(bl);

      for (i = 0; i < nnodes; i++) {
        for (j = 0; j < nnodes; j++) {

          /* fix the direction of arcs whose opposite is blacklisted. */
          if ((a[CMC(i, j, nnodes)] >= PRESENT) &&
              (b[CMC(j, i, nnodes)] == PRESENT) &&
              (b[CMC(i, j, nnodes)] == ABSENT)) {

            if (debugging)
              Rprintf("  > marking arc %s -> %s as immutable.\n", LABEL(nodes, i), LABEL(nodes, j));

            a[CMC(i, j, nnodes)] = IMMUTABLE;

          }/*THEN*/

        }/*FOR*/
      }/*FOR*/

      UNPROTECT(1);

    }/*THEN*/

  }/*ELSE*/

  return FALSE;

}/*FIX_ARCS*/

/* construct the CPDAG of a network. */
SEXP cpdag(SEXP arcs, SEXP nodes, SEXP moral, SEXP fix, SEXP wlbl,
    SEXP whitelist, SEXP blacklist, SEXP illegal, SEXP debug) {

int i = 0, nnodes = length(nodes), *a = NULL;
bool *collider = NULL, *scratch = NULL, changed = FALSE, all_fixed = FALSE;
bool debugging = isTRUE(debug), include_moral = isTRUE(moral);
SEXP amat;

  /* build the adjacency matrix and dereference it. */
  PROTECT(amat = arcs2amat(arcs, nodes));
  a = INTEGER(amat);

  /* allocate and initialize a status vector to identify the colliders. */
  collider = Calloc1D(nnodes, sizeof(bool));
  /* allocate a second scratch vector. */
  scratch = Calloc1D(nnodes, sizeof(bool));

  /* STEP 1a: scan the graph. */
  scan_graph(a, nodes, nnodes, collider, debugging);

  /* STEP 1b: fix the arcs directed by parametric assumptions. */
  if (illegal != R_NilValue) {

    if (debugging)
      Rprintf("* setting the directions determined by parametric assumptions (step 1b).\n");

    fix_arcs(a, nnodes, nodes, R_NilValue, illegal, debugging);

  }/*THEN*/

  /* STEP 1c: fix all directed arcs in the network. */
  if (isTRUE(fix)) {

    if (debugging)
      Rprintf("* setting the directions of all directed arcs (step 1c).\n");

    all_fixed = fix_arcs(a, nnodes, nodes, R_NilValue, R_NilValue, debugging);

  }/*THEN*/

  /* STEP 1d: fix arcs according to the whitelist and the blacklist. */
  if (isTRUE(wlbl) &&
      ((whitelist != R_NilValue) || (blacklist != R_NilValue))) {

    if (debugging)
      Rprintf("* setting the directions determined by whitelist and blacklist (step 1d).\n");

    all_fixed = fix_arcs(a, nnodes, nodes, whitelist, blacklist, debugging) ||
                  all_fixed;

  }/*THEN*/

  if (!all_fixed) {

    /* STEP 2: all the arcs not part of a collider are now undirected. */
    mark_colliders(a, nodes, nnodes, collider, debugging);

    /* keep moral v-structures (shielded colliders), or not. */
    if (!include_moral)
      unmark_shielded(a, nodes, nnodes, collider, debugging);

  }/*THEN*/

  /* STEP 3: orient more arcs without introducing cycles or v-structures. */
  for (i = 0; i < nnodes * nnodes; i++) {

    if (debugging)
      Rprintf("* setting the direction of more arcs (step 3, iteration %d).\n", i + 1);

    /* STEP 3a: prevent the creation of cycles (Meek Rule 2). */
    changed |= prevent_cycles(a, nodes, nnodes, debugging);

    /* STEP 3b: prevent the creation of new v-structures (Meek Rule 1). */
    changed |= prevent_additional_vstructures(a, nodes, nnodes, debugging);

    /* STEP 3c: orient arcs that rule out others (Meek Rule 3). */
    changed |= prevent_conflicts(a, nodes, nnodes, scratch, debugging);

    /* STEP 3d: break long chains of mixed arcs (Meek Rule 4). */
    changed |= prevent_chains(a, nodes, nnodes, debugging);

    if (!changed) {

      if (debugging)
        Rprintf("  > the graph is unchanged, stopping.\n");

      break;

    }/*THEN*/

    /* reset changed for the next iteration. */
    changed = FALSE;

  }/*FOR*/

  /* STEP 4: renormalize the adjacency matrix to 0s and 1s. */
  renormalize_amat(a, nnodes);

  UNPROTECT(1);

  Free1D(collider);
  Free1D(scratch);

  return amat;

}/*CPDAG*/

/* find the colliders, counting the parents of each node. */
static void scan_graph(int *a, SEXP nodes, int nnodes, bool *collider,
    bool debugging) {

int i = 0, j = 0, counter = 0;

  if (debugging)
    Rprintf("* scanning the graph (step 1).\n");

  for (j = 0; j < nnodes; j++) {

    counter = 0;

    for (i = 0; i < nnodes; i++) {

      /* loops are never present in a (partially) directed acyclic graph. */
      if (i == j)
        continue;

      if ((a[CMC(i, j, nnodes)] == PRESENT) &&
          (a[CMC(j, i, nnodes)] == ABSENT))
        counter++;

      /* with two or more parents, the node is a collider. */
      if (counter >= 2) {

        collider[j] = TRUE;

        if (debugging)
          Rprintf("  > node %s is the center of a v-structure.\n", LABEL(nodes, j));

        break;

      }/*THEN*/

    }/*FOR*/

  }/*FOR*/

}/*SCAN_GRAPH*/

/* keep the arcs of the colliders directed, make all the others undirected. */
static void mark_colliders(int *a, SEXP nodes, int nnodes, bool *collider,
    bool debugging) {

int i = 0, j = 0;

  /* set arcs belonging to a v-structure as FIXED. */
  if (debugging)
    Rprintf("* marking v-structures (step 2).\n");

  for (j = 0; j < nnodes; j++) {

    /* no v-structure, mark all the non-IMMUTABLE arcs as undirected. */
    if (!collider[j]) {

      for (i = 0; i < nnodes; i++) {

        if (a[CMC(i, j, nnodes)] == PRESENT)
          a[CMC(j, i, nnodes)] = PRESENT;

      }/*FOR*/

    }/*THEN*/

  }/*FOR*/

  for (j = 0; j < nnodes; j++) {

    /* no v-structure here, this node will be examined in step 3. */
    if (!collider[j])
      continue;

    for (i = 0; i < nnodes; i++) {

      /* loops are not allowed in (partially) directed graphs. */
      if (i == j)
        continue;

      /* IMMUTABLE arcs are always directed, nothing to do. */
      if (a[CMC(i, j, nnodes)] == PRESENT) {

        if (a[CMC(j, i, nnodes)] == ABSENT) {

          /* a directed arc, part of a v-structure: mark it as FIXED. */
          a[CMC(i, j, nnodes)] = FIXED;

          if (debugging)
            Rprintf("  > fixing arc %s -> %s, it's part of a v-structure.\n", LABEL(nodes, i), LABEL(nodes, j));

        }/*THEN*/
        else if (a[CMC(j, i, nnodes)] == PRESENT) {

          if (collider[i]) {

            /* an undirected arc whose endpoints are both colliders was
             * undirected in the original graph. */
            a[CMC(i, j, nnodes)] = a[CMC(j, i, nnodes)] = FIXED;

            if (debugging)
              Rprintf("  > fixing arc %s - %s due to conflicting v-structures.\n", LABEL(nodes, j), LABEL(nodes, i));

          }/*THEN*/

        }/*THEN*/

      }/*THEN*/

    }/*FOR*/

  }/*FOR*/

}/*MARK_COLLIDERS*/

/* make the arcs of shielded colliders undirected again. */
static void unmark_shielded(int *a, SEXP nodes, int nnodes, bool *collider,
    bool debugging) {

int i = 0, j = 0, k = 0;
bool marked = FALSE;

  if (debugging)
    Rprintf("* removing moral v-structures aka shielded colliders.\n");

  for (i = 0; i < nnodes; i++) {

    /* that's not a collider, nothing to do. */
    if (!collider[i])
      continue;

    for (j = 0; j < nnodes; j++) {

      /* this arc is not part of a collider. */
      if ((a[CMC(j, i, nnodes)] != FIXED) &&
          (a[CMC(j, i, nnodes)] != IMMUTABLE))
        continue;

      if (debugging)
        Rprintf("  > considering arc %s -> %s.\n", LABEL(nodes, j), LABEL(nodes, i));

      /* this is set to TRUE if the arc is part of an unshielded collider. */
      marked = FALSE;

      for (k = 0; k < nnodes; k++) {

        /* this arc is not part of a v-structure. */
        if (((a[CMC(k, i, nnodes)] != FIXED) &&
             (a[CMC(k, i, nnodes)] != IMMUTABLE)) || (j == k))
          continue;

        if (debugging)
          Rprintf("    > considering collider %s -> %s <- %s.\n", LABEL(nodes, j), LABEL(nodes, i), LABEL(nodes, k));

        /* a real v-structure has unconnected parents or IMMUTABLE arcs. */
        if (((a[CMC(j, k, nnodes)] == ABSENT) &&
             (a[CMC(k, j, nnodes)] == ABSENT)) ||
            ((a[CMC(j, i, nnodes)] == IMMUTABLE) &&
             (a[CMC(k, i, nnodes)] == IMMUTABLE))) {

          marked = TRUE;

          break;

        }/*THEN*/

      }/*FOR*/

      if (marked) {

        if (debugging) {

          if ((a[CMC(j, i, nnodes)] == IMMUTABLE) &&
              (a[CMC(k, i, nnodes)] == IMMUTABLE))
            Rprintf("  @ arc %s -> %s is part of a forced collider.\n", LABEL(nodes, j), LABEL(nodes, i));
          else
            Rprintf("  @ arc %s -> %s is part of an unshielded collider.\n", LABEL(nodes, j), LABEL(nodes, i));

        }/*THEN*/

      }/*THEN*/
      else {

        if (debugging)
          Rprintf("  @ arc %s -> %s is not part of an unshielded collider.\n", LABEL(nodes, j), LABEL(nodes, i));

        /* do not fix or direct this arc; leave it alone if IMMUTABLE. */
        if (a[CMC(j, i, nnodes)] == FIXED)
          a[CMC(j, i, nnodes)] = a[CMC(i, j, nnodes)] = PRESENT;

      }/*ELSE*/

    }/*FOR*/

  }/*FOR*/

}/*UNMARK_SHIELDED*/

/* check whether i -> j would create a new v-structure. */
static bool vstructures_and_cycles(int *a, int nnodes, int i, int j) {

int k = 0;

  for (k = 0; k < nnodes; k++) {

    /* no valid arcs. */
    if ((k == i) || (k == j))
      continue;

    /* look for a v-structure k -> j <- i, with k and i not adjacent. */
    if ((a[CMC(k, j, nnodes)] >= PRESENT) &&
        (a[CMC(j, k, nnodes)] == ABSENT) &&
        (a[CMC(k, i, nnodes)] == ABSENT) && (a[CMC(i, k, nnodes)] == ABSENT))
      return TRUE;

  }/*FOR*/

  return FALSE;

}/*VSTRUCTURES_AND_CYCLES*/

/* orient undirected arcs that would otherwise create cycles (Meek rule 2). */
static bool prevent_cycles(int *a, SEXP nodes, int nnodes, bool debugging) {

int i = 0, j = 0;
bool changed = FALSE;
int *path = NULL, *scratch = NULL;

  /* allocate buffers for c_directed_path(). */
  path = Calloc1D(nnodes, sizeof(int));
  scratch = Calloc1D(nnodes, sizeof(int));

  for (j = 0; j < nnodes; j++) {

    for (i = 0; i < nnodes; i++) {

      if ((a[CMC(i, j, nnodes)] != PRESENT) ||
          (a[CMC(j, i, nnodes)] != PRESENT))
        continue;

      if (c_directed_path(i, j, a, nnodes, nodes, path, scratch, 0)) {

        if (vstructures_and_cycles(a, nnodes, i, j)) {

          a[CMC(i, j, nnodes)] = FIXED;
          a[CMC(j, i, nnodes)] = FIXED;

          if (debugging)
            Rprintf("  > fixing arc %s - %s, %s -> %s introduces new v-structures, %s -> %s creates cycles (step 3a).\n",
            LABEL(nodes, i), LABEL(nodes, j), LABEL(nodes, j), LABEL(nodes, i),
            LABEL(nodes, i), LABEL(nodes, j));

        }/*THEN*/
        else {

          a[CMC(i, j, nnodes)] = FIXED;
          a[CMC(j, i, nnodes)] = ABSENT;

          if (debugging)
            Rprintf("  > fixing arc %s -> %s due to directed path (step 3a).\n", LABEL(nodes, i), LABEL(nodes, j));

        }/*THEN*/

        changed = TRUE;

      }/*THEN*/

    }/*FOR*/

  }/*FOR*/

  Free1D(path);
  Free1D(scratch);

  return changed;

}/*PREVENT_CYCLES*/

/* check whether j -> i would create an unshielded collider. */
static bool creates_unshielded_collider(int *a, int nnodes, int j, int i) {

int k = 0;

  /* j -> i <- k is an unshielded collider if j and k are not adjacent. */
  for (k = 0; k < nnodes; k++) {

    if ((k == i) || (k == j))
      continue;

    if ((a[CMC(k, i, nnodes)] >= PRESENT) &&
        (a[CMC(i, k, nnodes)] == ABSENT) &&
        (a[CMC(k, j, nnodes)] == ABSENT) && (a[CMC(j, k, nnodes)] == ABSENT))
      return TRUE;

  }/*FOR*/

  return FALSE;

}/*CREATES_UNSHIELDED_COLLIDER*/

/* orient undirected arcs that would otherwise create new v-structures
 * (Meek rule 1). */
static bool prevent_additional_vstructures(int *a, SEXP nodes, int nnodes,
    bool debugging) {

int i = 0, j = 0;
int *path = NULL, *scratch = NULL;
bool *has_parent = NULL, *has_neighbour = NULL;
bool changed = FALSE, unshielded_i = FALSE, unshielded_j = FALSE;
bool path_to_i = FALSE, path_to_j = FALSE;

  has_parent = Calloc1D(nnodes, sizeof(bool));
  has_neighbour = Calloc1D(nnodes, sizeof(bool));
  path = Calloc1D(nnodes, sizeof(int));
  scratch = Calloc1D(nnodes, sizeof(int));

  for (j = 0; j < nnodes; j++) {

    /* check whether the node has both a parent and a neighbour. */
    for (i = 0; i < nnodes; i++) {

      if (a[CMC(i, j, nnodes)] != ABSENT) {

        if (a[CMC(j, i, nnodes)] == PRESENT)
          has_neighbour[j] = TRUE;
        else
          has_parent[j] = TRUE;

      }/*THEN*/

      /* stop at once if both are present. */
      if (has_parent[j] && has_neighbour[j])
        break;

    }/*FOR*/

  }/*FOR*/

  for (j = 0; j < nnodes; j++) {

    /* turn all neighbours into children to avoid new v-structures. */
    if (!(has_parent[j] && has_neighbour[j]))
      continue;

    for (i = 0; i < nnodes; i++) {

      /* the target arc must be directed. */
      if (!((a[CMC(i, j, nnodes)] != ABSENT) &&
            (a[CMC(j, i, nnodes)] == PRESENT)))
        continue;

      /* both nodes have parents, avoid v-structures centred on either. */
      if (has_parent[i]) {

        unshielded_i = creates_unshielded_collider(a, nnodes, j, i);
        unshielded_j = creates_unshielded_collider(a, nnodes, i, j);
        path_to_i = c_directed_path(j, i, a, nnodes, nodes, path, scratch, 0);
        path_to_j = c_directed_path(i, j, a, nnodes, nodes, path, scratch, 0);

        if (unshielded_j && !unshielded_i) {

          /* if i -> j introduces an unshielded collider, fix j -> i unless it
           * creates cycles. */
          if (path_to_j) {

            if (debugging)
              Rprintf("  @ arc %s -> %s introduces cycles, %s -> %s introduces an unshielded collider (step 3b).\n",
                LABEL(nodes, j), LABEL(nodes, i), LABEL(nodes, i),
                LABEL(nodes, j));

            goto failsafe;

          }/*THEN*/

          a[CMC(i, j, nnodes)] = ABSENT;
          a[CMC(j, i, nnodes)] = FIXED;
          changed = TRUE;

          if (debugging)
            Rprintf("  > fixing arc %s -> %s, %s -> %s introduces an unshielded collider (step 3b).\n",
              LABEL(nodes, j), LABEL(nodes, i), LABEL(nodes, i),
              LABEL(nodes, j));

        }/*THEN*/
        else if (unshielded_i && !unshielded_j) {

          /* if j -> i introduces an unshielded collider, fix i -> j unless it
           * creates cycles. */
          if (path_to_i) {

            if (debugging)
              Rprintf("  @ arc %s -> %s introduces cycles, %s -> %s introduces an unshielded collider (step 3b).\n",
                LABEL(nodes, i), LABEL(nodes, j), LABEL(nodes, j),
                LABEL(nodes, i));

            goto failsafe;

          }/*THEN*/

          a[CMC(i, j, nnodes)] = FIXED;
          a[CMC(j, i, nnodes)] = ABSENT;
          changed = TRUE;

          if (debugging)
            Rprintf("  > fixing arc %s -> %s, %s -> %s introduces an unshielded collider (step 3b).\n",
              LABEL(nodes, i), LABEL(nodes, j), LABEL(nodes, j),
              LABEL(nodes, i));

        }/*THEN*/
        else if (unshielded_i && unshielded_j) {

failsafe:

          /* both directions introduce colliders, keep undirected. */
          a[CMC(i, j, nnodes)] = FIXED;
          a[CMC(j, i, nnodes)] = FIXED;
          changed = TRUE;

          if (debugging)
            Rprintf("  > fixing arc %s - %s, both nodes have parents (step 3b).\n", LABEL(nodes, j), LABEL(nodes, i));

        }/*THEN*/
        else {

          /* neither direction introduces colliders, do nothing. */

        }/*ELSE*/

      }/*THEN*/
      else {

        if (!creates_unshielded_collider(a, nnodes, i, j)) {

          if (debugging)
            Rprintf("  > arc %s - %s is not part of an unshielded collider, leave it undirected.\n", LABEL(nodes, j), LABEL(nodes, i));

        }/*THEN*/
        else if (c_directed_path(i, j, a, nnodes, nodes, path, scratch, 0)) {

          a[CMC(i, j, nnodes)] = FIXED;
          a[CMC(j, i, nnodes)] = FIXED;
          changed = TRUE;

          if (debugging)
            Rprintf("  > fixing arc %s - %s, one direction introduces new v-structures, the other creates cycles (step 3b).\n",
              LABEL(nodes, j), LABEL(nodes, i));

        }/*THEN*/
        else {

          a[CMC(i, j, nnodes)] = ABSENT;
          a[CMC(j, i, nnodes)] = FIXED;
          changed = TRUE;

          if (debugging)
            Rprintf("  > fixing arc %s -> %s, prevent v-structure (step 3b).\n", LABEL(nodes, j), LABEL(nodes, i));

        }/*THEN*/

      }/*ELSE*/

    }/*FOR*/

  }/*FOR*/

  Free1D(has_neighbour);
  Free1D(has_parent);
  Free1D(path);
  Free1D(scratch);

  return changed;

}/*PREVENT_ADDITIONAL_VSTRUCTURES*/

/* check whether any two of the marked nodes are not adjacent. */
static bool creates_conflicts(int *a, int nnodes, bool *scratch) {

int k = 0, l = 0;

  for (k = 0; k < nnodes; k++) {

    if (!scratch[k])
      continue;

    for (l = k + 1; l < nnodes; l++) {

      if (!scratch[l])
        continue;

      /* fix i -> j if there is such a pair of nodes. */
      if ((a[CMC(k, l, nnodes)] == ABSENT) &&
          (a[CMC(l, k, nnodes)] == ABSENT))
        return TRUE;

    }/*FOR*/

  }/*FOR*/

  return FALSE;

}/*CREATES_CONFLICTS*/

/* orient undirected arcs that are implied by pairs of chains (Meek rule 3). */
static bool prevent_conflicts(int *a, SEXP nodes, int nnodes, bool *scratch,
    bool debugging) {

int i = 0, j = 0, k = 0;
bool changed = FALSE;

  for (i = 0; i < nnodes; i++) {

    for (j = 0; j < nnodes; j++) {

      /* nothing to do, this is not a valid arc. */
      if (i == j)
        continue;

      /* nothing to do, this is not an undirected arc. */
      if (!((a[CMC(i, j, nnodes)] == PRESENT) &&
            (a[CMC(j, i, nnodes)] == PRESENT)))
        continue;

      /* reset the scratch space. */
      memset(scratch, '\0', nnodes * sizeof(bool));

      /* look for nodes k such that i -- k -> j. */
      for (k = 0; k < nnodes; k++) {

        /* it must be a different node. */
        if ((k == i) || (k == j))
          continue;

        if ((a[CMC(i, k, nnodes)] == PRESENT) &&
            (a[CMC(k, i, nnodes)] == PRESENT) &&
            (a[CMC(k, j, nnodes)] >= PRESENT) &&
            (a[CMC(j, k, nnodes)] == ABSENT)) {

          scratch[k] = TRUE;

          if (debugging)
            Rprintf("    @ found chain %s - %s -> %s.\n",
              LABEL(nodes, i), LABEL(nodes, k), LABEL(nodes, j));

        }/*THEN*/

      }/*FOR*/

      /* if any such pair is not adjacent, fix i -> j. */
      if (creates_conflicts(a, nnodes, scratch)) {

        a[CMC(i, j, nnodes)] = FIXED;
        a[CMC(j, i, nnodes)] = ABSENT;
        changed = TRUE;

        if (debugging)
          Rprintf("    > fixing %s -> %s because of these chains (step 3c).\n",
            LABEL(nodes, i), LABEL(nodes, j));

        break;

      }/*THEN*/

    }/*FOR*/

  }/*FOR*/

  return changed;

}/*PREVENT_CONFLICTS*/

/* look for a chain that forces the direction of an undirected arc. */
static bool find_chain(int *a, int nnodes, int *elem) {

int i = elem[0], j = elem[1], k = 0, l = 0;

  /* looking for a chain i -- k -> l -> j. */
  for (k = 0; k < nnodes; k++) {

    if (!((a[CMC(i, k, nnodes)] >= PRESENT) &&
          (a[CMC(k, i, nnodes)] >= PRESENT)))
      continue;

    for (l = 0; l < nnodes; l++) {

      if (!((a[CMC(k, l, nnodes)] >= PRESENT) &&
            (a[CMC(l, k, nnodes)] == ABSENT) &&
            (a[CMC(l, j, nnodes)] >= PRESENT) &&
            (a[CMC(j, l, nnodes)] == ABSENT)))
        continue;

      /* check whether i -- k, i -- l, and j is not adjacent to k. */
      if ((a[CMC(i, l, nnodes)] >= PRESENT) &&
          (a[CMC(l, i, nnodes)] >= PRESENT) &&
          (a[CMC(k, j, nnodes)] == ABSENT) &&
          (a[CMC(j, k, nnodes)] == ABSENT)) {

        /* save the nodes in the chain, to use in the debugging output. */
        elem[0] = k;
        elem[1] = l;

        return TRUE;

      }/*THEN*/

    }/*FOR*/

  }/*FOR*/

  return FALSE;

}/*FIND_CHAIN*/

/* orient undirected arcs at the end of chains of mixed arcs (Meek rule 4). */
static bool prevent_chains(int *a, SEXP nodes, int nnodes, bool debugging) {

int i = 0, j = 0, chain[2] = {0, 0};
bool changed = FALSE;

  for (i = 0; i < nnodes; i++) {

    for (j = 0; j < nnodes; j++) {

      /* nothing to do, this is not a valid arc. */
      if (i == j)
        continue;

      /* nothing to do, this is not an undirected arc. */
      if (!((a[CMC(i, j, nnodes)] == PRESENT) &&
            (a[CMC(j, i, nnodes)] == PRESENT)))
        continue;

      chain[0] = i;
      chain[1] = j;

      if (find_chain(a, nnodes, chain)) {

        a[CMC(i, j, nnodes)] = FIXED;
        a[CMC(j, i, nnodes)] = ABSENT;
        changed = TRUE;

        if (debugging)
          Rprintf("    @ found chain %s -> %s -> %s with %s - %s and %s - %s, fixing %s -> %s (step 3d).\n",
            LABEL(nodes, chain[0]), LABEL(nodes, chain[1]), LABEL(nodes, j),
            LABEL(nodes, i), LABEL(nodes, chain[0]), LABEL(nodes, i),
            LABEL(nodes, chain[1]), LABEL(nodes, i), LABEL(nodes, j));

        break;

      }/*THEN*/

    }/*FOR*/

  }/*FOR*/

  return changed;

}/*PREVENT_CHAINS*/

/* turn the FIXED and IMMUTABLE arcs back into plain arcs. */
static void renormalize_amat(int *a, int nnodes) {

  for (int i = 0; i < nnodes * nnodes; i++)
    a[i] = (a[i] > 1) ? 1 : a[i];

}/*RENORMALIZE_AMAT*/

