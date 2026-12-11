#include "../include/rcore.h"
#include "allocations.h"
#include "uppertriangular.h"

/* allocate an upper triangular matrix. */
uppertriangular new_uppertriangular(int dim) {

uppertriangular sym = { 0 };

  sym.dim = dim;
  sym.mat = Calloc1D(dim * (dim - 1) / 2, sizeof(double));

  return sym;

}/*NEW_UPPERTRIANGULAR*/
/* free an upper triangular matrix. */
void FreeUPPERTRIANGULAR(uppertriangular sym) {

  Free1D(sym.names);
  Free1D(sym.mat);

}/*FREEUPPERTRIANGULAR*/
/* number of elements in an upper triangular matrix. */
int uppertriangular_size(uppertriangular sym) {

  return sym.dim * (sym.dim - 1) / 2;

}/*UPPERTRIANGULAR_SIZE*/
/* set the row and column names of an upper triangular matrix. */
void uppertriangular_copy_names(uppertriangular *sym, const char **names) {

int i = 0;

  (*sym).names = Calloc1D((*sym).dim, sizeof(char *));

  for (i = 0; i < (*sym).dim; i++)
    (*sym).names[i] = names[i];

}/*UPPERTRIANGULAR_COPY_NAMES*/

/* inverse of UPTRI3(), returning 0-based row and column indexes. */
void INV_UPTRI3(int x, int n, int *res) {

int r = 0;

  /* skip the rows before x, which have n - 1, n - 2, ... elements. */
  for (r = 0; (r < n - 1) && (x >= n - 1 - r); r++)
    x -= n - 1 - r;

  res[0] = r;
  res[1] = r + 1 + x;

}/*INV_UPTRI3*/

