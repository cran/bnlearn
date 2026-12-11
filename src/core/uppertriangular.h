#ifndef UPPER_TRIANGULAR_HEADER
#define UPPER_TRIANGULAR_HEADER

/* upper triangular matrix (not including the diagonal). */
typedef struct {

  int dim;             /* dimension of the symmetric matrix. */
  const char **names;  /* row and column names (assumed to be identical). */
  double *mat;         /* pointer to the matrix. */

} uppertriangular;

/* 0-based position in an upper triangular matrix with the diagonal, from
 * 1-based indexes; arguments are swapped to stay in the upper half. */
#define UPTRI(x, y, n) \
  (((x) <= (y)) ? \
    ((x) - 1) * (n) + (y) - 1 - ((x) * ((x) - 1)) / 2 : \
    ((y) - 1) * (n) + (x) - 1 - ((y) * ((y) - 1)) / 2)

/* the same, for an upper triangular matrix without the diagonal. */
#define UPTRI3(r, c, n) \
  (((r) <= (c)) ? \
    ((r) - 1) * (n) + (c) - 1 - ((r) * ((r) + 1)) / 2 : \
    ((c) - 1) * (n) + (r) - 1 - ((c) * ((c) + 1)) / 2)
void INV_UPTRI3(int x, int n, int *res);

/* size of the upper triangular part of an n x n matrix, diagonal included. */
#define UPTRI_MATRIX(n) ((n) * ((n) + 1) / 2)

/* upper triangular matrices. */
uppertriangular new_uppertriangular(int dim);
void uppertriangular_copy_names(uppertriangular *sym, const char **names);
void FreeUPPERTRIANGULAR(uppertriangular sym);
int uppertriangular_size(uppertriangular sym);
#define UTREL(sym, i, j) (sym).mat[UPTRI3((i) + 1, (j) + 1, (sym).dim)]

#endif
