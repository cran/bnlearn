#include "../include/rcore.h"
#include "sort.h"
#include "math.functions.h"
#include "../include/globals.h"

/* fmax() for integers. */
int imax(int x, int y) {

  return (x > y) ? x : y;

}/*IMAX*/

/* a simple C implementation of which.max() for an int array. */
int i_which_max(int *array, int length) {

int i = 0, imax = -1, max = 0;

  for (i = 0; i < length; i++) {

    /* NA cannot be compared with valid integer numbers. */
    if (array[i] == NA_INTEGER)
      continue;

    if ((imax < 0) || (array[i] > max)) {

      imax = i;
      max = array[i];

    }/*THEN*/

  }/*FOR*/

  /* if all elements are NA return NA. */
  if (imax < 0)
    return NA_INTEGER;

  return imax + 1;

}/*I_WHICH_MAX*/

/* a simple C implementation of which.max() for a double array. */
int d_which_max(double *array, int length) {

int i = 0, imax = -1;
double max = 0;

  for (i = 0; i < length; i++) {

    /* NA and NaN cannot be compared with valid real numbers. */
    if (ISNAN(array[i]))
      continue;

    if ((imax < 0) || (array[i] > max)) {

      imax = i;
      max = array[i];

    }/*THEN*/

  }/*FOR*/

  /* if all elements are NA/NaN return NA. */
  if (imax < 0)
    return NA_INTEGER;

  return imax + 1;

}/*D_WHICH_MAX*/

/* a simple C implementation of which.max() for a long double array. */
int ld_which_max(long double *array, int length) {

int i = 0, imax = -1;
long double max = 0;

  for (i = 0; i < length; i++) {

    /* NA and NaN cannot be compared with valid real numbers. */
    if (ISNAN(array[i]))
      continue;

    if ((imax < 0) || (array[i] > max)) {

      imax = i;
      max = array[i];

    }/*THEN*/

  }/*FOR*/

  /* if all elements are NA/NaN return NA. */
  if (imax < 0)
    return NA_INTEGER;

  return imax + 1;

}/*LD_WHICH_MAX*/

/* return all maxima in the array, modulo numeric tolerance. */
int all_max(double *array, int length, int *maxima, int *indexes,
    double *buf) {

int i = 0, nmax = 0, nvalid = 0;
double tol = MACHINE_TOL;

  /* copy the elements that are not NAs, which cannot be sorted. */
  for (i = 0; i < length; i++) {

    if (ISNAN(array[i]))
      continue;

    buf[nvalid] = array[i];
    indexes[nvalid] = indexes[i];
    nvalid++;

  }/*FOR*/

  /* if all elements are NAs, there is no maximum. */
  if (nvalid == 0) {

    for (i = 0; i < length; i++)
      maxima[i] = NA_INTEGER;
    return 0;

  }/*THEN*/

  /* sort the elements of the array. */
  d_sort(buf, indexes, nvalid);

  /* count the number of maxima (considering numeric tolerance). */
  for (i = nvalid - 1; i >= 0; i--)
    if (buf[i] < buf[nvalid - 1] - tol)
      break;

  /* set the counter for the number of maxima. */
  nmax = nvalid - i - 1;

  /* save the indexes of the maxima. */
  memcpy(maxima, indexes + nvalid - nmax, nmax * sizeof(int));

  return nmax;

}/*ALL_MAX*/

