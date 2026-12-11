#include "../include/rcore.h"
#include "allocations.h"
#include <stdint.h>

void *Calloc1D(size_t R, size_t size) {

void *p = NULL;

  if (R == 0)
    return NULL;

  p = calloc(R, size);

  if (!p)
    error("unable to allocate a %llu array.", (unsigned long long)R);

  return p;

}/*CALLOC1D*/

void *Realloc1D(void *p, size_t R, size_t size) {

  /* realloc() to zero size is implementation-defined, free explicitly. */
  if (R == 0) {

    free(p);
    return NULL;

  }/*THEN*/

  /* unlike calloc(), realloc() does not check the size for overflows. */
  if ((size > 0) && (R > SIZE_MAX / size))
    error("unable to reallocate a %llu array.", (unsigned long long)R);

  p = realloc(p, R * size);

  if (!p)
    error("unable to reallocate a %llu array.", (unsigned long long)R);

  return p;

}/*REALLOC1D*/

void BN_Free1D(void *p) {

  free(p);

}/*BN_FREE1D*/

void **Calloc2D(size_t R, size_t C, size_t size) {

void **p = NULL;

  /* no corner cases, both dimensions required to be positive. */
  if ((R == 0) || (C == 0))
    error("trying to allocate a %llux%llu two-dimensional array.",
        (unsigned long long)R, (unsigned long long)C);

  p = Calloc1D(R, sizeof(void *));

  for (size_t i = 0; i < R; i++)
    p[i] = Calloc1D(C, size);

  return p;

}/*CALLOC2D*/

void BN_Free2D(void **p, size_t R) {

  /* like free(), do nothing when passed a NULL pointer. */
  if (!p)
    return;

  for (size_t i = 0; i < R; i++)
    free(p[i]);
  free(p);

}/*BN_FREE2D*/

void ***Calloc3D(size_t R, size_t C, size_t L, size_t size) {

void ***p = NULL;

  /* no corner cases, all three dimensions required to be positive. */
  if ((R == 0) || (C == 0) || (L == 0))
    error("trying to allocate a %llux%llux%llu three-dimensional array.",
        (unsigned long long)R, (unsigned long long)C, (unsigned long long)L);

  p = Calloc1D(R, sizeof(void *));
  for (size_t i = 0; i < R; i++)
    p[i] = Calloc2D(C, L, size);

  return p;

}/*CALLOC3D*/

void BN_Free3D(void ***p, size_t R, size_t C) {

  /* like free(), do nothing when passed a NULL pointer. */
  if (!p)
    return;

  for (size_t i = 0; i < R; i++)
    BN_Free2D(p[i], C);
  free(p);

}/*BN_FREE3D*/

