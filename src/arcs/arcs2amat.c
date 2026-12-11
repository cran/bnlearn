#include "../include/rcore.h"
#include "../core/uppertriangular.h"

/* arc coordinates backend, from the 1-based indices of the arcs' endpoints. */
void c_arcs2coords(int narcs, int nnodes, int *from, int *to, int *coords,
    bool uptri) {

int i = 0;

  if (uptri)
    for (i = 0; i < narcs; i++)
      coords[i] = UPTRI3(from[i], to[i], nnodes);
  else
    for (i = 0; i < narcs; i++)
      coords[i] = CMC(from[i], to[i], nnodes);

}/*C_ARCS2COORDS*/

