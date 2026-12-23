/* Observed monthly climate on the engine's levels -> spectral coefficients.
   target IN OUT : IN holds [12 months][u,v,T,q][8][48][96] floats. */
#include "../src/engine.h"
#include <stdio.h>
#include <string.h>
static float in[4][NLEV][NLAT][NLON];
static Grid g[4];
static Spec s[6];
int main(int argc, char **argv) {
  if (argc < 3) return 1;
  FILE *f = fopen(argv[1], "rb"), *o = fopen(argv[2], "wb");
  if (!f || !o) return 1;
  spectral_init();
  for (int m = 0; m < 12; m++) {
    if (fread(in, sizeof in, 1, f) != 1) return 1;
    for (int v = 0; v < 4; v++) {
      for (int j = 0; j < NLAT; j++) for (int i = 0; i < NLON; i++) for (int k = 0; k < NLEV; k++)
        g[v][j][i][k] = in[v][k][j][i] * (v < 2 ? 1.0f / cos_lat[j] : 1.0f);
      grid_to_spec((const vf8(*)[NLON])g[v], s[v]);
    }
    vor_div_from_winds((const vf8(*)[2])s[0], (const vf8(*)[2])s[1], s[4], s[5]);
    for (int k = 0; k < NSPEC; k++) if (spec_l[k] > TRUNC) for (int v = 0; v < 6; v++) s[v][k][0] = s[v][k][1] = (vf8){0};
    fwrite(s[4], sizeof(Spec), 1, o); fwrite(s[5], sizeof(Spec), 1, o);
    fwrite(s[2], sizeof(Spec), 1, o); fwrite(s[3], sizeof(Spec), 1, o);
  }
  return fclose(o);
}
