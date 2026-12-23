/* The mountains as the engine sees them: orography BOUNDARY OUT (m2/s2) */
#include "../src/engine.h"
#include <stdio.h>
int main(int argc, char **argv) {
  if (argc < 3) return 1;
  FILE *f = fopen(argv[1], "rb"), *o = fopen(argv[2], "wb");
  if (!f || !o || fread(&bc, sizeof bc, 1, f) != 1) return 1;
  spectral_init(); surface_init();
  fwrite(phis, sizeof phis, 1, o);
  return fclose(o);
}
