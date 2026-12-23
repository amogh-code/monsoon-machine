/* Long free run with climatological oceans. Prints a daily health line and
   writes monthly means.   climate BOUNDARY OUT SPINUP_DAYS RUN_DAYS [START_DAY] */
#include "../src/engine.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static double gmean(const Map f) {
  double s = 0, w = 0;
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++) { s += gauss_weight[j] * f[j][i]; w += gauss_weight[j]; }
  return s / w;
}

int main(int argc, char **argv) {
  if (argc < 5) return 1;
  FILE *f = fopen(argv[1], "rb");
  if (!f || fread(&bc, sizeof bc, 1, f) != 1) { puts("no boundary file"); return 1; }
  fclose(f);
  const int spin = atoi(argv[3]), run = atoi(argv[4]);
  spectral_init();
  surface_init();
  dynamics_init();
  physics_init();
  state_from_rest();
  model_day = argc > 5 ? atof(argv[5]) : 0;
  model_begin();
  FILE *out = fopen(argv[2], "wb");
  acc_reset();
  int month = -1;
  static const int ends[12] = {31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365};
  for (int d = 0; d < spin + run; d++) {
    for (int s = 0; s < STEPS_PER_DAY; s++) {
      model_step();
      acc_add();
    }
    float umax = 0;
    int uj = 0, ui = 0, uk = 0;
    for (int j = 0; j < NLAT; j++)
      for (int i = 0; i < NLON; i++)
        for (int k = 0; k < NLEV; k++) {
          const float a = fabsf(g_u[j][i][k]);
          if (!(a <= umax)) { umax = a; uj = j; ui = i; uk = k; }
        }
    if (!(umax < 170)) {
      printf("BLEW UP on day %d: wind %g at lat %.1f lon %.1f level %d\n", d, umax,
             lat_deg[uj], ui * 3.75, uk);
      return 2;
    }
    if (d % 30 == 0)
      printf("day %5d  umax %5.1f  rain %.2f  evap %.2f  olr %.1f  ssr %.1f  cloud %.2f  t850 %.1f  tsfc %.1f lnps %.5f\n",
             d, umax, gmean((const float(*)[NLON])d_rain), gmean((const float(*)[NLON])d_evap),
             gmean((const float(*)[NLON])d_olr), gmean((const float(*)[NLON])d_ssr),
             gmean((const float(*)[NLON])d_cloud), gmean((const float(*)[NLON])acc_t850) / acc_n,
             gmean((const float(*)[NLON])d_tskin), gmean((const float(*)[NLON])g_lnps));
    fflush(stdout);
    const int doy = (int)fmod(model_day, 365.0);
    int m = 0;
    while (doy >= ends[m]) m++;
    if (m != month) {
      if (month >= 0 && d >= spin) {
        Map *all[12] = {&acc_rain, &acc_u850, &acc_v850, &acc_u200, &acc_v200, &acc_t850,
                        &acc_q850, &acc_olr, &acc_cloud, &acc_lnps, &acc_evap, &acc_ts};
        const float head[2] = {(float)month, (float)acc_n};
        fwrite(head, 4, 2, out);
        for (int k = 0; k < 12; k++) {
          for (int j = 0; j < NLAT; j++)
            for (int i = 0; i < NLON; i++) (*all[k])[j][i] /= (float)acc_n;
          fwrite(*all[k], sizeof(Map), 1, out);
        }
      }
      month = m;
      acc_reset();
    }
  }
  fclose(out);
  return 0;
}
