/*
 * One rainy season (or any stretch of days), started from a saved state.
 *
 *   season bc=FILE out=FILE [init=FILE] [save=FILE] [fix=FILE] [sst=FILE:K]
 *          [day=90] [days=183] [seed=0] [PARAMETER=VALUE ...]
 *
 * Writes one record per calendar month: month, steps, then NMAP maps, then
 * the mean vorticity, divergence, temperature and humidity coefficients.
 */
#include "../src/engine.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define NMAP 12
static Map *const maps[NMAP] = {&acc_rain, &acc_u850, &acc_v850, &acc_u200, &acc_v200, &acc_t850,
                                &acc_q850, &acc_olr,  &acc_cloud, &acc_lnps, &acc_evap, &acc_ts};
static Spec mean[4];
static int mean_n;
static float sst_year[12][NLAT][NLON];
static int have_sst;

static FILE *need(const char *name, const char *mode) {
  FILE *f = fopen(name, mode);
  if (!f) { fprintf(stderr, "cannot open %s\n", name); exit(1); }
  return f;
}

static void mean_reset(void) { memset(mean, 0, sizeof mean); mean_n = 0; }
static void mean_add(void) {
  const Spec *src[4] = {&state.vor[1], &state.div[1], &state.t[1], &state.q[1]};
  for (int v = 0; v < 4; v++)
    for (int s = 0; s < NSPEC; s++)
      for (int c = 0; c < 2; c++) mean[v][s][c] += (*src[v])[s][c];
  mean_n++;
}

static unsigned long long rng = 88172645463325252ULL;
static float noise(void) {
  rng ^= rng << 13; rng ^= rng >> 7; rng ^= rng << 17;
  return (float)((rng >> 11) * (1.0 / 9007199254740992.0) - 0.5);
}

static void set_anomaly(void) {
  int a, b; float w;
  if (!have_sst) return;
  month_weights(&a, &b, &w);
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++)
      sst_anom[j][i] = sst_year[a][j][i] + w * (sst_year[b][j][i] - sst_year[a][j][i]);
}

int main(int argc, char **argv) {
  const char *bcf = 0, *outf = 0, *initf = 0, *savef = 0, *fixf = 0;
  double day = 90; int days = 183, save_doy = 90; long seed = 0;
  for (int k = 1; k < argc; k++) {
    char *eq = strchr(argv[k], '=');
    if (!eq) { fprintf(stderr, "bad argument %s\n", argv[k]); return 1; }
    *eq = 0; const char *key = argv[k], *val = eq + 1;
    if (!strcmp(key, "bc")) bcf = val;
    else if (!strcmp(key, "out")) outf = val;
    else if (!strcmp(key, "init")) initf = val;
    else if (!strcmp(key, "save")) savef = val;
    else if (!strcmp(key, "fix")) fixf = val;
    else if (!strcmp(key, "day")) day = atof(val);
    else if (!strcmp(key, "days")) days = atoi(val);
    else if (!strcmp(key, "save_day")) save_doy = atoi(val);
    else if (!strcmp(key, "seed")) seed = atol(val);
    else if (!strcmp(key, "sst")) {
      char name[512]; snprintf(name, sizeof name, "%s", val);
      char *colon = strrchr(name, ':'); long rec = 0;
      if (colon) { *colon = 0; rec = atol(colon + 1); }
      FILE *f = need(name, "rb");
      fseek(f, rec * (long)sizeof sst_year, SEEK_SET);
      if (fread(sst_year, sizeof sst_year, 1, f) != 1) { fprintf(stderr, "short sst file\n"); return 1; }
      fclose(f); have_sst = 1;
    } else if (!param_set(key, (float)atof(val))) { fprintf(stderr, "unknown setting %s\n", key); return 1; }
  }
  if (!bcf) return 1;
  FILE *f = need(bcf, "rb");
  if (fread(&bc, sizeof bc, 1, f) != 1) return 1;
  fclose(f);
  if (fixf) { f = need(fixf, "rb"); if (fread(fix, sizeof fix, 1, f) != 1) return 1; fclose(f); }
  spectral_init(); surface_init(); dynamics_init(); physics_init();
  model_day = day;
  static Map soil; int have_soil = 0;
  if (initf) {
    f = need(initf, "rb");
    size_t ok = fread(state.vor[1], sizeof(Spec), 1, f) + fread(state.div[1], sizeof(Spec), 1, f) +
                fread(state.t[1], sizeof(Spec), 1, f) + fread(state.q[1], sizeof(Spec), 1, f) +
                fread(state.ps[1], sizeof state.ps[1], 1, f) + fread(soil, sizeof soil, 1, f);
    fclose(f); if (ok != 6) return 1;
    have_soil = 1;
  } else state_from_rest();
  rng += 1000003ULL * (unsigned long long)seed;
  for (int k = 0; k < 20; k++) noise();
  if (seed)
    for (int s = 1; s < NSPEC; s++)
      if (spec_l[s] <= 12 && spec_m[s] > 0)
        for (int c = 0; c < 2; c++)
          for (int k = 2; k < NLEV; k++) state.t[1][s][c][k] += 0.1f * noise();
  set_anomaly();
  if (have_soil) { surface_update(); for (int j = 0; j < NLAT; j++) for (int i = 0; i < NLON; i++) soil_t_now[j][i] = soil_t_clim[j][i] + soil[j][i]; }
  model_begin();
  acc_reset(); mean_reset();
  FILE *out = outf ? need(outf, "wb") : 0;
  static const int ends[12] = {31, 59, 90, 120, 151, 181, 212, 243, 273, 304, 334, 365};
  int month = -1;
  for (int d = 0; d < days; d++) {
    const int doy = (int)fmod(model_day + 0.001, 365.0);
    int m = 0;
    while (doy >= ends[m]) m++;
    if (m != month) { month = m; acc_reset(); mean_reset(); }
    set_anomaly();
    for (int s = 0; s < STEPS_PER_DAY; s++) {
      model_step(); acc_add();
      if (s % 6 == 0) mean_add();
    }
    if (d % 5 == 0 || d == days - 1) {
      float umax = 0;
      for (int j = 0; j < NLAT; j++) for (int i = 0; i < NLON; i++) for (int k = 0; k < NLEV; k++) {
        const float a = fabsf(g_u[j][i][k]); if (!(a <= umax)) umax = a;
      }
      if (!(umax < 190)) { printf("BLEW UP day %d wind %g\n", d, umax); return 2; }
    }
    const int next = (int)fmod(model_day + 0.001, 365.0);
    if (out && (next == ends[m] % 365 || d == days - 1)) {
      const float head[2] = {(float)month, (float)acc_n};
      fwrite(head, 4, 2, out);
      for (int k = 0; k < NMAP; k++) {
        for (int j = 0; j < NLAT; j++) for (int i = 0; i < NLON; i++) (*maps[k])[j][i] /= (float)acc_n;
        fwrite(*maps[k], sizeof(Map), 1, out);
      }
      for (int v = 0; v < 4; v++) for (int s = 0; s < NSPEC; s++) for (int c = 0; c < 2; c++) mean[v][s][c] /= (float)mean_n;
      fwrite(mean, sizeof mean, 1, out);
    }
    if (savef && next == save_doy) {
      char name[600]; static int n; snprintf(name, sizeof name, "%s%02d.bin", savef, n++);
      FILE *g = need(name, "wb");
      fwrite(state.vor[1], sizeof(Spec), 1, g); fwrite(state.div[1], sizeof(Spec), 1, g);
      fwrite(state.t[1], sizeof(Spec), 1, g); fwrite(state.q[1], sizeof(Spec), 1, g);
      fwrite(state.ps[1], sizeof state.ps[1], 1, g);
      for (int j = 0; j < NLAT; j++) for (int i = 0; i < NLON; i++) soil[j][i] = soil_t_now[j][i] - soil_t_clim[j][i];
      fwrite(soil, sizeof soil, 1, g); fclose(g);
    }
  }
  if (out) fclose(out);
  return 0;
}
