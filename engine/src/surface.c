/*
 * The lower boundary: the visitor's ocean, and a land surface whose
 * temperature responds to the sun and the rain-bearing clouds above it.
 */
#include "engine.h"
#include <math.h>
#include <string.h>

Boundary bc;
Map sst_anom;
Map phis;
Map sst_now, soil_t_now, soil_w_now, soil_t_clim;
Map albedo_l_now, albedo_s_now;

static int started;

/* Linear interpolation between the middles of neighbouring months. */
void month_weights(int *a, int *b, float *w) {
  static const double mid[14] = {-15.5, 15.5, 45.0, 74.5, 105.0, 135.5, 166.0,
                                 196.5, 227.5, 258.0, 288.5, 319.0, 349.5, 380.5};
  const double day = fmod(fmod(model_day, 365.0) + 365.0, 365.0);
  int m = 0;
  while (m < 12 && day >= mid[m + 1]) m++;
  *a = (m + 11) % 12;
  *b = m % 12;
  *w = (float)((day - mid[m]) / (mid[m + 1] - mid[m]));
}

static void blend(const Map src[12], int a, int b, float w, Map out) {
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++)
      out[j][i] = src[a][j][i] + w * (src[b][j][i] - src[a][j][i]);
}

void surface_init(void) {
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++) phis[j][i] = (float)(GRAV * bc.orography[j][i]);
  truncate_map(phis);
  started = 0;
}

void surface_restart(void) { started = 0; }

void surface_update(void) {
  int a, b;
  float w;
  Map clim_before;
  memcpy(clim_before, soil_t_clim, sizeof clim_before);
  month_weights(&a, &b, &w);
  blend((const float(*)[NLAT][NLON])bc.sst, a, b, w, sst_now);
  blend((const float(*)[NLAT][NLON])bc.soil_t, a, b, w, soil_t_clim);
  blend((const float(*)[NLAT][NLON])bc.soil_w, a, b, w, soil_w_now);
  blend((const float(*)[NLAT][NLON])bc.albedo_land, a, b, w, albedo_l_now);
  blend((const float(*)[NLAT][NLON])bc.albedo_sea, a, b, w, albedo_s_now);
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++) {
      sst_now[j][i] += sst_anom[j][i];
      /* land temperature = climatology + an anomaly the model predicts */
      soil_t_now[j][i] = started ? soil_t_now[j][i] + soil_t_clim[j][i] - clim_before[j][i]
                                 : soil_t_clim[j][i];
    }
  started = 1;
}

/* One metre of soil, storing the heat that flows in from the skin. */
void land_step(int j, const float *soil_flux, float dt) {
  const float rcap = dt / 2.5e6f;                 /* J per m2 per K          */
  const float relax = 1.0f / (1.0f + dt / (40.0f * 86400.0f));
  for (int i = 0; i < NLON; i++) {
    const float anom = soil_t_now[j][i] - soil_t_clim[j][i];
    soil_t_now[j][i] = soil_t_clim[j][i] + (anom + rcap * soil_flux[i]) * relax;
  }
}
