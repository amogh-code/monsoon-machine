/* The door between the page and the engine (WebAssembly build only). */
#include "engine.h"
#include <string.h>

#define API(name) __attribute__((export_name(#name))) name

static Map soil;                         /* soil temperature anomaly at the start */
static Map season_rain;                  /* summed since the last mm_begin        */
static int season_steps;
static Map frame[5];                     /* rain, u, v at 850 hPa, cloud, humidity */

float *API(mm_boundary)(void) { return (float *)&bc; }
float *API(mm_fix)(void) { return (float *)fix; }
float *API(mm_anomaly)(void) { return (float *)sst_anom; }
float *API(mm_soil)(void) { return (float *)soil; }
float *API(mm_season)(void) { return (float *)season_rain; }
float *API(mm_frame)(void) { return (float *)frame; }
int API(mm_season_steps)(void) { return season_steps; }
double API(mm_day)(void) { return model_day; }
float *API(mm_state)(int v) {
  switch (v) {
    case 0: return (float *)state.vor[1];
    case 1: return (float *)state.div[1];
    case 2: return (float *)state.t[1];
    case 3: return (float *)state.q[1];
    default: return (float *)state.ps[1];
  }
}

void API(mm_init)(void) {
  spectral_init();
  surface_init();
  dynamics_init();
  physics_init();
}

/* Start from the state in mm_state on a given day. A different seed nudges
   the air by less than a tenth of a degree: enough for different weather. */
void API(mm_begin)(double day, int seed) {
  unsigned x = 2463534242u ^ ((unsigned)seed * 2654435761u);
  if (seed)
    for (int s = 1; s < NSPEC; s++)
      if (spec_l[s] <= 12 && spec_m[s] > 0)
        for (int c = 0; c < 2; c++)
          for (int k = 2; k < NLEV; k++) {
            x ^= x << 13; x ^= x >> 17; x ^= x << 5;
            state.t[1][s][c][k] += 0.1f * ((float)x / 4294967296.0f - 0.5f);
          }
  model_day = day;
  surface_restart();
  surface_update();
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++) soil_t_now[j][i] = soil_t_clim[j][i] + soil[j][i];
  model_begin();
  memset(season_rain, 0, sizeof season_rain);
  season_steps = 0;
}

/* Move on by n half-hours; the frame holds their average. Returns 0 if the
   simulated wind ever becomes unphysical, so the page can start again. */
int API(mm_run)(int n) {
  memset(frame, 0, sizeof frame);
  const float r = 1.0f / n;
  for (int s = 0; s < n; s++) {
    model_step();
    for (int j = 0; j < NLAT; j++)
      for (int i = 0; i < NLON; i++) {
        season_rain[j][i] += d_rain[j][i];
        frame[0][j][i] += r * d_rain[j][i];
        frame[1][j][i] += r * g_u[j][i][6];
        frame[2][j][i] += r * g_v[j][i][6];
        frame[3][j][i] += r * d_cloud[j][i];
        frame[4][j][i] += r * g_q[j][i][5];
      }
    season_steps++;
  }
  float peak = 0;
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++)
      for (int k = 0; k < NLEV; k++) {
        const float a = g_u[j][i][k] < 0 ? -g_u[j][i][k] : g_u[j][i][k];
        if (!(a <= peak)) peak = a;
      }
  return peak < 190.0f;
}
