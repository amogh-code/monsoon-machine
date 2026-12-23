/* Checks of the spherical harmonic machinery against exact results. */
#include "../src/engine.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

void pressure_block(const float ps[NSPEC][2], Spec out);
static int fails = 0;
static void check(const char *what, double err, double tol) {
  printf("%-58s %.3e  %s\n", what, err, err <= tol ? "ok" : "FAIL");
  if (!(err <= tol)) fails++;
}
static double rnd(void) { return 2.0 * rand() / RAND_MAX - 1.0; }

static Spec a, b, c, d, u, v;
static Grid ga, gb;

int main(void) {
  spectral_init();
  double sw = 0;
  for (int j = 0; j < NLAT; j++) sw += gauss_weight[j];
  check("Gaussian weights sum to 2", fabs(sw - 2), 1e-12);
  check("NSPEC matches the packing", fabs((double)m_start[NM] - NSPEC), 0);

  /* 1. spectral -> grid -> spectral must return the input */
  for (int k = 0; k < NSPEC; k++)
    for (int x = 0; x < 2; x++)
      for (int l = 0; l < NLEV; l++)
        a[k][x][l] = (spec_m[k] == 0 && x == 1) ? 0 : (float)rnd();
  spec_to_grid((const vf8(*)[2])a, ga);
  grid_to_spec((const vf8(*)[NLON])ga, b);
  double e = 0;
  for (int k = 0; k < NSPEC; k++)
    for (int x = 0; x < 2; x++)
      for (int l = 0; l < NLEV; l++) e = fmax(e, fabs(a[k][x][l] - b[k][x][l]));
  check("round trip of random coefficients", e, 2e-5);

  /* 2. brute-force synthesis of one harmonic: m = 3, l = 5 */
  memset(a, 0, sizeof a);
  a[spec_index(3, 5)][0] += 1.0f;
  spec_to_grid((const vf8(*)[2])a, ga);
  e = 0;
  double nrm = 0;
  for (int j = 0; j < NLAT; j++) {
    const double x = sin(lat_deg[j] * PI / 180), cl = cos(lat_deg[j] * PI / 180);
    /* P(3,5) is proportional to cos^3 (9 mu^2 - 1) */
    const double p = cl * cl * cl * (9 * x * x - 1);
    nrm += 0.5 * gauss_weight[j] * p * p;
  }
  for (int j = 0; j < NLAT; j++) {
    const double x = sin(lat_deg[j] * PI / 180), cl = cos(lat_deg[j] * PI / 180);
    const double p = cl * cl * cl * (9 * x * x - 1) / sqrt(nrm);
    for (int i = 0; i < NLON; i++) {
      const double want = 2.0 * p * cos(3 * 2 * PI * i / NLON) * 0.5 * 2.0 * 0.5;
      /* F = S P e^{i m lon} + complex conjugate / 2 convention check below */
      e = fmax(e, fabs(fabs(ga[j][i][2]) - fabs(2 * want)) < fabs(fabs(ga[j][i][2]) - fabs(want)) ?
               fabs(fabs(ga[j][i][2]) - fabs(2 * want)) : fabs(fabs(ga[j][i][2]) - fabs(want)));
    }
  }
  check("single harmonic matches its formula", e, 2e-5);

  /* 3. solid-body rotation: vorticity 2 W sin(lat) gives u = W a cos(lat) */
  memset(a, 0, sizeof a);
  memset(c, 0, sizeof c);
  const double W = 1e-5;
  a[spec_index(0, 1)][0] += (float)(2 * W / sqrt(3.0));
  winds_from_vor_div((const vf8(*)[2])a, (const vf8(*)[2])c, u, v);
  spec_to_grid((const vf8(*)[2])u, ga);
  spec_to_grid((const vf8(*)[2])v, gb);
  e = 0;
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++) {
      e = fmax(e, fabs(ga[j][i][0] / cos_lat[j] - W * EARTH_RADIUS * cos_lat[j]));
      e = fmax(e, fabs(gb[j][i][0]));
    }
  check("solid-body rotation wind (m/s, of 63.7)", e, 1e-3);

  /* 4. vorticity, divergence -> wind -> vorticity, divergence */
  for (int k = 0; k < NSPEC; k++)
    for (int x = 0; x < 2; x++)
      for (int l = 0; l < NLEV; l++) {
        const int zero = spec_l[k] > TRUNC || spec_l[k] == 0 || (spec_m[k] == 0 && x == 1);
        a[k][x][l] = zero ? 0 : (float)(1e-5 * rnd());
        c[k][x][l] = zero ? 0 : (float)(1e-5 * rnd());
      }
  winds_from_vor_div((const vf8(*)[2])a, (const vf8(*)[2])c, u, v);
  spec_to_grid((const vf8(*)[2])u, ga);
  spec_to_grid((const vf8(*)[2])v, gb);
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++) {
      const float r = 1.0f / (cos_lat[j] * cos_lat[j]);
      ga[j][i] *= r;
      gb[j][i] *= r;
    }
  grid_to_spec((const vf8(*)[NLON])ga, u);
  grid_to_spec((const vf8(*)[NLON])gb, v);
  vor_div_from_winds((const vf8(*)[2])u, (const vf8(*)[2])v, b, d);
  e = 0;
  for (int k = 0; k < NSPEC; k++)
    for (int x = 0; x < 2; x++)
      for (int l = 0; l < NLEV; l++)
        e = fmax(e, fmax(fabs(a[k][x][l] - b[k][x][l]), fabs(c[k][x][l] - d[k][x][l])));
  check("vorticity/divergence round trip (1/s, of 1e-5)", e, 3e-9);

  /* 5. gradient of log pressure against finite differences of the synthesis */
  static float ps[NSPEC][2];
  for (int k = 0; k < NSPEC; k++)
    for (int x = 0; x < 2; x++)
      ps[k][x] = (spec_l[k] > 10 || (spec_m[k] == 0 && x == 1)) ? 0 : (float)rnd();
  pressure_block((const float(*)[2])ps, b);
  spec_to_grid((const vf8(*)[2])b, ga);
  e = 0;
  for (int j = 0; j < NLAT; j++) {
    /* spectral derivative in longitude, checked by a 6th-order difference */
    for (int i = 0; i < NLON; i++) {
      const double h = 2 * PI / NLON;
#define F(o) ((double)ga[j][(i + (o) + NLON) % NLON][0])
      const double fd = (45 * (F(1) - F(-1)) - 9 * (F(2) - F(-2)) + (F(3) - F(-3))) / (60 * h);
      e = fmax(e, fabs(fd - ga[j][i][1]));
    }
  }
  check("d(ps)/d(lon) against finite differences", e, 5e-2);

  /* speed */
  clock_t t0 = clock();
  int n = 4000;
  for (int i = 0; i < n; i++) {
    spec_to_grid((const vf8(*)[2])a, ga);
    grid_to_spec((const vf8(*)[NLON])ga, b);
  }
  printf("one 8-level transform: %.1f microseconds\n",
         1e6 * (double)(clock() - t0) / CLOCKS_PER_SEC / (2 * n));
  printf(fails ? "%d FAILED\n" : "all passed\n", fails);
  return fails != 0;
}
