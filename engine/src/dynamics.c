/*
 * The moving air: vorticity, divergence, temperature, humidity and surface
 * pressure on eight sigma levels, stepped forward with a leapfrog scheme.
 * Gravity waves are treated implicitly so the step can be 30 minutes.
 */
#include "engine.h"
#include <math.h>
#include <string.h>

/* Level edges as a fraction of surface pressure. The mid-points sit near
   25, 95, 200, 340, 510, 685, 835 and 950 hPa. */
float sig_half[NLEV + 1] = {0.00f, 0.05f, 0.14f, 0.26f, 0.42f,
                            0.60f, 0.77f, 0.90f, 1.00f};
float sig_full[NLEV], dsig[NLEV], sig_log[NLEV], w_down[NLEV];

State state;
Spec fix[FIX_MONTHS][4], fix_now[4];
double model_day;
int step_count;
Grid g_u, g_v, g_t, g_q;
Map g_lnps;

void pressure_block(const float ps[NSPEC][2], Spec out);

/* previous step's grid values: the physics is lagged for stability */
static Grid p_u, p_v, p_t, p_q;
static Map p_lnps;

/* ---- fixed parameters ---- */
static const double GAMMA = 0.006;           /* reference lapse rate, K/m   */
static const double T_REF0 = 288.0;
static const float ROBERT = 0.05f, WILLIAMS = 0.53f;
static const double IMPLICIT = 0.5;

static float t_ref[NLEV];
static double hyd[NLEV][NLEV];               /* geopotential from T         */
static double lin[NLEV][NLEV];               /* dT/dt from divergence       */
static vf8 hyd_col[NLEV], lin_col[NLEV];     /* the same, column by column  */
static vf8 imp_col[TRUNC + 2][NLEV];         /* inverse of the implicit op  */
static vf8 v_rtref, v_dsig;
static double implicit_dt = -1.0;
static float lapse_fix[NLEV];

/* ---- diffusion ---- */
static float damp[NSPEC], damp_top[NSPEC];
static float t_corr_h[NSPEC][2], q_corr_h[NSPEC][2];
static vf8 t_corr_v, q_corr_v;
static float phis_spec[NSPEC][2];

static float hsum(vf8 a) {
  float s = 0;
  for (int k = 0; k < NLEV; k++) s += a[k];
  return s;
}

static void map_to_spec(const Map f, float out[NSPEC][2]) {
  static Grid g;
  static Spec s;
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++) g[j][i] = (vf8){f[j][i], 0, 0, 0, 0, 0, 0, 0};
  grid_to_spec((const vf8(*)[NLON])g, s);
  for (int k = 0; k < NSPEC; k++)
    for (int c = 0; c < 2; c++) out[k][c] = spec_l[k] > TRUNC ? 0.0f : s[k][c][0];
}

/* Saturation specific humidity in g/kg, used for the reference profile. */
static double qsat_ref(double t, double p_rel) {
  const double e = t >= 273.16 ? 6.108e-3 * exp(17.269 * (t - 273.16) / (t - 35.86))
                               : 6.108e-3 * exp(21.875 * (t - 273.16) / (t - 7.66));
  return 622.0 * e / (p_rel - 0.378 * e);
}

static void linear_t(const double d[NLEV], double out[NLEV]) {
  double dbar = 0, sd[NLEV + 1];
  for (int k = 0; k < NLEV; k++) dbar += dsig[k] * d[k];
  sd[0] = 0;
  for (int k = 0; k < NLEV; k++) sd[k + 1] = sd[k] - dsig[k] * (d[k] - dbar);
  sd[NLEV] = 0;
  for (int k = 0; k < NLEV; k++) {
    const double up = k > 0 ? sd[k] * (t_ref[k] - t_ref[k - 1]) : 0;
    const double dn = k < NLEV - 1 ? sd[k + 1] * (t_ref[k + 1] - t_ref[k]) : 0;
    out[k] = -(up + dn) / (2 * dsig[k]) +
             KAPPA * t_ref[k] * ((sd[k] + sd[k + 1]) / (2 * sig_full[k]) - dbar);
  }
}

static void invert(double a[NLEV][NLEV], double b[NLEV][NLEV]) {
  for (int i = 0; i < NLEV; i++)
    for (int j = 0; j < NLEV; j++) b[i][j] = i == j;
  for (int c = 0; c < NLEV; c++) {
    int p = c;
    for (int r = c + 1; r < NLEV; r++)
      if (fabs(a[r][c]) > fabs(a[p][c])) p = r;
    for (int j = 0; j < NLEV; j++) {
      double x = a[c][j]; a[c][j] = a[p][j]; a[p][j] = x;
      x = b[c][j]; b[c][j] = b[p][j]; b[p][j] = x;
    }
    const double d = 1.0 / a[c][c];
    for (int j = 0; j < NLEV; j++) { a[c][j] *= d; b[c][j] *= d; }
    for (int r = 0; r < NLEV; r++) {
      if (r == c) continue;
      const double f = a[r][c];
      for (int j = 0; j < NLEV; j++) { a[r][j] -= f * a[c][j]; b[r][j] -= f * b[c][j]; }
    }
  }
}

/* Solve D+ analytically for every wavenumber once per change of step. */
static void implicit_setup(double dt) {
  if (dt == implicit_dt) return;
  implicit_dt = dt;
  const double xi = IMPLICIT * dt;
  for (int l = 0; l <= TRUNC + 1; l++) {
    const double lam = l * (l + 1.0) / (EARTH_RADIUS * EARTH_RADIUS);
    double a[NLEV][NLEV], b[NLEV][NLEV];
    for (int i = 0; i < NLEV; i++)
      for (int j = 0; j < NLEV; j++) {
        double hl = 0;
        for (int k = 0; k < NLEV; k++) hl += hyd[i][k] * lin[k][j];
        a[i][j] = (i == j) + xi * xi * lam * (RGAS * t_ref[i] * dsig[j] - hl);
      }
    invert(a, b);
    for (int j = 0; j < NLEV; j++)
      for (int i = 0; i < NLEV; i++) imp_col[l][j][i] = (float)b[i][j];
  }
}

static inline vf8 matvec(const vf8 col[NLEV], vf8 x) {
  vf8 y = col[0] * x[0];
  for (int k = 1; k < NLEV; k++) y += col[k] * x[k];
  return y;
}

void dynamics_init(void) {
  for (int k = 0; k < NLEV; k++) {
    dsig[k] = sig_half[k + 1] - sig_half[k];
    sig_full[k] = 0.5f * (sig_half[k + 1] + sig_half[k]);
    sig_log[k] = logf(sig_full[k]);
    v_dsig[k] = dsig[k];
  }
  for (int k = 0; k < NLEV - 1; k++)
    w_down[k] = (logf(sig_half[k + 1]) - sig_log[k]) / (sig_log[k + 1] - sig_log[k]);
  w_down[NLEV - 1] = (logf(0.99f) - sig_log[NLEV - 1]) / (sig_log[NLEV - 1] - sig_log[NLEV - 2]);

  const double rgam = RGAS * GAMMA / GRAV;
  for (int k = 0; k < NLEV; k++) {
    t_ref[k] = (float)(T_REF0 * pow(fmax(0.2, sig_full[k]), rgam));
    v_rtref[k] = (float)(RGAS * t_ref[k]);
  }

  /* hydrostatic matrix: phi_k - phi_surface = sum_j hyd[k][j] T_j */
  memset(hyd, 0, sizeof hyd);
  for (int k = NLEV - 1; k >= 0; k--) {
    if (k < NLEV - 1) {
      for (int j = 0; j < NLEV; j++) hyd[k][j] = hyd[k + 1][j];
      hyd[k][k + 1] += RGAS * log(sig_full[k + 1] / sig_half[k + 1]);
    }
    hyd[k][k] += RGAS * log(sig_half[k + 1] / sig_full[k]);
  }
  for (int k = 0; k < NLEV; k++) {
    lapse_fix[k] = 0;
    if (k > 0 && k < NLEV - 1)
      lapse_fix[k] = (float)(0.5 * RGAS * log(sig_half[k + 1] / sig_full[k]) *
                             log(sig_half[k + 1] / sig_full[k]) /
                             log(sig_full[k + 1] / sig_full[k - 1]));
  }
  for (int j = 0; j < NLEV; j++) {
    double d[NLEV] = {0}, r[NLEV];
    d[j] = 1;
    linear_t(d, r);
    for (int k = 0; k < NLEV; k++) lin[k][j] = r[k];
  }
  for (int j = 0; j < NLEV; j++)
    for (int k = 0; k < NLEV; k++) {
      hyd_col[j][k] = (float)hyd[k][j];
      lin_col[j][k] = (float)lin[k][j];
    }

  /* scale-selective diffusion: 2.4 h at the smallest wave, power 8 */
  for (int s = 0; s < NSPEC; s++) {
    const double e = spec_l[s] * (spec_l[s] + 1.0) / (TRUNC * (TRUNC + 1.0));
    damp[s] = (float)(pow(e, 4) / (2.4 * 3600));
    damp_top[s] = (float)(e / (12.0 * 3600));
  }

  /* mountains: keep diffusion from smearing warm valley air up the slopes */
  map_to_spec((const float(*)[NLON])phis, phis_spec);
  Map h;
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++) h[j][i] = (float)(GAMMA / GRAV * phis[j][i]);
  map_to_spec((const float(*)[NLON])h, t_corr_h);
  for (int j = 0; j < NLAT; j++) {
    const double sl = sin_lat[j], t0 = T_REF0 + 12.0 - 42.0 * sl * sl; /* annual mean */
    for (int i = 0; i < NLON; i++) {
      const double dt = GAMMA / GRAV * phis[j][i], ts = t0 - dt;
      const double p = pow(ts / t0, 1.0 / rgam);
      h[j][i] = (float)(0.7 * (qsat_ref(t0, 1.0) - qsat_ref(ts, p)));
    }
  }
  map_to_spec((const float(*)[NLON])h, q_corr_h);
  for (int k = 0; k < NLEV; k++) {
    t_corr_v[k] = k == 0 ? 0 : (float)pow(sig_full[k], rgam);
    q_corr_v[k] = k < 2 ? 0 : (float)pow(sig_full[k], 3.0);
  }
}

/* A resting, horizontally uniform atmosphere over the real mountains. */
void state_from_rest(void) {
  memset(&state, 0, sizeof state);
  static Grid g;
  static Spec s;
  Map lp;
  const double rgam = RGAS * GAMMA / GRAV;
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++) {
      const double ts = T_REF0 - GAMMA / GRAV * phis[j][i];
      lp[j][i] = (float)(log(1.013) + log(ts / T_REF0) / rgam);
      for (int k = 0; k < NLEV; k++) {
        const double t = ts * pow(sig_full[k], rgam);
        g[j][i][k] = (float)fmax(t, 216.0);
      }
    }
  grid_to_spec((const vf8(*)[NLON])g, s);
  memcpy(state.t[1], s, sizeof s);
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++) {
      const double ts = T_REF0 - GAMMA / GRAV * phis[j][i];
      for (int k = 0; k < NLEV; k++)
        g[j][i][k] = k < 2 ? 0 : (float)(0.7 * qsat_ref(ts, exp(lp[j][i])) * pow(sig_full[k], 3.0));
    }
  grid_to_spec((const vf8(*)[NLON])g, s);
  memcpy(state.q[1], s, sizeof s);
  map_to_spec((const float(*)[NLON])lp, state.ps[1]);
  for (int s2 = 0; s2 < NSPEC; s2++)
    if (spec_l[s2] > TRUNC)
      for (int c = 0; c < 2; c++) state.t[1][s2][c] = state.q[1][s2][c] = (vf8){0};
}

/* ------------------------------------------------------------- one step  */
static Spec s_ucos, s_vcos, s_press;
static Grid g_vor, g_div, g_press;
static Grid t_u, t_v, t_t, t_q, t_ke, t_tu, t_tv, t_qu, t_qv, t_ps;
static Spec d_vor, d_div, d_t, d_q, s_a, s_b, s_c, s_d;

/* Turn "eight levels per point" into "one row per level" and back, four
   points at a time. */
typedef float v4 __attribute__((vector_size(16), aligned(4), may_alias));

static inline void transpose4(v4 *a, v4 *b, v4 *c, v4 *d) {
  const v4 x = __builtin_shufflevector(*a, *b, 0, 4, 1, 5), y = __builtin_shufflevector(*a, *b, 2, 6, 3, 7);
  const v4 z = __builtin_shufflevector(*c, *d, 0, 4, 1, 5), w = __builtin_shufflevector(*c, *d, 2, 6, 3, 7);
  *a = __builtin_shufflevector(x, z, 0, 1, 4, 5);
  *b = __builtin_shufflevector(x, z, 2, 3, 6, 7);
  *c = __builtin_shufflevector(y, w, 0, 1, 4, 5);
  *d = __builtin_shufflevector(y, w, 2, 3, 6, 7);
}
static inline void unpack(const vf8 *restrict g, Row r) {
  for (int i = 0; i < NLON; i += 4)
    for (int h = 0; h < NLEV; h += 4) {
      const float *p = (const float *)(g + i) + h;
      v4 a = *(const v4 *)p, b = *(const v4 *)(p + 8), c = *(const v4 *)(p + 16), d = *(const v4 *)(p + 24);
      transpose4(&a, &b, &c, &d);
      *(v4 *)&r[h][i] = a; *(v4 *)&r[h + 1][i] = b; *(v4 *)&r[h + 2][i] = c; *(v4 *)&r[h + 3][i] = d;
    }
}
static inline void pack(const Row r, vf8 *restrict g) {
  for (int i = 0; i < NLON; i += 4)
    for (int h = 0; h < NLEV; h += 4) {
      v4 a = *(const v4 *)&r[h][i], b = *(const v4 *)&r[h + 1][i], c = *(const v4 *)&r[h + 2][i], d = *(const v4 *)&r[h + 3][i];
      transpose4(&a, &b, &c, &d);
      float *p = (float *)(g + i) + h;
      *(v4 *)p = a; *(v4 *)(p + 8) = b; *(v4 *)(p + 16) = c; *(v4 *)(p + 24) = d;
    }
}

static void grid_tendencies(int j) {
  Row u, v, t, q, vor, div, tp;
  Row du, dv, dtt, dq;
  float px[NLON], py[NLON], ub[NLON], vb[NLON], db[NLON], pt[NLON];
  float sd[NLEV + 1][NLON], sm[NLEV + 1][NLON];
  const float rc = 1.0f / cos_lat[j], f = coriolis[j];
  const float ra = (float)(1.0 / EARTH_RADIUS) * rc;
  const float R = (float)RGAS, kap = (float)KAPPA;

  unpack(g_u[j], u);
  unpack(g_v[j], v);
  unpack(g_t[j], t);
  unpack(g_q[j], q);
  unpack(g_vor[j], vor);
  unpack(g_div[j], div);
  for (int i = 0; i < NLON; i++) {
    px[i] = ra * g_press[j][i][1];
    py[i] = ra * g_press[j][i][2];
    ub[i] = vb[i] = db[i] = 0;
    sd[0][i] = sm[0][i] = 0;
  }
  for (int k = 0; k < NLEV; k++)
    for (int i = 0; i < NLON; i++) {
      ub[i] += dsig[k] * u[k][i];
      vb[i] += dsig[k] * v[k][i];
      db[i] += dsig[k] * div[k][i];
      tp[k][i] = t[k][i] - t_ref[k];
    }
  for (int i = 0; i < NLON; i++) pt[i] = -(ub[i] * px[i] + vb[i] * py[i]);

  Row adv;                                   /* (v - vbar) . grad(ln ps)    */
  for (int k = 0; k < NLEV; k++)
    for (int i = 0; i < NLON; i++) {
      adv[k][i] = (u[k][i] - ub[i]) * px[i] + (v[k][i] - vb[i]) * py[i];
      sd[k + 1][i] = sd[k][i] - dsig[k] * (adv[k][i] + div[k][i] - db[i]);
      sm[k + 1][i] = sm[k][i] - dsig[k] * adv[k][i];
    }
  for (int i = 0; i < NLON; i++) sd[NLEV][i] = sm[NLEV][i] = 0;

  /* vertical fluxes through each interface */
  float fu[NLEV + 1][NLON], fv[NLEV + 1][NLON], ft[NLEV + 1][NLON], fq[NLEV + 1][NLON];
  for (int i = 0; i < NLON; i++) {
    fu[0][i] = fv[0][i] = ft[0][i] = fq[0][i] = 0;
    fu[NLEV][i] = fv[NLEV][i] = ft[NLEV][i] = fq[NLEV][i] = 0;
  }
  for (int k = 1; k < NLEV; k++) {
    const float dtr = t_ref[k] - t_ref[k - 1], qon = k > 2 ? 1.0f : 0.0f;
    for (int i = 0; i < NLON; i++) {
      fu[k][i] = sd[k][i] * (u[k][i] - u[k - 1][i]);
      fv[k][i] = sd[k][i] * (v[k][i] - v[k - 1][i]);
      ft[k][i] = sd[k][i] * (tp[k][i] - tp[k - 1][i]) + sm[k][i] * dtr;
      fq[k][i] = qon * sd[k][i] * (q[k][i] - q[k - 1][i]);
    }
  }
  for (int k = 0; k < NLEV; k++) {
    const float r2 = 0.5f / dsig[k], c = 0.5f * kap / sig_full[k], tr = t_ref[k];
    for (int i = 0; i < NLON; i++) {
      const float av = vor[k][i] + f;
      du[k][i] = v[k][i] * av - R * tp[k][i] * px[i] - r2 * (fu[k + 1][i] + fu[k][i]);
      dv[k][i] = -u[k][i] * av - R * tp[k][i] * py[i] - r2 * (fv[k + 1][i] + fv[k][i]);
      dtt[k][i] = tp[k][i] * div[k][i] - r2 * (ft[k + 1][i] + ft[k][i]) +
                  c * (tp[k][i] * (sd[k + 1][i] + sd[k][i]) + tr * (sm[k + 1][i] + sm[k][i])) +
                  kap * (t[k][i] * adv[k][i] - tp[k][i] * db[i]);
      dq[k][i] = q[k][i] * div[k][i] - r2 * (fq[k + 1][i] + fq[k][i]);
    }
  }

  /* rain, sun, clouds, surface: evaluated on the previous step */
  Row lu, lv, lt, lq;
  unpack(p_u[j], lu);
  unpack(p_v[j], lv);
  unpack(p_t[j], lt);
  unpack(p_q[j], lq);
  physics_row(j, (const float(*)[NLON])lu, (const float(*)[NLON])lv,
              (const float(*)[NLON])lt, (const float(*)[NLON])lq, p_lnps[j],
              du, dv, dtt, dq);

  /* divide winds and fluxes by cos(lat), ready for vor_div_from_winds */
  Row a, b, e, tu, tv, qu, qv;
  for (int k = 0; k < NLEV; k++)
    for (int i = 0; i < NLON; i++) {
      a[k][i] = du[k][i] * rc;
      b[k][i] = dv[k][i] * rc;
      e[k][i] = 0.5f * (u[k][i] * u[k][i] + v[k][i] * v[k][i]);
      tu[k][i] = u[k][i] * tp[k][i] * rc;
      tv[k][i] = v[k][i] * tp[k][i] * rc;
      qu[k][i] = u[k][i] * q[k][i] * rc;
      qv[k][i] = v[k][i] * q[k][i] * rc;
    }
  pack((const float(*)[NLON])a, t_u[j]);
  pack((const float(*)[NLON])b, t_v[j]);
  pack((const float(*)[NLON])e, t_ke[j]);
  pack((const float(*)[NLON])dtt, t_t[j]);
  pack((const float(*)[NLON])dq, t_q[j]);
  pack((const float(*)[NLON])tu, t_tu[j]);
  pack((const float(*)[NLON])tv, t_tv[j]);
  pack((const float(*)[NLON])qu, t_qu[j]);
  pack((const float(*)[NLON])qv, t_qv[j]);
  for (int i = 0; i < NLON; i++) t_ps[j][i] = (vf8){pt[i], 0, 0, 0, 0, 0, 0, 0};
}

#define CG(x) ((const vf8(*)[NLON])(x))
#define CS(x) ((const vf8(*)[2])(x))

/* Fill g_* with the grid values of state time level n. */
static void to_grid(int n) {
  winds_from_vor_div(CS(state.vor[n]), CS(state.div[n]), s_ucos, s_vcos);
  spec_to_grid(CS(s_ucos), g_u);
  spec_to_grid(CS(s_vcos), g_v);
  spec_to_grid(CS(state.vor[n]), g_vor);
  spec_to_grid(CS(state.div[n]), g_div);
  spec_to_grid(CS(state.t[n]), g_t);
  spec_to_grid(CS(state.q[n]), g_q);
  pressure_block((const float(*)[2])state.ps[n], s_press);
  spec_to_grid(CS(s_press), g_press);
  for (int j = 0; j < NLAT; j++) {
    const float rc = 1.0f / cos_lat[j];
    for (int i = 0; i < NLON; i++) {
      g_u[j][i] *= rc;
      g_v[j][i] *= rc;
      g_lnps[j][i] = g_press[j][i][0];
    }
  }
}

/* X(new) = X[0] + dt * F(X[source]). "keep" is the level that becomes the
   next X[0]: 0 for the two starting steps, 1 for the leapfrog. */
static void advance(double dt, int source, int keep, float filter) {
  to_grid(source);
  if (source == 0) {
    memcpy(p_u, g_u, sizeof p_u);
    memcpy(p_v, g_v, sizeof p_v);
    memcpy(p_t, g_t, sizeof p_t);
    memcpy(p_q, g_q, sizeof p_q);
    memcpy(p_lnps, g_lnps, sizeof p_lnps);
  }
  for (int j = 0; j < NLAT; j++) grid_tendencies(j);
  memcpy(p_u, g_u, sizeof p_u);
  memcpy(p_v, g_v, sizeof p_v);
  memcpy(p_t, g_t, sizeof p_t);
  memcpy(p_q, g_q, sizeof p_q);
  memcpy(p_lnps, g_lnps, sizeof p_lnps);

  /* back to coefficients */
  grid_to_spec(CG(t_u), s_a);
  grid_to_spec(CG(t_v), s_b);
  vor_div_from_winds(CS(s_a), CS(s_b), d_vor, d_div);
  grid_to_spec(CG(t_tu), s_a);
  grid_to_spec(CG(t_tv), s_b);
  vor_div_from_winds(CS(s_a), CS(s_b), s_c, s_d);   /* s_d = div(v T')      */
  grid_to_spec(CG(t_t), d_t);
  for (int s = 0; s < NSPEC; s++)
    for (int c = 0; c < 2; c++) d_t[s][c] -= s_d[s][c];
  grid_to_spec(CG(t_qu), s_a);
  grid_to_spec(CG(t_qv), s_b);
  vor_div_from_winds(CS(s_a), CS(s_b), s_c, s_d);
  grid_to_spec(CG(t_q), d_q);
  for (int s = 0; s < NSPEC; s++)
    for (int c = 0; c < 2; c++) d_q[s][c] -= s_d[s][c];
  grid_to_spec(CG(t_ke), s_a);
  grid_to_spec(CG(t_ps), s_b);

  implicit_setup(dt);
  const float xi = (float)(IMPLICIT * dt), fdt = (float)dt;
  const float drag_top = 1.0f / (30 * 24 * 3600.0f);   /* 30 days, zonal mean */

  for (int s = 0; s < NSPEC; s++) {
    const int l = spec_l[s], m = spec_m[s];
    if (l > TRUNC) continue;
    const float lam = (float)(l * (l + 1.0) / (EARTH_RADIUS * EARTH_RADIUS));
    const float d1 = 1.0f / (1.0f + damp[s] * fdt), d2 = damp[s];
    for (int c = 0; c < 2; c++) {
      if (m == 0 && c == 1) continue;                    /* always real      */
      const vf8 t0 = state.t[0][s][c], dv0 = state.div[0][s][c];
      const float p0 = state.ps[0][s][c];

      vf8 phi = matvec(hyd_col, t0) + phis_spec[s][c];
      if (m == 0)
        for (int k = 1; k < NLEV - 1; k++) phi[k] += lapse_fix[k] * (t0[k + 1] - t0[k - 1]);

      vf8 gd = d_div[s][c] + fix_now[1][s][c] + lam * (s_a[s][c] + phi + v_rtref * p0);
      vf8 gt = d_t[s][c] + fix_now[2][s][c] + matvec(lin_col, dv0);
      float gp = s_b[s][c][0] - hsum(v_dsig * dv0);
      if (l == 0) gp = 0;                                /* mass is constant */

      gd = matvec(imp_col[l], gd + (xi * lam) * (matvec(hyd_col, gt) + v_rtref * gp));
      gt += xi * matvec(lin_col, gd);
      gp -= xi * hsum(v_dsig * gd);
      if (l == 0) { gd = (vf8){0}; gp = 0; }

      vf8 gz = d_vor[s][c] + fix_now[0][s][c], gq = d_q[s][c] + fix_now[3][s][c];
      /* diffusion along the smoothest available surface */
      gz = (gz - d2 * state.vor[0][s][c]) * d1;
      gd = (gd - d2 * dv0) * d1;
      gt = (gt - d2 * (t0 + t_corr_h[s][c] * t_corr_v)) * d1;
      gq = (gq - d2 * (state.q[0][s][c] + q_corr_h[s][c] * q_corr_v)) * d1;
      /* a sponge in the top layer */
      const float e2 = damp_top[s], e1 = 1.0f / (1.0f + e2 * fdt);
      if (m == 0) {
        gz[0] -= drag_top * state.vor[0][s][c][0];
        gd[0] -= drag_top * dv0[0];
      }
      gz[0] = (gz[0] - e2 * state.vor[0][s][c][0]) * e1;
      gd[0] = (gd[0] - e2 * dv0[0]) * e1;
      gt[0] = (gt[0] - e2 * t0[0]) * e1;

      /* leapfrog with the Robert-Asselin-Williams filter */
      const float wa = filter * WILLIAMS, wb = filter * (1 - WILLIAMS);
#define LEAP(X, G)                                                         \
  {                                                                        \
    const vf8 old = X[0][s][c], cur = X[keep][s][c], new = old + fdt * G;   \
    const vf8 curve = old - 2.0f * cur + new;                              \
    X[0][s][c] = cur + wa * curve;                                         \
    X[1][s][c] = new - wb * curve;                                         \
  }
      LEAP(state.vor, gz)
      LEAP(state.div, gd)
      LEAP(state.t, gt)
      LEAP(state.q, gq)
      const float cur = state.ps[keep][s][c], new = p0 + fdt * gp;
      const float curve = p0 - 2.0f * cur + new;
      state.ps[0][s][c] = cur + wa * curve;
      state.ps[1][s][c] = new - wb * curve;
    }
  }
}

static const double DT = 86400.0 / STEPS_PER_DAY;

static void fix_update(void) {
  int a, b;
  float w;
  month_weights(&a, &b, &w);
  const vf8 *x = &fix[a][0][0][0], *y = &fix[b][0][0][0];
  vf8 *out = &fix_now[0][0][0];
  for (int n = 0; n < 4 * NSPEC * 2; n++) out[n] = x[n] + w * (y[n] - x[n]);
}

static void tick(void) {
  step_count++;
  model_day += 1.0 / STEPS_PER_DAY;
  if (step_count % STEPS_PER_DAY == 0) {
    surface_update();
    physics_daily();
    fix_update();
  }
}

/* Start from time level [1] alone: half a forward step, then one centred. */
void model_begin(void) {
  memcpy(state.vor[0], state.vor[1], sizeof(Spec));
  memcpy(state.div[0], state.div[1], sizeof(Spec));
  memcpy(state.t[0], state.t[1], sizeof(Spec));
  memcpy(state.q[0], state.q[1], sizeof(Spec));
  memcpy(state.ps[0], state.ps[1], sizeof state.ps[1]);
  step_count = 0;
  surface_update();
  physics_daily();
  fix_update();
  advance(0.5 * DT, 0, 0, 0.0f);
  advance(DT, 1, 0, 0.0f);
  tick();
}

void model_step(void) {
  advance(2 * DT, 1, 1, ROBERT);
  tick();
}
