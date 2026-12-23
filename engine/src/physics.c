/*
 * Everything the air does besides flowing: it rains, clouds form, the sun
 * heats the ground, the air radiates to space, and the surface feeds heat
 * and moisture back in. One latitude circle at a time.
 *
 * Written from the published description of the ICTP model's column physics
 * (see engine.h). Humidity is in g/kg, so moisture fluxes are g/m2/s.
 */
#include "engine.h"
#include <math.h>
#include <string.h>

#define FOR_I for (int i = 0; i < NLON; i++)

/*
 * Every adjustable number in the column physics, in one place. The browser
 * build treats them as constants; the calibration tools (-DTUNE) may change
 * them by name.
 */
#define PARAMS(X)                                                             \
  /* convection: mass-flux scheme closed on boundary-layer moisture */        \
  X(CNV_PS_MIN, 0.8f) X(CNV_HOURS, 6.0f) X(CNV_RH_PBL, 0.9f)                  \
  X(CNV_RH_MID, 0.7f) X(CNV_ENTR_MAX, 0.5f) X(CNV_SECONDARY, 0.8f)            \
  X(CNV_Q_LIMIT, 5.0f)                                                        \
  /* large-scale condensation */                                              \
  X(LSC_HOURS, 4.0f) X(LSC_RH, 0.9f) X(LSC_RH_RANGE, 0.1f)                    \
  X(LSC_RH_PBL, 0.95f) X(LSC_Q_MAX, 10.0f)                                    \
  /* clouds */                                                                \
  X(CL_RH0, 0.30f) X(CL_RH1, 1.00f) X(CL_Q, 0.20f) X(CL_RAIN, 0.2f)           \
  X(CL_RAIN_MAX, 10.0f) X(CL_ST_MAX, 0.60f) X(CL_ST_LAND, 0.15f)              \
  X(CL_GSE0, 0.25f) X(CL_GSE1, 0.40f)                                         \
  /* sunlight */                                                              \
  X(SW_CONST, 342.0f) X(SW_ALB_CLOUD, 0.43f) X(SW_ALB_STRAT, 0.50f)           \
  X(SW_DRY, 0.033f) X(SW_AER, 0.033f) X(SW_WV1, 0.022f) X(SW_WV2, 15.0f)      \
  X(SW_CL1, 0.015f) X(SW_CL2, 0.15f) X(SW_OZONE, 0.020f)                      \
  /* heat radiation */                                                        \
  X(LW_WIN, 0.3f) X(LW_CO2, 6.0f) X(LW_WV1, 0.7f) X(LW_WV2, 50.0f)            \
  X(LW_CL1, 12.0f) X(LW_CL2, 0.6f) X(LW_DIRECT, 0.05f) X(LW_EMIS, 0.98f)      \
  /* surface */                                                               \
  X(SF_WIND, 0.95f) X(SF_CDL, 2.4e-3f) X(SF_CDS, 1.0e-3f)                     \
  X(SF_CHL, 1.2e-3f) X(SF_CHS, 0.9e-3f) X(SF_GUST, 5.0f)                      \
  X(SF_DAILY, 1.0e-2f) X(SF_DTHETA, 3.0f) X(SF_STAB, 0.67f)                   \
  X(SF_HDRAG, 2000.0f) X(SF_SKIN, 7.0f)                                       \
  /* boundary layer */                                                        \
  X(VD_SHALLOW_H, 6.0f) X(VD_MOIST_H, 24.0f) X(VD_DRY_H, 6.0f)                \
  X(VD_SHALLOW_RED, 0.5f) X(VD_RH_GRAD, 0.5f) X(VD_SE_GRAD, 0.1f)

#ifdef TUNE
#define X(name, value) static float name = value;
PARAMS(X)
#undef X
int param_set(const char *key, float value) {
#define X(name, v) if (!strcmp(key, #name)) { name = value; return 1; }
  PARAMS(X)
#undef X
  return 0;
}
#else
#define X(name, value) static const float name = value;
PARAMS(X)
#undef X
#endif

Map d_rain, d_cloud, d_evap, d_shf, d_olr, d_tskin, d_ssr;

static float entrain[NLEV];
static float to_t[NLEV], to_q[NLEV];         /* flux divergence -> tendency */
static float drag_mtn[NLAT][NLON];           /* extra drag over mountains   */
static float sun_top[NLAT], ozone_up[NLAT], ozone_low[NLAT], zenith[NLAT], polar[NLAT];

/* kept between shortwave calls */
static float heat_sw[NLAT][NLEV][NLON], ssr_net[NLAT][NLON], ssr_down[NLAT][NLON];
static float tau_lw[NLAT][4][NLEV][NLON], strat_c0[NLAT][NLON], strat_c1[NLAT][NLON];

static inline float clampf(float x, float a, float b) { return x < a ? a : x > b ? b : x; }
static inline float maxf(float a, float b) { return a > b ? a : b; }
static inline float minf(float a, float b) { return a < b ? a : b; }

/* exp() that a compiler can vectorise; relative error below 3e-7. */
static inline float fexp(float x) {
  x = clampf(x, -80.0f, 80.0f);
  const float z = x * 1.44269504088896341f;
  const int n = (int)(z + (z < 0 ? -0.5f : 0.5f));
  const float f = (x - (float)n * 0.693145751953125f) - (float)n * 1.42860682030941723e-6f;
  const float p = 1.0f + f * (1.0f + f * (0.5f + f * (1.6666666e-1f + f * (4.1666657e-2f +
                  f * (8.3334519e-3f + f * 1.3930436e-3f)))));
  union { int i; float f; } u;
  u.i = (n + 127) << 23;
  return p * u.f;
}

/* Saturation specific humidity, g/kg; p is pressure / P0. */
static inline float qsat(float t, float p) {
  const float warm = 17.269f * (t - 273.16f) / (t - 35.86f);
  const float cold = 21.875f * (t - 273.16f) / (t - 7.66f);
  const float e = 6.108e-3f * fexp(t >= 273.16f ? warm : cold);
  return 622.0f * e / (p - 0.378f * e);
}

/* Fraction of black-body emission in each longwave band. */
static inline void band_fractions(float t, float f[4]) {
  const float x = clampf(t, 200.0f, 320.0f), s = 1.0f - LW_DIRECT;
  f[1] = (0.148f - 3.0e-6f * (x - 247.0f) * (x - 247.0f)) * s;
  f[2] = (0.356f - 5.2e-6f * (x - 282.0f) * (x - 282.0f)) * s;
  f[3] = (0.314f + 1.0e-5f * (x - 315.0f) * (x - 315.0f)) * s;
  f[0] = s - (f[1] + f[2] + f[3]);
}

void physics_init(void) {
  float sum = 0;
  for (int k = 0; k < NLEV; k++) {
    const float x = maxf(0.0f, sig_full[k] - 0.5f);
    entrain[k] = (k > 0 && k < NLEV - 1) ? x * x : 0.0f;
    sum += entrain[k];
    to_q[k] = (float)(GRAV / (dsig[k] * P0));
    to_t[k] = (float)(to_q[k] / CP);
  }
  for (int k = 0; k < NLEV; k++) entrain[k] *= CNV_ENTR_MAX / sum;
  for (int j = 0; j < NLAT; j++)
    FOR_I drag_mtn[j][i] =
        1.0f + 0.5f * (1.0f - expf(-maxf(0.0f, phis[j][i] / (float)GRAV) / SF_HDRAG));
  memset(heat_sw, 0, sizeof heat_sw);
}

/* Daily-mean sunshine at the top of the atmosphere, and ozone. */
void physics_daily(void) {
  const double year = fmod(model_day, 365.0) / 365.0;
  const double a = 2.0 * PI * year;
  const double decl = 0.006918 - 0.399912 * cos(a) + 0.070257 * sin(a) -
                      0.006758 * cos(2 * a) + 0.000907 * sin(2 * a) -
                      0.002697 * cos(3 * a) + 0.001480 * sin(3 * a);
  const double dist = 1.000110 + 0.034221 * cos(a) + 0.001280 * sin(a) +
                      0.000719 * cos(2 * a) + 0.000077 * sin(2 * a);
  const double phase = 2.0 * PI * (year + 10.0 / 365.0);  /* 0 at the winter solstice */
  const double season = fmax(0.0, cos(phase)), sun_lat = -cos(phase) * 23.45 * PI / 180.0;
  for (int j = 0; j < NLAT; j++) {
    const double s = sin_lat[j], c = cos_lat[j];
    const double ch = -tan(decl) * s / c;
    const double h0 = ch <= -1 ? PI : ch >= 1 ? 0 : acos(ch);
    const double top = 4.0 * SW_CONST * dist / PI *
                       (h0 * s * sin(decl) + c * cos(decl) * sin(h0));
    sun_top[j] = (float)fmax(0.0, top);
    const double mu = 1.0 - (c * cos(sun_lat) + s * sin(sun_lat));
    zenith[j] = (float)(1.0 + mu * mu);
    ozone_up[j] = sun_top[j] * 0.5f * SW_OZONE * zenith[j];
    ozone_low[j] = sun_top[j] * zenith[j] * 0.4f * SW_OZONE *
                   (float)(1.0 + season * s + 1.8 * (1.5 * s * s - 0.5));
    polar[j] = maxf(6.0f - sun_top[j], 0.0f);
  }
}

/* ------------------------------------------------------------- the row   */
void physics_row(int j, const Row u, const Row v, const Row t, const Row q_in,
                 const float *lnps, Row du, Row dv, Row dtt, Row dq) {
  const float cp = (float)CP, lh = (float)LHC, R = (float)RGAS, p0g = (float)(P0 / GRAV);
  float ps[NLON], rps[NLON];
  Row q, phi, se, qs, rh, tt, qt;            /* tt, qt: physics tendencies  */

  FOR_I { ps[i] = fexp(lnps[i]); rps[i] = 1.0f / ps[i]; }
  for (int k = 0; k < NLEV; k++) FOR_I { q[k][i] = maxf(q_in[k][i], 0.0f); tt[k][i] = qt[k][i] = 0; }

  /* height of each level */
  {
    const float a = R * (sig_log[NLEV - 1] < 0 ? -sig_log[NLEV - 1] : 0);
    FOR_I phi[NLEV - 1][i] = phis[j][i] + a * t[NLEV - 1][i];
    for (int k = NLEV - 2; k >= 0; k--) {
      const float lh1 = logf(sig_half[k + 1]);
      const float b = R * (sig_log[k + 1] - lh1), c = R * (lh1 - sig_log[k]);
      FOR_I phi[k][i] = phi[k + 1][i] + b * t[k + 1][i] + c * t[k][i];
    }
    for (int k = 1; k < NLEV - 1; k++) {
      const float d = logf(sig_half[k + 1]) - sig_log[k];
      const float fix = 0.5f * R * d * d / (sig_log[k + 1] - sig_log[k - 1]);
      FOR_I phi[k][i] += fix * (t[k + 1][i] - t[k - 1][i]);
    }
  }
  for (int k = 0; k < NLEV; k++) {
    const float s = sig_full[k];
    FOR_I {
      se[k][i] = cp * t[k][i] + phi[k][i];
      qs[k][i] = qsat(t[k][i], s * ps[i]);
      rh[k][i] = q[k][i] / qs[k][i];
    }
  }

  /* ---- 1. towering clouds ------------------------------------------------ */
  float rain_c[NLON], base[NLON];
  int top[NLON];
  const int K = NLEV - 1;                    /* lowest level                */
  for (int i = 0; i < NLON; i++) {
    rain_c[i] = base[i] = 0;
    top[i] = NLEV;
    if (ps[i] <= CNV_PS_MIN) continue;
    const float mse0 = se[K][i] + lh * q[K][i];
    const float mse1 = minf(mse0, se[K - 1][i] + lh * q[K - 1][i]);
    const float mss0 = maxf(mse0, se[K][i] + lh * qs[K][i]);
    int top1 = K, top2 = K;
    float thr = 0;
    for (int k = K - 3; k >= 2; k--) {
      const float a = se[k][i] + lh * qs[k][i], b = se[k + 1][i] + lh * qs[k + 1][i];
      const float mss = a + w_down[k] * (b - a);
      if (mss0 > mss) top1 = k;              /* conditionally unstable up to here */
      if (mse1 > mss) { top2 = k; thr = mss; }
    }
    if (top1 >= K) continue;
    const float qt0 = CNV_RH_PBL * qs[K][i], qt1 = CNV_RH_PBL * qs[K - 1][i];
    float excess;
    if (top2 < K) excess = maxf(q[K][i] - qt0, (mse0 - thr) / lh);
    else if (q[K][i] > qt0 && q[K - 1][i] > qt1) excess = q[K][i] - qt0;
    else continue;
    top[i] = top1;

    /* cloud base */
    const float qmax = maxf(1.01f * q[K][i], qs[K][i]);
    float sb = se[K - 1][i] + w_down[K - 1] * (se[K][i] - se[K - 1][i]);
    float qb = minf(q[K - 1][i] + w_down[K - 1] * (q[K][i] - q[K - 1][i]), q[K][i]);
    const float fps = ps[i] * minf(1.0f, (ps[i] - CNV_PS_MIN) * 2.0f / (1.0f - CNV_PS_MIN));
    float fm = p0g * dsig[K] / (CNV_HOURS * 3600.0f) * fps * minf(CNV_Q_LIMIT, excess / (qmax - qb));
    const float cb = fm;
    base[i] = cb;
    float us = fm * se[K][i], uq = fm * qmax, ds = fm * sb, dqf = fm * qb;
    tt[K][i] = ds - us;
    qt[K][i] = dqf - uq;
    /* rising through the middle levels, drawing in air on the way */
    for (int k = K - 1; k > top1; k--) {
      tt[k][i] = us - ds;
      qt[k][i] = uq - dqf;
      const float en = entrain[k] * ps[i] * cb;
      fm += en;
      us += en * se[k][i];
      uq += en * q[k][i];
      sb = se[k - 1][i] + w_down[k - 1] * (se[k][i] - se[k - 1][i]);
      qb = q[k - 1][i] + w_down[k - 1] * (q[k][i] - q[k - 1][i]);
      ds = fm * sb;
      dqf = fm * qb;
      tt[k][i] += ds - us;
      qt[k][i] += dqf - uq;
      const float dry = CNV_RH_MID * qs[k][i] - q[k][i];
      if (dry > 0) {
        const float f2 = CNV_SECONDARY * cb * dry;
        qt[k][i] += f2;
        qt[K][i] -= f2;
      }
    }
    /* anvil: what cannot stay vapour falls as rain */
    const float qsb = qs[top1][i] + w_down[top1] * (qs[top1 + 1][i] - qs[top1][i]);
    rain_c[i] = maxf(uq - fm * qsb, 0.0f);
    tt[top1][i] = us - ds + lh * rain_c[i];
    qt[top1][i] = uq - dqf - rain_c[i];
  }
  for (int k = 1; k < NLEV; k++) FOR_I {
    tt[k][i] *= rps[i] * to_t[k];
    qt[k][i] *= rps[i] * to_q[k];
  }

  /* ---- 2. widespread rain where air is close to saturated ---------------- */
  float rain_l[NLON];
  FOR_I rain_l[i] = 0;
  {
    const float rt = 1.0f / (LSC_HOURS * 3600.0f), lcp = lh / cp;
    for (int k = 1; k < NLEV; k++) {
      const float s2 = sig_full[k] * sig_full[k];
      float ref = LSC_RH + LSC_RH_RANGE * (s2 - 1.0f);
      if (k == K) ref = maxf(ref, LSC_RH_PBL);
      const float cap = LSC_Q_MAX * s2 * rt, mass = dsig[k] * p0g;
      FOR_I {
        const float over = q[k][i] - ref * qs[k][i];
        const float rate = over > 0 ? over * rt : 0.0f;
        qt[k][i] -= rate;
        tt[k][i] += lcp * minf(rate, cap * ps[i] * ps[i]);
        rain_l[i] += mass * rate;
        top[i] = (over > 0 && k < top[i]) ? k : top[i];
      }
    }
    FOR_I rain_l[i] *= ps[i];
  }
  FOR_I d_rain[j][i] = 86.4f * (rain_c[i] + rain_l[i]);

  /* ---- 3. clouds and sunlight, every two hours ---------------------------- */
  const float *land = bc.land[j];
  if (step_count % SW_EVERY == 0) {
    float cloud[NLON], strat[NLON], qcl[NLON], fvis[NLON], fnir[NLON], ftop[NLON];
    int ctop[NLON];
    Row heat;
    float t1[NLEV][NLON], refl[NLEV][NLON];
    FOR_I {
      cloud[i] = maxf(rh[K - 1][i] - CL_RH0, 0.0f);
      ctop[i] = rh[K - 1][i] > CL_RH0 ? K - 1 : NLEV;
    }
    for (int k = 2; k < K - 1; k++) FOR_I {
      const float d = rh[k][i] - CL_RH0;
      const int yes = d > cloud[i] && q[k][i] > CL_Q;
      cloud[i] = yes ? d : cloud[i];
      ctop[i] = yes ? k : ctop[i];
    }
    FOR_I {
      const float r = minf(CL_RAIN_MAX, d_rain[j][i]);
      const float h = minf(1.0f, cloud[i] / (CL_RH1 - CL_RH0));
      cloud[i] = minf(1.0f, CL_RAIN * sqrtf(r) + h * h);
      ctop[i] = top[i] < ctop[i] ? top[i] : ctop[i];
      qcl[i] = q[K - 1][i];
      /* low decks where a warm lid sits on the boundary layer */
      const float g = (se[K - 1][i] - se[K][i]) / (phi[K - 1][i] - phi[K][i]);
      const float fs = clampf((g - CL_GSE0) / (CL_GSE1 - CL_GSE0), 0.0f, 1.0f);
      const float sea = fs * maxf(CL_ST_MAX - 1.2f * cloud[i], 0.0f);
      const float lnd = maxf(sea, CL_ST_LAND) * rh[K][i];
      strat[i] = sea + land[i] * (lnd - sea);
      d_cloud[j][i] = minf(1.0f, cloud[i] + strat[i] * (1.0f - cloud[i]));
    }

    /* transmission of the visible band and cloud reflection */
    for (int k = 0; k < NLEV; k++) {
      const float s = sig_full[k];
      const float dry = k == 0 ? SW_DRY : SW_DRY + SW_AER * s * s;
      FOR_I {
        const float path = ps[i] * zenith[j] * dsig[k];
        const float cl = (k >= ctop[i] && k < K && k > 0)
                             ? cloud[i] * minf(SW_CL2 * 1.0f, SW_CL1 * qcl[i]) : 0.0f;
        t1[k][i] = fexp(-path * (dry + (k == 0 ? 0.0f : SW_WV1 * q[k][i]) + cl));
        refl[k][i] = 0;
      }
    }
    FOR_I {
      if (ctop[i] < NLEV) refl[ctop[i]][i] = SW_ALB_CLOUD * cloud[i];
      refl[K][i] = SW_ALB_STRAT * strat[i];
      ftop[i] = sun_top[j];
      fvis[i] = 0.95f * sun_top[j];
      fnir[i] = 0.05f * sun_top[j];
    }
    for (int k = 0; k < NLEV; k++) FOR_I {
      const float oz = k == 0 ? ozone_up[j] * ps[i] : k == 1 ? ozone_low[j] * ps[i] : 0.0f;
      const float back = fvis[i] * (k >= 2 ? refl[k][i] : 0.0f);
      refl[k][i] = back;                     /* now a flux heading up        */
      const float in = fvis[i] - back;
      const float out = t1[k][i] * maxf(in - oz, 0.0f);
      heat[k][i] = in - out;
      fvis[i] = out;
    }
    for (int k = 1; k < NLEV; k++) FOR_I {
      const float out = fnir[i] * fexp(-ps[i] * zenith[j] * dsig[k] * SW_WV2 * q[k][i]);
      heat[k][i] += fnir[i] - out;
      fnir[i] = out;
    }
    const float *al = albedo_l_now[j], *as = albedo_s_now[j];
    FOR_I {
      const float alb = as[i] + land[i] * (al[i] - as[i]);
      ssr_down[j][i] = fvis[i] + fnir[i];
      fvis[i] *= alb;
      ssr_net[j][i] = ssr_down[j][i] - fvis[i];
    }
    for (int k = NLEV - 1; k >= 0; k--) FOR_I {
      const float out = t1[k][i] * fvis[i];
      heat[k][i] += fvis[i] - out;
      fvis[i] = out + refl[k][i];
    }
    for (int k = 0; k < NLEV; k++) FOR_I heat_sw[j][k][i] = heat[k][i] * rps[i] * to_t[k];

    /* longwave transmission, reused until the next call */
    for (int k = 0; k < NLEV; k++) FOR_I {
      const float dp = ps[i] * dsig[k];
      const int free_trop = k >= 2 && k < K;
      const float thin = LW_CL2 * cloud[i];
      const float cw = free_trop ? (k < ctop[i] ? thin : LW_CL1 * cloud[i]) : 0.0f;
      tau_lw[j][0][k][i] = fexp(-dp * (LW_WIN + cw));
      tau_lw[j][1][k][i] = fexp(-dp * LW_CO2);
      const float w1 = LW_WV1 * q[k][i], w2 = LW_WV2 * q[k][i];
      tau_lw[j][2][k][i] = k == 0 ? 1.0f : fexp(-dp * (free_trop ? maxf(w1, thin) : w1));
      tau_lw[j][3][k][i] = k == 0 ? 1.0f : fexp(-dp * (free_trop ? maxf(w2, thin) : w2));
    }
    FOR_I {
      strat_c0[j][i] = polar[j] * ps[i];
      strat_c1[j][i] = LW_DIRECT / (dsig[0] + dsig[1]) * ps[i];
    }
  }

  /* ---- 4. heat radiation, downward ----------------------------------------- */
  float bb[NLEV][NLON], grad[NLEV][NLON], frac[4][NLEV][NLON];
  float flux[4][NLON], lw[NLEV][NLON], slrd[NLON];
  {
    float edge[NLEV][NLON];
    for (int k = 0; k < K; k++) FOR_I edge[k][i] = t[k][i] + w_down[k] * (t[k + 1][i] - t[k][i]);
    const float sb = (float)SBC;
    FOR_I {
      const float a = 0.75f * t[0][i] + 0.25f * edge[0][i];
      const float b = 0.50f * t[1][i] + 0.25f * (edge[0][i] + edge[1][i]);
      bb[0][i] = sb * a * a * a * a;
      bb[1][i] = sb * b * b * b * b;
      grad[0][i] = grad[1][i] = 0;
    }
    for (int k = 2; k < NLEV; k++) FOR_I {
      const float g = k < K ? 0.5f * maxf(edge[k][i] - edge[k - 1][i], 0.0f)
                            : maxf(t[K][i] - edge[K - 1][i], 0.0f);
      const float s3 = sb * t[k][i] * t[k][i] * t[k][i];
      bb[k][i] = s3 * t[k][i];
      grad[k][i] = 4.0f * s3 * g;
    }
    for (int k = 0; k < NLEV; k++) FOR_I {
      float f[4];
      band_fractions(t[k][i], f);
      frac[0][k][i] = f[0]; frac[1][k][i] = f[1]; frac[2][k][i] = f[2]; frac[3][k][i] = f[3];
      lw[k][i] = 0;
    }
    for (int b = 0; b < 4; b++) {
      FOR_I flux[b][i] = 0;
      for (int k = b < 2 ? 0 : 1; k < NLEV; k++) FOR_I {
        const float tr = tau_lw[j][b][k][i], em = 1.0f - tr;
        const float out = tr * flux[b][i] + em * frac[b][k][i] * (bb[k][i] + em * grad[k][i]);
        lw[k][i] += flux[b][i] - out;
        flux[b][i] = out;
      }
    }
    FOR_I {
      const float cor = LW_DIRECT * LW_EMIS * bb[K][i];
      slrd[i] = LW_EMIS * (flux[0][i] + flux[1][i] + flux[2][i] + flux[3][i]) + cor;
      lw[K][i] -= cor;
    }
  }

  /* ---- 5. exchange with land and sea ---------------------------------------- */
  float slru[NLON], shf[NLON], evap[NLON], taux[NLON], tauy[NLON], tsfc[NLON], soil[NLON];
  {
    const float wk = w_down[K], esb = LW_EMIS * (float)SBC, prd = (float)(P0 / RGAS);
    const float rdp = -1.0f / (R * 288.0f * sig_log[K]);
    FOR_I {
      const float ua = u[K][i], va = v[K][i], ta = t[K][i], qa = q[K][i], p = ps[i];
      const float gz = phis[j][i];
      /* air temperature carried down to the surface */
      const float dt1 = ta > t[K - 1][i] ? wk * (ta - t[K - 1][i]) : 0.0f;
      const float tl = ta + dt1, ts = ta + dt1 + gz * dt1 * rdp;
      const float th_s = ta + phi[K][i] / cp, th_l = th_s - gz / cp;
      const float t0 = ts + land[i] * (tl - ts);
      const float w2 = SF_WIND * SF_WIND * (ua * ua + va * va) + SF_GUST * SF_GUST;
      const float dv0 = prd * p / t0 * sqrtf(w2);

      /* land: skin temperature closes the energy budget */
      const float absorbed = ssr_down[j][i] * (1.0f - albedo_l_now[j][i]);
      const float st = soil_t_now[j][i];
      float skin = st + SF_DAILY * sqrtf(cos_lat[j]) * absorbed * p;
      const float dl = clampf(skin - th_l, -SF_DTHETA, SF_DTHETA);
      const float dvl = dv0 * (1.0f + dl * SF_STAB / SF_DTHETA);
      const float cd = SF_CDL * dv0 * drag_mtn[j][i];
      float hl = SF_CHL * cp * dvl * (skin - tl);
      const float qs0 = qsat(skin, p), avail = soil_w_now[j][i];
      const float dq0 = avail * qs0 - qa;
      float el = SF_CHL * dvl * maxf(dq0, 0.0f);
      const float s3 = 4.0f * esb * skin * skin * skin;
      float lu = 0.25f * s3 * skin;
      const float net = absorbed + slrd[i] - (lu + hl + lh * el) - SF_SKIN * (skin - st);
      const float dqs = dq0 > 0 ? avail * (qsat(skin + 1.0f, p) - qs0) : 0.0f;
      const float dskin = net / (SF_SKIN + s3 + SF_CHL * dvl * (cp + lh * dqs));
      skin += dskin;
      hl += SF_CHL * cp * dvl * dskin;
      el += SF_CHL * dvl * dqs * dskin;
      lu += s3 * dskin;
      soil[i] = SF_SKIN * (skin - st);

      /* sea: temperature is given, this is the visitor's lever */
      const float sea = sst_now[j][i];
      const float dsx = clampf(sea - th_s, -SF_DTHETA, SF_DTHETA);
      const float dvs = dv0 * (1.0f + dsx * SF_STAB / SF_DTHETA);
      const float hs = SF_CHS * cp * dvs * (sea - ts);
      const float es = SF_CHS * dvs * (qsat(sea, p) - qa);
      const float lus = esb * sea * sea * sea * sea;
      const float cs = SF_CDS * dvs;

      const float f = land[i];
      taux[i] = -(cs + f * (cd - cs)) * ua;
      tauy[i] = -(cs + f * (cd - cs)) * va;
      shf[i] = hs + f * (hl - hs);
      evap[i] = es + f * (el - es);
      slru[i] = lus + f * (lu - lus);
      tsfc[i] = sea + f * (skin - sea);
    }
    FOR_I {
      d_evap[j][i] = 86.4f * evap[i];
      d_shf[j][i] = shf[i];
      d_tskin[j][i] = tsfc[i];
      d_ssr[j][i] = ssr_net[j][i];
    }
    land_step(j, soil, 86400.0f / STEPS_PER_DAY);
  }

  /* ---- 6. heat radiation, upward --------------------------------------------- */
  {
    FOR_I {
      float f[4];
      band_fractions(tsfc[i], f);
      for (int b = 0; b < 4; b++)
        flux[b][i] = f[b] * slru[i] + (1.0f - LW_EMIS) * flux[b][i];
      lw[K][i] += LW_DIRECT * slru[i];
    }
    for (int b = 0; b < 4; b++)
      for (int k = K; k >= (b < 2 ? 0 : 1); k--) FOR_I {
        const float tr = tau_lw[j][b][k][i], em = 1.0f - tr;
        const float out = tr * flux[b][i] + em * frac[b][k][i] * (bb[k][i] - em * grad[k][i]);
        lw[k][i] += flux[b][i] - out;
        flux[b][i] = out;
      }
    FOR_I {
      const float c0 = dsig[0] * strat_c1[j][i] * bb[0][i] + strat_c0[j][i];
      const float c1 = dsig[1] * strat_c1[j][i] * bb[1][i];
      lw[0][i] -= c0;
      lw[1][i] -= c1;
      d_olr[j][i] = c0 + c1 + flux[0][i] + flux[1][i] + flux[2][i] + flux[3][i];
    }
  }
  for (int k = 0; k < NLEV; k++) FOR_I tt[k][i] += lw[k][i] * rps[i] * to_t[k] + heat_sw[j][k][i];

  /* ---- 7. small-scale mixing ---------------------------------------------------- */
  {
    const float sh = dsig[K] / 3600.0f;
    const float fq = sh / VD_SHALLOW_H, fs = sh / (VD_SHALLOW_H * cp);
    const float cv = (sig_half[K] - sig_half[1]) / ((K - 1) * 3600.0f);
    const float gq = cv / VD_MOIST_H, gs = cv / (VD_DRY_H * cp);
    const float r1 = 1.0f / dsig[K - 1], r0 = 1.0f / dsig[K];
    const float lim = VD_RH_GRAD * (sig_full[K] - sig_full[K - 1]);
    FOR_I {
      const float dm = se[K][i] - se[K - 1][i] + lh * (q[K][i] - qs[K - 1][i]);
      const float dr = rh[K][i] - rh[K - 1][i];
      const float red = base[i] > 0 ? VD_SHALLOW_RED : 1.0f;
      const float a = dm >= 0 ? red * fs * dm : 0.0f;
      const float b = dm >= 0 ? (dr >= 0 ? red * fq * qs[K][i] * dr : 0.0f)
                              : (dr > lim ? gq * sig_half[K] * qs[K - 1][i] * dr : 0.0f);
      tt[K - 1][i] += a * r1;
      tt[K][i] -= a * r0;
      qt[K - 1][i] += b * r1;
      qt[K][i] -= b * r0;
    }
    for (int k = 2; k < K - 1; k++) {
      if (sig_half[k + 1] <= 0.5f) continue;
      const float lk = VD_RH_GRAD * (sig_full[k + 1] - sig_full[k]), g = gq * sig_half[k + 1];
      FOR_I {
        const float dr = rh[k + 1][i] - rh[k][i];
        const float b = dr >= lk ? g * qs[k][i] * dr : 0.0f;
        qt[k][i] += b / dsig[k];
        qt[k + 1][i] -= b / dsig[k + 1];
      }
    }
    float below[NLEV][NLON];
    memset(below, 0, sizeof below);
    for (int k = 0; k < K; k++) {
      const float rs = 1.0f / (1.0f - sig_half[k + 1]);
      FOR_I {
        const float ref = se[k + 1][i] + VD_SE_GRAD * (phi[k][i] - phi[k + 1][i]);
        const float a = se[k][i] < ref ? gs * (ref - se[k][i]) : 0.0f;
        tt[k][i] += a / dsig[k];
        below[k][i] = a * rs;
      }
    }
    float acc[NLON];
    FOR_I acc[i] = 0;
    for (int k = 1; k < NLEV; k++) FOR_I {
      acc[i] += below[k - 1][i];
      tt[k][i] -= acc[i];
    }
  }
  FOR_I {
    tt[K][i] += shf[i] * rps[i] * to_t[K];
    qt[K][i] += evap[i] * rps[i] * to_q[K];
    du[K][i] += taux[i] * rps[i] * to_q[K];
    dv[K][i] += tauy[i] * rps[i] * to_q[K];
  }
  for (int k = 0; k < NLEV; k++) FOR_I { dtt[k][i] += tt[k][i]; dq[k][i] += qt[k][i]; }
}

/* -------------------------------------------------------- running means    */
double acc_n;
Map acc_rain, acc_u850, acc_v850, acc_u200, acc_v200, acc_t850, acc_q850, acc_olr,
    acc_cloud, acc_lnps, acc_evap, acc_ts;

void acc_reset(void) {
  acc_n = 0;
  memset(acc_rain, 0, sizeof(Map)); memset(acc_u850, 0, sizeof(Map));
  memset(acc_v850, 0, sizeof(Map)); memset(acc_u200, 0, sizeof(Map));
  memset(acc_v200, 0, sizeof(Map)); memset(acc_t850, 0, sizeof(Map));
  memset(acc_q850, 0, sizeof(Map)); memset(acc_olr, 0, sizeof(Map));
  memset(acc_cloud, 0, sizeof(Map)); memset(acc_lnps, 0, sizeof(Map));
  memset(acc_evap, 0, sizeof(Map)); memset(acc_ts, 0, sizeof(Map));
}

void acc_add(void) {
  acc_n += 1;
  for (int j = 0; j < NLAT; j++) FOR_I {
    acc_rain[j][i] += d_rain[j][i];
    acc_u850[j][i] += g_u[j][i][6];
    acc_v850[j][i] += g_v[j][i][6];
    acc_u200[j][i] += g_u[j][i][2];
    acc_v200[j][i] += g_v[j][i][2];
    acc_t850[j][i] += g_t[j][i][6];
    acc_q850[j][i] += g_q[j][i][6];
    acc_olr[j][i] += d_olr[j][i];
    acc_cloud[j][i] += d_cloud[j][i];
    acc_lnps[j][i] += g_lnps[j][i];
    acc_evap[j][i] += d_evap[j][i];
    acc_ts[j][i] += d_tskin[j][i];
  }
}
