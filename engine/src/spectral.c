/*
 * Spherical harmonic transforms on a 96 x 48 Gaussian grid, eight levels at
 * a time. Every arithmetic operation below acts on a vf8 (all levels of one
 * coefficient or one grid point), which is what makes the model fast enough
 * to run in a web page.
 *
 * Normalisation: F(lon, mu) = sum S(m,l) P(m,l)(mu) exp(i m lon), with
 * 1/2 * integral of P^2 over mu equal to 1, so S(0,0) is the global mean.
 */
#include "engine.h"
#include <math.h>
#include <string.h>

int   m_start[NM + 1];
int   spec_m[NSPEC], spec_l[NSPEC];
float sin_lat[NLAT], cos_lat[NLAT], coriolis[NLAT];
double gauss_weight[NLAT];
double lat_deg[NLAT];

static float leg[NHEM][NSPEC];       /* P(m,l) at each northern latitude   */
static float half_w[NHEM];           /* Gaussian weight / 2                */

/* recurrence factors for derivatives, see winds_from_vor_div */
static float f_im[NSPEC];            /* m / (l (l+1))                      */
static float f_lo[NSPEC];            /* eps(l) / l                         */
static float f_hi[NSPEC];            /* eps(l+1) / (l+1)                   */
static float g_lo[NSPEC];            /* (l+1) eps(l)                       */
static float g_hi[NSPEC];            /* l eps(l+1)                         */
static float h_lo[NSPEC];            /* (l-1) eps(l)                       */
static float h_hi[NSPEC];            /* (l+2) eps(l+1)                     */

/* ------------------------------------------------------------------ FFT  */
#define NH (NLON / 2)                /* 48 = 4 * 4 * 3                     */
static float tw48_c[NH], tw48_s[NH]; /* exp(2 pi i k / 48)                 */
static float tw96_c[NH + 1], tw96_s[NH + 1];

static void fft_tables(void) {
  for (int k = 0; k < NH; k++) {
    tw48_c[k] = (float)cos(2 * PI * k / NH);
    tw48_s[k] = (float)sin(2 * PI * k / NH);
  }
  for (int k = 0; k <= NH; k++) {
    tw96_c[k] = (float)cos(2 * PI * k / NLON);
    tw96_s[k] = (float)sin(2 * PI * k / NLON);
  }
}

/* One radix-4 Stockham pass. n: current length, s: stride. */
static inline __attribute__((always_inline))
void pass4(int n, int s, float sgn, const vf8 *restrict ar, const vf8 *restrict ai,
           vf8 *restrict br, vf8 *restrict bi) {
  const int q4 = n / 4, tstep = NH / n;
  for (int p = 0; p < q4; p++) {
    const int k1 = p * tstep, k2 = 2 * k1, k3 = 3 * k1;
    const float c1 = tw48_c[k1], s1 = sgn * tw48_s[k1];
    const float c2 = tw48_c[k2], s2 = sgn * tw48_s[k2];
    const float c3 = tw48_c[k3], s3 = sgn * tw48_s[k3];
    for (int q = 0; q < s; q++) {
      const int i0 = q + s * p, i1 = i0 + s * q4, i2 = i1 + s * q4, i3 = i2 + s * q4;
      const vf8 r02p = ar[i0] + ar[i2], r02m = ar[i0] - ar[i2];
      const vf8 i02p = ai[i0] + ai[i2], i02m = ai[i0] - ai[i2];
      const vf8 r13p = ar[i1] + ar[i3], r13m = ar[i1] - ar[i3];
      const vf8 i13p = ai[i1] + ai[i3], i13m = ai[i1] - ai[i3];
      const int o = q + s * 4 * p;
      br[o] = r02p + r13p;
      bi[o] = i02p + i13p;
      /* multiply (r13m, i13m) by sgn * i */
      const vf8 tr = -sgn * i13m, ti = sgn * r13m;
      const vf8 x1r = r02m + tr, x1i = i02m + ti;
      const vf8 x3r = r02m - tr, x3i = i02m - ti;
      const vf8 x2r = r02p - r13p, x2i = i02p - i13p;
      br[o + s] = c1 * x1r - s1 * x1i;      bi[o + s] = c1 * x1i + s1 * x1r;
      br[o + 2 * s] = c2 * x2r - s2 * x2i;  bi[o + 2 * s] = c2 * x2i + s2 * x2r;
      br[o + 3 * s] = c3 * x3r - s3 * x3i;  bi[o + 3 * s] = c3 * x3i + s3 * x3r;
    }
  }
}

/* Final radix-3 pass (n = 3, stride 16, no twiddles). */
static inline __attribute__((always_inline))
void pass3(float sgn, const vf8 *restrict ar, const vf8 *restrict ai,
           vf8 *restrict br, vf8 *restrict bi) {
  const int s = 16;
  const float h = 0.86602540378443864676f * sgn;
  for (int q = 0; q < s; q++) {
    const vf8 r0 = ar[q], i0 = ai[q];
    const vf8 rp = ar[q + s] + ar[q + 2 * s], rm = ar[q + s] - ar[q + 2 * s];
    const vf8 ip = ai[q + s] + ai[q + 2 * s], im = ai[q + s] - ai[q + 2 * s];
    br[q] = r0 + rp;
    bi[q] = i0 + ip;
    const vf8 cr = r0 - 0.5f * rp, ci = i0 - 0.5f * ip;
    br[q + s] = cr - h * im;      bi[q + s] = ci + h * rm;
    br[q + 2 * s] = cr + h * im;  bi[q + 2 * s] = ci - h * rm;
  }
}

/* Fourier coefficients 0..TRUNC of one latitude circle -> grid points. */
static void fourier_to_row(const vf8 f[NM][2], vf8 *restrict x) {
  vf8 ar[NH], ai[NH], br[NH], bi[NH];
  const vf8 zero = {0};
  /* pack two real sequences (even and odd points) into one complex one */
  ar[0] = f[0][0];
  ai[0] = f[0][0];
  for (int m = 1; m <= NH / 2; m++) {
    const int k = NH - m;
    const vf8 pr = m <= TRUNC ? f[m][0] : zero, pi = m <= TRUNC ? f[m][1] : zero;
    const vf8 qr = k <= TRUNC ? f[k][0] : zero, qi = k <= TRUNC ? -f[k][1] : zero;
    const float c = tw96_c[m], s = tw96_s[m];
    const vf8 er = pr + qr, ei = pi + qi;
    const vf8 dr = pr - qr, di = pi - qi;
    /* i * exp(+i theta) * d */
    const vf8 tr = -(s * dr + c * di), ti = c * dr - s * di;
    ar[m] = er + tr;
    ai[m] = ei + ti;
    /* partner k = 48 - m: X_k + conj(X_m) and its rotated difference */
    ar[k] = er - tr;
    ai[k] = -(ei - ti);
  }
  pass4(48, 1, 1.0f, ar, ai, br, bi);
  pass4(12, 4, 1.0f, br, bi, ar, ai);
  pass3(1.0f, ar, ai, br, bi);
  for (int j = 0; j < NH; j++) {
    x[2 * j] = br[j];
    x[2 * j + 1] = bi[j];
  }
}

/* Grid points of one latitude circle -> Fourier coefficients 0..TRUNC. */
static void row_to_fourier(const vf8 *restrict x, vf8 f[NM][2]) {
  vf8 ar[NH], ai[NH], br[NH], bi[NH];
  const float norm = 1.0f / NLON;
  for (int j = 0; j < NH; j++) {
    ar[j] = x[2 * j];
    ai[j] = x[2 * j + 1];
  }
  pass4(48, 1, -1.0f, ar, ai, br, bi);
  pass4(12, 4, -1.0f, br, bi, ar, ai);
  pass3(-1.0f, ar, ai, br, bi);
  f[0][0] = (br[0] + bi[0]) * norm;
  f[0][1] = (vf8){0};
  for (int m = 1; m <= TRUNC; m++) {
    const int k = NH - m;
    const vf8 er = 0.5f * (br[m] + br[k]), ei = 0.5f * (bi[m] - bi[k]);
    const vf8 dr = 0.5f * (br[m] - br[k]), di = 0.5f * (bi[m] + bi[k]);
    const float c = tw96_c[m], s = tw96_s[m];
    /* -i * exp(-i theta) * d */
    f[m][0] = (er + (c * di - s * dr)) * norm;
    f[m][1] = (ei - (c * dr + s * di)) * norm;
  }
}

/* ------------------------------------------------------------- Legendre  */
static double eps_lm(int l, int m) {
  if (l <= 0 || l < m) return 0.0;
  return sqrt((double)(l * l - m * m) / (4.0 * l * l - 1.0));
}

static void gaussian_latitudes(void) {
  for (int i = 0; i < NHEM; i++) {   /* i = 0 is nearest the pole */
    double x = cos(PI * (i + 0.75) / (NLAT + 0.5)), pp = 1.0;
    for (int it = 0; it < 50; it++) {
      double p1 = 1.0, p2 = 0.0;
      for (int n = 1; n <= NLAT; n++) {
        const double p3 = p2;
        p2 = p1;
        p1 = ((2.0 * n - 1.0) * x * p2 - (n - 1.0) * p3) / n;
      }
      pp = NLAT * (x * p1 - p2) / (x * x - 1.0);
      const double dx = p1 / pp;
      x -= dx;
      if (fabs(dx) < 1e-15) break;
    }
    const double w = 2.0 / ((1.0 - x * x) * pp * pp);
    const int north = NLAT - 1 - i, south = i;
    gauss_weight[north] = gauss_weight[south] = w;
    lat_deg[north] = asin(x) * 180.0 / PI;
    lat_deg[south] = -lat_deg[north];
    sin_lat[north] = (float)x;
    sin_lat[south] = (float)-x;
    cos_lat[north] = cos_lat[south] = (float)sqrt(1.0 - x * x);
    coriolis[north] = (float)(2 * EARTH_OMEGA * x);
    coriolis[south] = -coriolis[north];
    half_w[i] = (float)(0.5 * w);

    /* associated Legendre functions at this latitude */
    const double cosl = sqrt(1.0 - x * x);
    double pmm = 1.0;
    for (int m = 0; m <= TRUNC; m++) {
      if (m > 0) pmm *= sqrt((2.0 * m + 1.0) / (2.0 * m)) * cosl;
      double a = 0.0, b = pmm;
      leg[i][spec_index(m, m)] = (float)pmm;
      for (int l = m + 1; l <= TRUNC + 1; l++) {
        const double c = (x * b - eps_lm(l - 1, m) * a) / eps_lm(l, m);
        leg[i][spec_index(m, l)] = (float)c;
        a = b;
        b = c;
      }
    }
  }
}

void spectral_init(void) {
  int n = 0;
  for (int m = 0; m <= TRUNC; m++) {
    m_start[m] = n;
    for (int l = m; l <= TRUNC + 1; l++, n++) {
      spec_m[n] = m;
      spec_l[n] = l;
      const double e0 = eps_lm(l, m), e1 = eps_lm(l + 1, m);
      f_im[n] = l ? (float)((double)m / (l * (l + 1.0))) : 0.0f;
      f_lo[n] = l ? (float)(e0 / l) : 0.0f;
      f_hi[n] = (float)(e1 / (l + 1.0));
      g_lo[n] = (float)((l + 1.0) * e0);
      g_hi[n] = (float)(l * e1);
      h_lo[n] = (float)((l - 1.0) * e0);
      h_hi[n] = (float)((l + 2.0) * e1);
    }
  }
  m_start[NM] = n;
  fft_tables();
  gaussian_latitudes();
}

void spec_to_grid(const Spec s, Grid g) {
  for (int h = 0; h < NHEM; h++) {
    vf8 fn[NM][2], fs[NM][2];
    const float *p = leg[h];
    for (int m = 0; m <= TRUNC; m++) {
      vf8 er = {0}, ei = {0}, or = {0}, oi = {0};
      int k = m_start[m];
      const int end = m_start[m + 1];
      for (; k + 1 < end; k += 2) {
        er += s[k][0] * p[k];
        ei += s[k][1] * p[k];
        or += s[k + 1][0] * p[k + 1];
        oi += s[k + 1][1] * p[k + 1];
      }
      if (k < end) {
        er += s[k][0] * p[k];
        ei += s[k][1] * p[k];
      }
      fn[m][0] = er + or;
      fn[m][1] = ei + oi;
      fs[m][0] = er - or;
      fs[m][1] = ei - oi;
    }
    fourier_to_row(fn, g[NLAT - 1 - h]);
    fourier_to_row(fs, g[h]);
  }
}

void grid_to_spec(const Grid g, Spec s) {
  memset(s, 0, sizeof(Spec));
  for (int h = 0; h < NHEM; h++) {
    vf8 fn[NM][2], fs[NM][2];
    const float *p = leg[h];
    const float w = half_w[h];
    row_to_fourier(g[NLAT - 1 - h], fn);
    row_to_fourier(g[h], fs);
    for (int m = 0; m <= TRUNC; m++) {
      const vf8 er = (fn[m][0] + fs[m][0]) * w, ei = (fn[m][1] + fs[m][1]) * w;
      const vf8 or = (fn[m][0] - fs[m][0]) * w, oi = (fn[m][1] - fs[m][1]) * w;
      int k = m_start[m];
      const int end = m_start[m + 1];
      for (; k + 1 < end; k += 2) {
        s[k][0] += er * p[k];
        s[k][1] += ei * p[k];
        s[k + 1][0] += or * p[k + 1];
        s[k + 1][1] += oi * p[k + 1];
      }
      if (k < end) {
        s[k][0] += er * p[k];
        s[k][1] += ei * p[k];
      }
    }
  }
}

/* u cos(lat) and v cos(lat) from vorticity and divergence. */
void winds_from_vor_div(const Spec vor, const Spec div, Spec ucos, Spec vcos) {
  const float a = (float)EARTH_RADIUS;
  const vf8 zero = {0};
  for (int m = 0; m <= TRUNC; m++) {
    for (int k = m_start[m]; k < m_start[m + 1]; k++) {
      const int lo = k > m_start[m], hi = k + 1 < m_start[m + 1];
      const float im = a * f_im[k], fl = a * f_lo[k], fh = a * f_hi[k];
      for (int c = 0; c < 2; c++) {
        /* multiplication by i: real part gets -imag, imag part gets real */
        const vf8 idiv = c == 0 ? -div[k][1] : div[k][0];
        const vf8 ivor = c == 0 ? -vor[k][1] : vor[k][0];
        const vf8 zl = lo ? vor[k - 1][c] : zero, zh = hi ? vor[k + 1][c] : zero;
        const vf8 dl = lo ? div[k - 1][c] : zero, dh = hi ? div[k + 1][c] : zero;
        ucos[k][c] = -im * idiv - fl * zl + fh * zh;
        vcos[k][c] = -im * ivor + fl * dl - fh * dh;
      }
    }
  }
}

/* Vorticity and divergence of a wind (or flux) whose components have been
   divided by cos(lat) on the grid and transformed as scalars. */
void vor_div_from_winds(const Spec u, const Spec v, Spec vor, Spec div) {
  const float ra = (float)(1.0 / EARTH_RADIUS);
  const vf8 zero = {0};
  for (int m = 0; m <= TRUNC; m++) {
    const float im = ra * m;
    for (int k = m_start[m]; k < m_start[m + 1]; k++) {
      const int lo = k > m_start[m], hi = k + 1 < m_start[m + 1];
      if (!hi) {                       /* l = TRUNC + 1 is never predicted */
        vor[k][0] = vor[k][1] = div[k][0] = div[k][1] = zero;
        continue;
      }
      const float gl = ra * g_lo[k], gh = ra * g_hi[k];
      for (int c = 0; c < 2; c++) {
        const vf8 iu = c == 0 ? -u[k][1] : u[k][0];
        const vf8 iv = c == 0 ? -v[k][1] : v[k][0];
        const vf8 ul = lo ? u[k - 1][c] : zero, uh = u[k + 1][c];
        const vf8 vl = lo ? v[k - 1][c] : zero, vh = v[k + 1][c];
        vor[k][c] = im * iv - gh * uh + gl * ul;
        div[k][c] = im * iu + gh * vh - gl * vl;
      }
    }
  }
}

/* d(ps)/d(lon) and cos(lat) * d(ps)/d(lat), packed into lanes 1 and 2 of a
   spectral block whose lane 0 is ps itself. */
void pressure_block(const float ps[NSPEC][2], Spec out) {
  for (int m = 0; m <= TRUNC; m++) {
    for (int k = m_start[m]; k < m_start[m + 1]; k++) {
      const int lo = k > m_start[m], hi = k + 1 < m_start[m + 1];
      for (int c = 0; c < 2; c++) {
        const float ip = c == 0 ? -ps[k][1] : ps[k][0];
        const float pl = lo ? ps[k - 1][c] : 0.0f, ph = hi ? ps[k + 1][c] : 0.0f;
        out[k][c] = (vf8){ps[k][c], (float)m * ip, h_hi[k] * ph - h_lo[k] * pl,
                          0, 0, 0, 0, 0};
      }
    }
  }
}

/* Remove everything a T30 model cannot see from a horizontal map. */
void truncate_map(Map f) {
  static Grid g;
  static Spec s;
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++) g[j][i] = (vf8){f[j][i], 0, 0, 0, 0, 0, 0, 0};
  grid_to_spec((const vf8(*)[NLON])g, s);
  for (int k = 0; k < NSPEC; k++)
    if (spec_l[k] > TRUNC) s[k][0] = s[k][1] = (vf8){0};
  spec_to_grid((const vf8(*)[2])s, g);
  for (int j = 0; j < NLAT; j++)
    for (int i = 0; i < NLON; i++) f[j][i] = g[j][i][0];
}
