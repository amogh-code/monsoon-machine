/*
 * Monsoon Machine: atmosphere engine
 *
 * A global, eight-level, spectral primitive-equation model of the atmosphere
 * with rain, clouds, radiation, surface fluxes and a simple land surface.
 * The same source builds natively (for the long experiments) and to
 * WebAssembly (for the live page).
 *
 * The column physics is an independent implementation of the published
 * description of the ICTP model known as SPEEDY:
 *   Molteni (2003), Clim. Dyn. 20, 175-191, and
 *   Kucharski, Molteni & King, "Description of the ICTP AGCM", version 41.
 * The spectral dynamics follow Bourke (1974) and Hoskins & Simmons (1975).
 */
#ifndef MONSOON_ENGINE_H
#define MONSOON_ENGINE_H

#include <stdint.h>

/* ---- resolution ------------------------------------------------------- */
#define NLON 96                 /* longitudes, 3.75 degrees                 */
#define NLAT 48                 /* Gaussian latitudes, south to north       */
#define NHEM (NLAT / 2)
#define NLEV 8                  /* sigma levels, top to bottom              */
#define TRUNC 30                /* triangular truncation                    */
#define NM (TRUNC + 1)          /* zonal wavenumbers 0..30                  */
#define NSPEC 527               /* (m, l) pairs with l running to TRUNC + 1 */

/* ---- eight floats, one per level: the unit the transforms work in ----- */
typedef float vf8 __attribute__((vector_size(32), aligned(16)));

typedef vf8 Spec[NSPEC][2];          /* complex coefficients, 8 levels     */
typedef vf8 Grid[NLAT][NLON];        /* grid point values, 8 levels        */
typedef float Row[NLEV][NLON];       /* one latitude circle, level first   */
typedef float Map[NLAT][NLON];       /* one horizontal field               */

/* ---- constants --------------------------------------------------------- */
#define PI 3.14159265358979323846
#define EARTH_RADIUS 6.371e6
#define EARTH_OMEGA 7.292e-5
#define GRAV 9.81
#define KAPPA (2.0 / 7.0)
#define CP 1004.0
#define RGAS (KAPPA * CP)
#define P0 1.0e5
#define LHC 2501.0              /* latent heat, J per gram                  */
#define SBC 5.67e-8

#define STEPS_PER_DAY 48        /* 30-minute time step                      */
#define SW_EVERY 4              /* shortwave is refreshed every two hours   */

/* ---- geometry (spectral.c) --------------------------------------------- */
extern int   m_start[NM + 1];        /* first index of each m               */
extern int   spec_m[NSPEC], spec_l[NSPEC];
extern float sin_lat[NLAT], cos_lat[NLAT], coriolis[NLAT];
extern double gauss_weight[NLAT];    /* sums to 2                           */
extern double lat_deg[NLAT];

static inline int spec_index(int m, int l) { return m_start[m] + l - m; }

void spectral_init(void);
void spec_to_grid(const Spec s, Grid g);
void grid_to_spec(const Grid g, Spec s);
void winds_from_vor_div(const Spec vor, const Spec div, Spec ucos, Spec vcos);
void vor_div_from_winds(const Spec u, const Spec v, Spec vor, Spec div);
void truncate_map(Map f);

/* ---- vertical grid (dynamics.c) ---------------------------------------- */
extern float sig_half[NLEV + 1], sig_full[NLEV], dsig[NLEV];
extern float sig_log[NLEV], w_down[NLEV]; /* interpolation to half levels   */

/* ---- model state -------------------------------------------------------- */
typedef struct {
  Spec vor[2], div[2], t[2], q[2];   /* [0] previous step, [1] current     */
  float ps[2][NSPEC][2];             /* log surface pressure / P0          */
} State;

extern State state;
extern double model_day;             /* days since 1 January, 365-day year */
extern int step_count;

/* grid point values left by the last inverse transform */
extern Grid g_u, g_v, g_t, g_q;
extern Map g_lnps;

/* Steady seasonal push that removes the model's average error: vorticity,
   divergence, temperature, humidity, one set per month (see README). */
#define FIX_MONTHS 12
extern Spec fix[FIX_MONTHS][4];
extern Spec fix_now[4];

void dynamics_init(void);
void state_from_rest(void);
void model_begin(void);              /* Euler start from state[..][1]      */
void model_step(void);               /* one half-hour leapfrog step         */

/* ---- boundary conditions (surface.c) ----------------------------------- */
typedef struct {
  Map orography;                     /* metres                              */
  Map land;                          /* land fraction 0..1                  */
  Map albedo_land[12];               /* includes snow                       */
  Map albedo_sea[12];                /* includes sea ice                    */
  Map sst[12];                       /* sea (or sea-ice) surface temp, K    */
  Map soil_t[12];                    /* K                                   */
  Map soil_w[12];                    /* evaporation availability 0..1       */
} Boundary;

extern Boundary bc;
extern Map sst_anom;                 /* what the visitor pushes, K          */
extern Map phis;                     /* truncated surface geopotential      */
extern Map sst_now, soil_t_now, soil_w_now, soil_t_clim;
extern Map albedo_l_now, albedo_s_now;

void surface_init(void);             /* after bc is filled                  */
void month_weights(int *a, int *b, float *w);
void surface_restart(void);          /* forget land temperature anomalies   */
void surface_update(void);           /* interpolate climatology to today    */
void land_step(int j, const float *soil_flux, float dt);

/* ---- physics (physics.c) ----------------------------------------------- */
void physics_init(void);
int param_set(const char *key, float value);   /* calibration builds only   */
void physics_daily(void);            /* sun position, ozone                 */
/* Adds physical tendencies for latitude j to dt, dq (per level) and the
   lowest-level winds. Inputs are the lagged grid fields of that row. */
void physics_row(int j, const Row u, const Row v, const Row t, const Row q,
                 const float *lnps, Row du, Row dv, Row dtt, Row dq);

/* ---- diagnostics --------------------------------------------------------- */
extern Map d_rain;                   /* mm/day, this step                   */
extern Map d_cloud;                  /* cloud cover 0..1                    */
extern Map d_evap, d_shf, d_olr, d_tskin, d_ssr;

extern double acc_n;
extern Map acc_rain, acc_u850, acc_v850, acc_u200, acc_v200, acc_t850,
           acc_q850, acc_olr, acc_cloud, acc_lnps, acc_evap, acc_ts;
void acc_reset(void);
void acc_add(void);

#endif
