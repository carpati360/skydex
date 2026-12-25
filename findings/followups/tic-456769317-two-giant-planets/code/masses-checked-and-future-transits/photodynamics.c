/* Three-body model of TIC 456769317 and its fit to the TESS light curves.
   Built and called by light_curve_fit.py. Units: au, day, Msun. Times are BJD_TDB - 2457000.

   Parameters p[18]: for each planet P, T, sqrt(e)cos w, sqrt(e)sin w, chord b, log10 mass (Jupiters),
   radius ratio k; then the outer planet's node (deg), the star's radius (Rsun), limb darkening u1, u2. */
#include <math.h>
#include <string.h>
#define GG 2.959122082855911e-4
#define MJ 9.5458e-4
#define RS 0.00465047
#define NZ 260

/* 8th-order symmetric composition of leapfrog steps, 17 stages (Kahan & Li 1997) */
static const double W0[9] = {0.13020248308889008088, 0.56116298177510838456, -0.38947496264484728641,
    0.15884190655515560090, -0.39590389413323757734, 0.18453964097831570709, 0.25837438768632204729,
    0.29501172360931029887, -0.60550853383003451170};

static void acc(const double x[3][3], const double *m, double a[3][3]) {
  memset(a, 0, 9 * sizeof(double));
  for (int i = 0; i < 2; i++)
    for (int j = i + 1; j < 3; j++) {
      double d[3], r2 = 0;
      for (int k = 0; k < 3; k++) { d[k] = x[j][k] - x[i][k]; r2 += d[k] * d[k]; }
      double g = GG / (r2 * sqrt(r2));
      for (int k = 0; k < 3; k++) { a[i][k] += m[j] * g * d[k]; a[j][k] -= m[i] * g * d[k]; }
    }
}

static void step(double x[3][3], double v[3][3], const double *m, double h) {
  double a[3][3];
  for (int s = 0; s < 17; s++) {
    double q = W0[s < 9 ? s : 16 - s] * h;
    for (int i = 0; i < 3; i++) for (int k = 0; k < 3; k++) x[i][k] += .5 * q * v[i][k];
    acc(x, m, a);
    for (int i = 0; i < 3; i++) for (int k = 0; k < 3; k++) { v[i][k] += q * a[i][k]; x[i][k] += .5 * q * v[i][k]; }
  }
}

static int kepler(double mu, const double *p, double R, double Om, double t, double *X, double *V) {
  double e = p[2] * p[2] + p[3] * p[3], w = atan2(p[3], p[2]);
  if (e >= .9) return 1;
  double n = 2 * M_PI / p[0], a = cbrt(mu / (n * n)), ci = p[4] * R * RS / a * (1 + e * sin(w)) / (1 - e * e);
  if (fabs(ci) >= 1) return 1;
  double si = sqrt(1 - ci * ci), f = M_PI / 2 - w, E = 2 * atan2(sqrt(1 - e) * sin(f / 2), sqrt(1 + e) * cos(f / 2));
  double Mm = E - e * sin(E) + n * (t - p[1]);
  E = Mm + e * sin(Mm);
  for (int i = 0; i < 60; i++) { double d = (E - e * sin(E) - Mm) / (1 - e * cos(E)); E -= d; if (fabs(d) < 1e-14) break; }
  double q = sqrt(1 - e * e), rt = n / (1 - e * cos(E));
  double P[2] = {a * (cos(E) - e), a * q * sin(E)}, D[2] = {-a * sin(E) * rt, a * q * cos(E) * rt};
  double cw = cos(w), sw = sin(w), cO = cos(Om), sO = sin(Om);
  for (int j = 0; j < 2; j++) {
    double *o = j ? V : X, *s = j ? D : P, u = cw * s[0] - sw * s[1], y = sw * s[0] + cw * s[1];
    o[0] = cO * u - sO * y * ci; o[1] = sO * u + cO * y * ci; o[2] = y * si;
  }
  return 0;
}

static double along(double x[3][3], double v[3][3], int i) {
  return (x[i][0] - x[0][0]) * (v[i][0] - v[0][0]) + (x[i][1] - x[0][1]) * (v[i][1] - v[0][1]);
}

/* out[planet][pass][3]: mid-time, chord (star radii), speed (star radii per day); returns 0 if all is well */
int transits(const double *p, double M, double t0, double tend, double h, int nmax, double *out, int *cnt) {
  double x[3][3], v[3][3], xo[3][3], vo[3][3], m[3] = {M, pow(10, p[5]) * MJ, pow(10, p[12]) * MJ};
  double Om = p[14] * M_PI / 180, R = p[15], mt = m[0] + m[1] + m[2];
  cnt[0] = cnt[1] = 0;
  memset(x, 0, sizeof x); memset(v, 0, sizeof v);
  if (kepler(GG * (M + m[1]), p, R, 0, t0, x[1], v[1])) return 1;
  if (kepler(GG * mt, p + 7, R, Om, t0, x[2], v[2])) return 1;
  double f = m[1] / (M + m[1]);          /* the outer orbit is around the inner pair */
  for (int k = 0; k < 3; k++) { x[2][k] += f * x[1][k]; v[2][k] += f * v[1][k]; }
  for (int k = 0; k < 3; k++) {
    double c = (m[1] * x[1][k] + m[2] * x[2][k]) / mt, d = (m[1] * v[1][k] + m[2] * v[2][k]) / mt;
    for (int i = 0; i < 3; i++) { x[i][k] -= c; v[i][k] -= d; }
  }
  R *= RS;
  double o[2] = {along(x, v, 1), along(x, v, 2)}, t = t0;
  while (t < tend) {
    memcpy(xo, x, 72); memcpy(vo, v, 72);
    step(x, v, m, h);
    for (int i = 1; i < 3; i++) {
      double n = along(x, v, i);
      if (o[i - 1] < 0 && n >= 0 && x[i][2] > x[0][2] && cnt[i - 1] < nmax) {
        double d = -o[i - 1] / (n - o[i - 1]) * h, xx[3][3], vv[3][3];
        for (int it = 0; it < 8; it++) {
          memcpy(xx, xo, 72); memcpy(vv, vo, 72); step(xx, vv, m, d);
          double r2 = 0;
          for (int k = 0; k < 2; k++) { double q = vv[i][k] - vv[0][k]; r2 += q * q; }
          double dd = along(xx, vv, i) / r2;
          d -= dd;
          if (d < 0) d = 0;
          if (d > h) d = h;
          if (fabs(dd) < 1e-9) break;
        }
        memcpy(xx, xo, 72); memcpy(vv, vo, 72); step(xx, vv, m, d);
        double *q = out + ((i - 1) * nmax + cnt[i - 1]) * 3;
        q[0] = t + d;
        q[1] = hypot(xx[i][0] - xx[0][0], xx[i][1] - xx[0][1]) / R;
        q[2] = hypot(vv[i][0] - vv[0][0], vv[i][1] - vv[0][1]) / R;
        cnt[i - 1]++;
      }
      o[i - 1] = n;
    }
    t += h;
    for (int i = 0; i < 3; i++) for (int k = 0; k < 3; k++) if (!isfinite(x[i][k])) return 2;
  }
  return 0;
}

/* light lost against distance z from the star's centre, quadratic limb darkening */
static void light_table(double k, double u1, double u2, double *T, double *dz) {
  double nrm = M_PI * (1 - u1 / 3 - u2 / 6);
  *dz = (1 + k) / (NZ - 1);
  for (int i = 0; i < NZ; i++) {
    double z = i * *dz, s = 0, lo = fabs(z - k), hi = z + k < 1 ? z + k : 1;
    if (z < k) {
      double r = k - z, mu3 = pow(1 - r * r, 1.5);
      s = 2 * M_PI * ((1 - u1 - u2) * r * r / 2 + (u1 + 2 * u2) * (1 - mu3) / 3 - u2 * (r * r / 2 - r * r * r * r / 4));
    }
    if (hi > lo && z > 1e-9)
      for (int n = 0; n < 20; n++) {
        double th = (n + .5) * M_PI / 20, r = .5 * (lo + hi - (hi - lo) * cos(th)), mu = sqrt(1 - r * r);
        double c = (r * r + z * z - k * k) / (2 * r * z);
        c = c > 1 ? 1 : c < -1 ? -1 : c;
        s += 2 * r * acos(c) * (1 - u1 * (1 - mu) - u2 * (1 - mu) * (1 - mu)) * (hi - lo) * .5 * sin(th) * M_PI / 20;
      }
    T[i] = s / nrm;
  }
  T[NZ - 1] = 0;
}

/* chi2 of the light around every transit. ev[7] per transit: planet, orbit, first point, points, exposure (d),
   scatter, sub-exposures. Each transit has its own cubic baseline and a depth free within sd, solved linearly. */
double chi2(const double *p, double M, double t0, double tend, double h, int nev, const double *ev,
            const double *t, const double *f, double sd) {
  double out[2 * 200 * 3], tab[2][NZ], dz[2], tot = 0;
  int cnt[2];
  if (transits(p, M, t0, tend, h, 200, out, cnt)) return 1e9;
  for (int i = 0; i < 2; i++) light_table(p[7 * i + 6], p[16], p[17], tab[i], &dz[i]);
  for (int e = 0; e < nev; e++) {
    const double *E = ev + 7 * e;
    int pl = E[0], o = E[1], s = E[2], n = E[3], ns = E[6];
    if (o >= cnt[pl]) return 1e9;
    double *q = out + (pl * 200 + o) * 3, b = q[1], v = q[2], k = p[7 * pl + 6], A[5][6] = {{0}}, yy = 0, tm = t[s + n / 2];
    for (int i = 0; i < n; i++) {
      double L = 0;
      for (int j = 0; j < ns; j++) {
        double d = t[s + i] - q[0] + E[4] * ((j + .5) / ns - .5), z = sqrt(b * b + v * v * d * d);
        if (z < 1 + k) {
          double u = z / dz[pl];
          int a = (int)u;
          if (a < NZ - 1) L += tab[pl][a] + (u - a) * (tab[pl][a + 1] - tab[pl][a]);
        }
      }
      L /= ns;
      double T = (t[s + i] - tm) / .4, c[5] = {1 - L, (1 - L) * T, (1 - L) * T * T, (1 - L) * T * T * T, -L}, y = f[s + i];
      for (int a = 0; a < 5; a++) { for (int g = a; g < 5; g++) A[a][g] += c[a] * c[g]; A[a][5] += c[a] * y; }
      yy += y * y;
    }
    A[4][4] += E[5] * E[5] / (sd * sd);
    double r = yy;
    for (int a = 0; a < 5; a++) { for (int g = 0; g < a; g++) A[a][g] = A[g][a]; }
    for (int a = 0; a < 5; a++)
      for (int g = a + 1; g < 5; g++) { double w = A[g][a] / A[a][a]; for (int c = a; c < 6; c++) A[g][c] -= w * A[a][c]; }
    for (int a = 0; a < 5; a++) r -= A[a][5] * A[a][5] / A[a][a];
    tot += r / (E[5] * E[5]);
  }
  return tot;
}
