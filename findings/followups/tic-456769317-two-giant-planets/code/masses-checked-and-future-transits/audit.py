#!/usr/bin/env python3
"""Independent check of TIC 456769317 (two giant planets) and a calendar of its transits.

Needs only the files beside it, numpy, scipy and matplotlib. Takes a few minutes.

  transits.csv        17 transits (15 complete, 2 cut off by data gaps): medians of three separate analyses
  orbits.csv          200 orbits drawn from the fit to the light itself (light_curve_fit.py)
  rivals.csv          the best solutions found for other kinds of system, and for forced masses

What it does:
  1. trends in transit length, and how badly steady periods fail
  2. refits the transit table with a three-body model, with the 15 Dec 2026 transit left out,
     and compares the prediction with the measurement; then fits all transits
  3. evaluates the rival solutions on the same table
  4. planet masses and sizes for the adopted star
  5. runs the 200 orbits from 1980 to 2110: when each planet crosses the star
  6. writes results.json and figure.webp

"python3 audit.py --refit-rivals" also polishes every rival before evaluating it (about an hour).
All times are BJD_TDB unless marked UTC. The star's mass is fixed at 0.95 Msun in the fits (as in
the parent finding); planet masses scale in proportion to it and the chords do not change.
"""
import csv
import datetime
import json
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, linprog

HERE = Path(__file__).resolve().parent
SLUG = HERE.name
ASSETS = HERE.parent.parent / "assets" / SLUG
G = 2.959122082855911e-4            # au^3 / Msun / day^2
MJUP, RSUN = 9.5458e-4, 0.00465047  # Msun, au
RJUP_PER_RSUN = 695700 / 71492
M_FIT = 0.95                        # Msun, the star's mass in all fits
STAR_M, STAR_R = (1.00, 0.04), (0.92, 0.02)   # adopted star (see the follow-up's text)
RA, DEC = 113.001354, -17.907778
OFF = 2457000.0
NAMES = ["inner", "outer"]

# ---------------------------------------------------------------- three-body model
# 8th-order symmetric composition of leapfrog steps with 17 stages (Kahan & Li 1997)
W = [0.13020248308889008088, 0.56116298177510838456, -0.38947496264484728641, 0.15884190655515560090,
     -0.39590389413323757734, 0.18453964097831570709, 0.25837438768632204729, 0.29501172360931029887,
     -0.60550853383003451170]
W = W + W[7::-1]

# parameters of one system: for each planet P, T, sqrt(e)cos w, sqrt(e)sin w, chord b, log10 mass
# (Jupiters), radius ratio k; then the outer planet's node (deg) and the star's radius (Rsun).
# They describe the orbits at the epoch (BJD - 2457000).
XSCALE = np.array([.001, .002, .02, .02, .05, .05, .002, .003, .004, .02, .02, .05, .05, .002, .5, .03])


def kepler(mu, q, node, epoch, R):
    P, T, sc, ss, b = q[:, :5].T
    e = sc**2 + ss**2
    w = np.arctan2(ss, sc)
    n = 2 * np.pi / P
    a = np.cbrt(mu / n**2)
    ci = b * R * RSUN / a * (1 + e * np.sin(w)) / (1 - e**2)
    si = np.sqrt(1 - ci**2)
    f = np.pi / 2 - w
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2))
    Mm = E - e * np.sin(E) + n * (epoch - T)
    E = Mm + e * np.sin(Mm)
    for _ in range(60):
        E = E - (E - e * np.sin(E) - Mm) / (1 - e * np.cos(E))
    s, rt = np.sqrt(1 - e**2), n / (1 - e * np.cos(E))
    out = []
    for u, v in ((a * (np.cos(E) - e), a * s * np.sin(E)), (-a * np.sin(E) * rt, a * s * np.cos(E) * rt)):
        x, y = np.cos(w) * u - np.sin(w) * v, np.sin(w) * u + np.cos(w) * v
        out.append(np.stack([np.cos(node) * x - np.sin(node) * y * ci,
                             np.sin(node) * x + np.cos(node) * y * ci, y * si], 1))
    return out


def start(par, epoch):
    par = np.atleast_2d(par)
    m = np.stack([np.full(len(par), M_FIT), 10**par[:, 5] * MJUP, 10**par[:, 12] * MJUP], 1)
    R = par[:, 15]
    zero = np.zeros(len(par))
    x1, v1 = kepler(G * (m[:, 0] + m[:, 1]), par[:, :7], zero, epoch, R)
    x2, v2 = kepler(G * m.sum(1), par[:, 7:14], np.radians(par[:, 14]), epoch, R)
    f = (m[:, 1] / (m[:, 0] + m[:, 1]))[:, None]      # the outer orbit is around the inner pair
    x = np.stack([0 * x1, x1, x2 + f * x1], 1)
    v = np.stack([0 * v1, v1, v2 + f * v1], 1)
    for q in (x, v):
        q -= (np.einsum("ni,nik->nk", m, q) / m.sum(1)[:, None])[:, None]
    return m, x, v


def step(m, x, v, h):
    h = np.broadcast_to(h, (len(x),))[:, None, None]
    for w in W:
        x = x + .5 * w * h * v
        a = np.zeros_like(x)
        for i, j in ((0, 1), (0, 2), (1, 2)):
            d = x[:, j] - x[:, i]
            g = G * d / ((d**2).sum(1)**1.5)[:, None]
            a[:, i] += m[:, j, None] * g
            a[:, j] -= m[:, i, None] * g
        v = v + w * h * a
        x = x + .5 * w * h * v
    return x, v


def along(x, v, i):
    return ((x[:, i, :2] - x[:, 0, :2]) * (v[:, i, :2] - v[:, 0, :2])).sum(1)


def passes(par, epoch, end, h=1.0):
    """Every pass of each planet in front of the star, up to `end` (may lie before the epoch).
    Returns for each planet an array [system, pass, (mid-time, chord, speed in star radii per day)]."""
    par = np.atleast_2d(par)
    m, x, v = start(par, epoch)
    back = end < epoch
    if back:
        v = -v
    span = abs(end - epoch)
    R = par[:, 15] * RSUN
    N = len(par)
    out = [np.full((N, int(span / q) + 20, 3), np.nan) for q in (16, 36)]
    count = np.zeros((2, N), int)
    old = [along(x, v, 1), along(x, v, 2)]
    t = 0.0
    while t < span:
        x2, v2 = step(m, x, v, h)
        for i in (1, 2):
            new = along(x2, v2, i)
            hit = np.flatnonzero((old[i - 1] < 0) & (new >= 0) & (x2[:, i, 2] > x2[:, 0, 2]))
            if len(hit):
                mm, xo, vo = m[hit], x[hit], v[hit]
                d = -old[i - 1][hit] / (new[hit] - old[i - 1][hit]) * h
                for _ in range(6):
                    xx, vv = step(mm, xo, vo, d)
                    u = vv[:, i, :2] - vv[:, 0, :2]
                    d = np.clip(d - along(xx, vv, i) / (u**2).sum(1), 0, h)
                xx, vv = step(mm, xo, vo, d)
                b = np.linalg.norm(xx[:, i, :2] - xx[:, 0, :2], axis=1) / R[hit]
                s = np.linalg.norm(vv[:, i, :2] - vv[:, 0, :2], axis=1) / R[hit]
                k = count[i - 1, hit]
                time = epoch - (t + d) if back else epoch + t + d
                out[i - 1][hit, k] = np.stack([time, b, s], 1)
                count[i - 1, hit] += 1
            old[i - 1] = new
        x, v = x2, v2
        t += h
    return out


def hours(b, s, k):
    return 48 / s * np.sqrt(np.maximum((1 + k)**2 - b**2, 0))


# ---------------------------------------------------------------- the measurements
def load_transits():
    rows = list(csv.DictReader(open(HERE / "transits.csv")))
    full = [r for r in rows if r["mid_bjd_tdb"]]
    D = dict(pl=np.array([NAMES.index(r["planet"]) for r in full]), orb=np.array([int(r["orbit"]) for r in full]))
    for key, col in dict(t="mid_bjd_tdb", te="mid_err_min", L="length_h", Le="length_err_h", b="chord", be="chord_err").items():
        D[key] = np.array([float(r[col]) for r in full])
    D["t"] -= OFF
    D["te"] /= 1440
    D["cut"] = [(NAMES.index(r["planet"]), int(r["orbit"]), float(r["first_contact_bjd_tdb"]) - OFF,
                 float(r["first_contact_err_min"]) / 1440) for r in rows if not r["mid_bjd_tdb"]]
    return D


def residuals(par, D, epoch, use=None, h=1.0):
    """Misfit of each system to times, lengths and chords, in units of their errors."""
    par = np.atleast_2d(par)
    use = np.ones(len(D["t"]), bool) if use is None else use
    tr = passes(par, epoch, 4392.0, h)
    M = np.stack([tr[p][:, o] for p, o in zip(D["pl"], D["orb"])], 1)
    k = par[:, [6, 13]][:, D["pl"]]
    bad = ~np.isfinite(M[..., 0])
    M = np.where(bad[..., None], [0., 9., 1.], M)
    r = [((M[..., 0] - D["t"]) / D["te"])[:, use], ((hours(M[..., 1], M[..., 2], k) - D["L"]) / D["Le"])[:, use],
         ((M[..., 1] - D["b"]) / D["be"])[:, use]]
    for p, o, first, err in D["cut"]:
        z = tr[p][:, o]
        r.append(((z[:, 0] - hours(z[:, 1], z[:, 2], par[:, 6 + 7 * p]) / 48 - first) / err)[:, None])
    r.append((par[:, [6, 13]] - .1215) / .002)        # radius ratios from the transit depths
    return np.nan_to_num(np.concatenate(r, 1), nan=1e4, posinf=1e4, neginf=-1e4), M


def fit(p0, D, epoch, use=None, fixed=(), nfev=40, h=1.0):
    free = np.array([i for i in range(16) if i not in fixed])

    def full(z):
        z = np.atleast_2d(z)
        q = np.repeat(np.asarray(p0, float)[None], len(z), 0)
        q[:, free] += z * XSCALE[free]
        return q

    def jac(z):
        dz = 1e-3 * np.eye(len(free))
        r = residuals(full(np.concatenate([z + dz, z - dz])), D, epoch, use, h)[0]
        return ((r[:len(free)] - r[len(free):]) / 2e-3).T

    s = least_squares(lambda z: residuals(full(z), D, epoch, use, h)[0][0], np.zeros(len(free)), jac=jac, max_nfev=nfev,
                      xtol=1e-7, ftol=1e-9, gtol=1e-6)
    J = jac(s.x)
    cov = np.linalg.inv(J.T @ J)
    return full(s.x)[0], 2 * s.cost, cov, free


# ---------------------------------------------------------------- helpers
def year(t):
    return 2019 + (np.asarray(t) - 1484.5) / 365.25


def utc(t):
    """BJD_TDB (minus 2457000) to the clock at Earth: light travel time across Earth's orbit and 69.2 s.
    Low-precision Earth position; good to about 10 s."""
    n = t + OFF - 2451545
    g = np.radians(357.528 + .9856003 * n)
    lam = np.radians(280.46 + .9856474 * n + 1.915 * np.sin(g) + .02 * np.sin(2 * g))
    r, ob = 1.00014 - .01671 * np.cos(g) - .00014 * np.cos(2 * g), np.radians(23.439)
    earth = -r * np.array([np.cos(lam), np.cos(ob) * np.sin(lam), np.sin(ob) * np.sin(lam)])
    a, d = np.radians(RA), np.radians(DEC)
    star = np.array([np.cos(d) * np.cos(a), np.cos(d) * np.sin(a), np.sin(d)])
    t = t - (earth @ star) * 499.005 / 86400 - 69.184 / 86400
    return (datetime.datetime(2000, 1, 1, 12) + datetime.timedelta(days=float(t + OFF - 2451545))).strftime("%Y-%m-%d %H:%M")


def summary(v, digits=2):
    v = np.asarray(v, float)
    v = v[np.isfinite(v)]
    return dict(zip(("low95", "median", "high95"), np.round(np.percentile(v, [2.5, 50, 97.5]), digits).tolist()))


def pm(v, digits=3):
    return [round(float(np.median(v)), digits), round(float(np.std(v)), digits)]


def steady_miss(n, t):
    """Smallest possible value of the largest timing miss (min) of a strictly steady period."""
    A = np.c_[np.ones(len(n)), n]
    y = t - t.mean()
    r = linprog([0, 0, 1], A_ub=np.r_[np.c_[A, -np.ones(len(n))], np.c_[-A, -np.ones(len(n))]], b_ub=np.r_[y, -y],
                bounds=[(None, None)] * 3, method="highs")
    return round(r.x[2] * 1440, 1)


def main():
    D = load_transits()
    out = {"star_mass_in_fits_msun": M_FIT}

    # 1. trends
    out["trends"] = {}
    for p in (0, 1):
        s = D["pl"] == p
        A = np.c_[np.ones(s.sum()), year(D["t"][s]) - 2023] / D["Le"][s, None]
        C = np.linalg.inv(A.T @ A)
        slope = (C @ A.T @ (D["L"][s] / D["Le"][s]))[1]
        out["trends"][NAMES[p]] = {"length_change_h_per_yr": [round(slope, 3), round(C[1, 1]**.5, 3)],
                                   "sigma": round(abs(slope) / C[1, 1]**.5, 1),
                                   "steady_period_misses_by_at_least_min": steady_miss(D["orb"][s], D["t"][s])}
    print("1. trends", json.dumps(out["trends"]), flush=True)

    # 2. refit of the table; the 15 Dec 2026 transit first left out
    O = np.array([[float(v) for v in r] for r in list(csv.reader(open(HERE / "orbits.csv")))[1:]])
    which, S = O[:, 0].astype(int), O[:, 1:17]
    S[:, [1, 8]] -= OFF
    p0 = np.median(S[which == 1], 0)
    new = (D["pl"] == 1) & (D["orb"] == 77)
    out["table_fit"] = {}
    for tag, use in (("without_15_Dec_2026", ~new), ("all_transits", None)):
        p, chi2, cov, free = fit(p0, D, 1490.0, use)
        rng = np.random.default_rng(1)
        q = p + rng.multivariate_normal(np.zeros(16), cov, 300) * XSCALE
        r = {"chi2": round(chi2, 1), "constraints": 3 * int((~new).sum() if use is not None else len(new)) + 4, "parameters": 16}
        for i in (0, 1):
            r[NAMES[i]] = {"mass_mjup": pm(10**q[:, 5 + 7 * i]), "eccentricity": pm(q[:, 2 + 7 * i]**2 + q[:, 3 + 7 * i]**2)}
        r["star_radius_rsun"] = pm(q[:, 15])
        if use is not None:
            dz = 1e-3 * np.diag(XSCALE)               # error of the prediction, propagated linearly
            t = passes(np.r_[p[None], p + dz, p - dz], 1490.0, 4392.0)[1][:, 77, 0]
            slope = (t[1:17] - t[17:]) / 2e-3
            r["predicted_bjd_tdb"], r["predicted_err_min"] = round(t[0] + OFF, 4), round(float(slope @ cov @ slope)**.5 * 1440, 1)
            r["measured_bjd_tdb"], r["measured_err_min"] = D["t"][new][0] + OFF, round(D["te"][new][0] * 1440, 1)
            r["miss_min"] = round(float((D["t"][new][0] - t[0]) * 1440), 1)
        out["table_fit"][tag] = r
        print("2.", tag, json.dumps(r), flush=True)
        p0 = p

    # 3. rivals, all on the table without the 15 Dec 2026 transit; a finer step, as some orbits are stretched
    rows = list(csv.DictReader(open(HERE / "rivals.csv")))
    Q = np.array([[float(r[k]) for k in PAR] for r in rows])
    Q[:, [1, 8]] -= OFF
    epoch = float(rows[0]["epoch_bjd_tdb"]) - OFF
    if "--refit-rivals" in sys.argv:
        Q = np.array([fit(q, D, epoch, ~new, fixed=(5,) if r["kind"] == "forced inner mass" else (), h=.25)[0] for q, r in zip(Q, rows)])
    chi2 = (residuals(Q, D, epoch, ~new, h=.25)[0]**2).sum(1)
    out["solutions_of_other_kinds"] = [
        {"kind": r["kind"], "name": r["name"], "chi2": round(c, 1), "masses_mjup": [round(float(10**q[i]), 2) for i in (5, 12)]}
        for r, q, c in zip(rows, Q, chi2.tolist())]
    for r in out["solutions_of_other_kinds"]:
        print("3.", r, flush=True)

    # 4. planets for the adopted star, from the orbits fitted to the light
    rng = np.random.default_rng(2)
    B = np.repeat(S, 200, 0)
    Ms, Rs = rng.normal(*STAR_M, len(B)), rng.normal(*STAR_R, len(B))
    out["light_curve_fit_at_0.95_msun"] = {}
    out["adopted"] = {"star_mass_msun": STAR_M, "star_radius_rsun": STAR_R}
    for i in (0, 1):
        m, k, e = 10**B[:, 5 + 7 * i], B[:, 6 + 7 * i], B[:, 2 + 7 * i]**2 + B[:, 3 + 7 * i]**2
        out["light_curve_fit_at_0.95_msun"][NAMES[i]] = {"mass_mjup": pm(m), "eccentricity": pm(e)}
        M, R = m * Ms / M_FIT, k * Rs * RJUP_PER_RSUN
        K = 28.4329 * M * Ms**(-2 / 3) * (B[:, 7 * i] / 365.25)**(-1 / 3) / np.sqrt(1 - e**2)
        out["adopted"][NAMES[i]] = {"mass_mjup": pm(M), "radius_rjup": pm(R), "density_g_cm3": pm(1.326 * M / R**3, 2),
                                    "velocity_half_swing_m_s": pm(K, 0)}
    print("4.", json.dumps(out["adopted"]), flush=True)

    # 5. calendar
    lo, hi = 1484.5 - 39 * 365.25, 1484.5 + 92 * 365.25          # 1980 to 2110
    fw, bw = passes(S, 1490.0, hi), passes(S, 1490.0, lo)
    tr = [np.concatenate([bw[i][:, ::-1], fw[i]], 1) for i in (0, 1)]
    edge, full = [], []
    for i in (0, 1):
        k = S[:, 6 + 7 * i, None]
        edge.append(tr[i][..., 1] < 1 + k)
        full.append(tr[i][..., 1] < 1 - k)
    yi, yo = year(tr[0][..., 0]), year(tr[1][..., 0])

    def first(y, cond):
        return np.array([a[c].min() if c.any() else np.nan for a, c in zip(y, cond)])

    def last(y, cond):
        return np.array([a[c].max() if c.any() else np.nan for a, c in zip(y, cond)])
    ok = np.isfinite(yo)
    seen = {"stopped_before_tess": first(yo, ok & ~edge[1] & (yo < 2010)), "started": first(yo, edge[1] & (yo > 2010)),
            "fully_on_the_star_from": first(yo, full[1] & (yo > 2015)), "partial_from": first(yo, ok & ~full[1] & (yo > 2030)),
            "stops": first(yo, ok & ~edge[1] & (yo > 2030)), "returns": first(yo, edge[1] & (yo > 2080))}
    seen["started"] = np.array([a[c].max() for a, c in zip(yo, ok & ~edge[1] & (yo < 2025))]) + S[:, 7] / 365.25
    out["outer_crossings"] = {k: summary(v) for k, v in seen.items()}
    mid = (yi > 2027) & (yi < 2060)
    miss = mid & ~edge[0]
    n_miss = miss.sum(1)
    ci = np.where(mid, tr[0][..., 1], -1)
    out["inner_crossings"] = {"partial_from": summary(first(yi, mid & ~full[0])), "fully_on_the_star_again": summary(last(yi, mid & ~full[0])),
                              "largest_chord": summary(ci.max(1), 3), "year_of_largest_chord": summary(yi[np.arange(len(S)), ci.argmax(1)]),
                              "share_of_orbits_that_miss_the_star": round(float((n_miss > 0).mean()), 3),
                              "same_by_light_curve_set": [round(float((n_miss[which == s] > 0).mean()), 2) for s in (1, 2)],
                              "first_miss": summary(first(yi, miss)), "last_miss": summary(last(yi, miss))}
    # one full turn of the orbital planes: from one largest outer chord to the next
    co = np.nan_to_num(tr[1][..., 1], nan=-1)
    a1 = np.where(yo < 2025, co, -1).argmax(1)
    a2 = np.where(yo > 2055, co, -1).argmax(1)
    cycle = yo[np.arange(len(S)), a2] - yo[np.arange(len(S)), a1]
    out["cycle_yr"] = summary(cycle, 1)
    lengths = {}
    for y in (2027, 2030, 2032, 2035):
        lengths[str(y)] = {}
        for i, yy in ((0, yi), (1, yo)):
            j = np.argmax(yy >= y, 1)
            z = tr[i][np.arange(len(S)), j]
            lengths[str(y)][NAMES[i]] = summary(hours(z[:, 1], z[:, 2], S[:, 6 + 7 * i]))
    out["length_h_of_first_transit_of_the_year"] = lengths
    both = {}
    for s in range(len(S)):
        for tb, bb, vb in tr[1][s][(yo[s] > 2027) & (yo[s] < 2041)]:
            j = np.nanargmin(abs(tr[0][s, :, 0] - tb))
            ta, ba, va = tr[0][s, j]
            ha, hb = hours(ba, va, S[s, 6]) / 48, hours(bb, vb, S[s, 13]) / 48
            a, b = max(ta - ha, tb - hb), min(ta + ha, tb + hb)
            if ha > 0 and hb > 0 and b > a:
                both.setdefault(round((tb - 5255.015) / 37.66), []).append((a, b))
    out["both_planets_on_the_star_2027_2040"] = [
        {"share_of_orbits": len(v) / len(S), "begins_utc": utc(np.median([a for a, _ in v])), "ends_utc": utc(np.median([b for _, b in v])),
         "overlap_min": summary([(b - a) * 1440 for a, b in v], 0)} for _, v in sorted(both.items())]
    nxt = []
    for i in (0, 1):
        for n in range(4 - i):
            j = np.argmax(tr[i][..., 0] > 4400, 1) + n
            t = tr[i][np.arange(len(S)), j, 0]
            nxt.append({"planet": NAMES[i], "mid_bjd_tdb": round(float(np.median(t)) + OFF, 4), "err_min": round(float(np.std(t) * 1440), 1),
                        "mid_utc_at_earth": utc(np.median(t))})
    out["next_transits"] = sorted(nxt, key=lambda r: r["mid_bjd_tdb"])
    out["new_transit_15_Dec_2026_utc"] = utc(D["t"][new][0])
    for k in ("outer_crossings", "inner_crossings", "cycle_yr", "length_h_of_first_transit_of_the_year", "both_planets_on_the_star_2027_2040", "next_transits"):
        print("5.", k, json.dumps(out[k]), flush=True)

    (HERE / "results.json").write_text(json.dumps(out, indent=1) + "\n")
    figure(D, S, tr, out)


PAR = ("P_inner_d,T_inner_bjd,sqrte_cosw_inner,sqrte_sinw_inner,chord_inner,log10_m_inner_mjup,k_inner,P_outer_d,T_outer_bjd,"
       "sqrte_cosw_outer,sqrte_sinw_outer,chord_outer,log10_m_outer_mjup,k_outer,node_outer_deg,star_radius_rsun").split(",")


def figure(D, S, tr, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                         "axes.titlesize": 11, "axes.titlelocation": "left", "legend.frameon": False})
    blue, rust, grey = "#1F5FA8", "#B8501B", "#6B6B6B"
    fig = plt.figure(figsize=(9, 7), layout="constrained")
    g = fig.add_gridspec(2, 2, height_ratios=[1, 1.05])
    # measured lengths against the model
    ax = fig.add_subplot(g[0, 0])
    grid = np.arange(2018.6, 2036, .1)
    for i, c, mk in ((0, blue, "o"), (1, rust, "s")):
        B = np.array([np.interp(grid, year(z[:, 0]), hours(z[:, 1], z[:, 2], k)) for z, k in
                      ((z[np.isfinite(z[:, 0])], k) for z, k in zip(tr[i], S[:, 6 + 7 * i]))])
        l, m, h = np.percentile(B, [2.5, 50, 97.5], axis=0)
        ax.fill_between(grid, l, h, color=c, alpha=.25, lw=0)
        ax.plot(grid, m, color=c, lw=1.5)
        s = D["pl"] == i
        ax.errorbar(year(D["t"][s]), D["L"][s], D["Le"][s], fmt=mk, ms=4, color=c, mec="white", mew=.5, elinewidth=1)
    ax.text(2030.3, 5.55, "Outer planet", color="#9A3F12", ha="right")
    ax.text(2030.2, 1.9, "Inner planet", color=blue, ha="right")
    ax.set(xlabel="Year", ylabel="Transit length (hours)", xlim=(2018.4, 2036), ylim=(0, 6.4), title="Lengths: measured points, model lines")
    ax.set_xticks([2020, 2025, 2030, 2035])
    # forced masses
    ax = fig.add_subplot(g[0, 1])
    f = [(r["masses_mjup"][0], r["chi2"]) for r in out["solutions_of_other_kinds"] if r["kind"] == "forced inner mass"]
    best = out["table_fit"]["without_15_Dec_2026"]
    f = sorted(f + [(best["inner"]["mass_mjup"][0], best["chi2"])])
    x, y = np.array(f).T
    ax.plot(x, y, color=grey, lw=1, zorder=1)
    ax.scatter(x, y, s=26, color=[blue if a == best["inner"]["mass_mjup"][0] else grey for a in x], zorder=2)
    ax.annotate("best fit", (best["inner"]["mass_mjup"][0], best["chi2"]), (1.6, 17), color=blue, va="center",
                arrowprops=dict(arrowstyle="-", color=blue, lw=.8, shrinkB=4))
    ax.axvspan(13, 80, color="0.9", zorder=0, lw=0)
    ax.text(32, 14, "brown\ndwarfs", ha="center", color=grey, fontsize=9)
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([.2, .5, 1, 2, 5, 13, 80], ["0.2", "0.5", "1", "2", "5", "13", "80"])
    ax.minorticks_off()
    ax.set_yticks([20, 100, 1000], ["20", "100", "1000"])
    ax.set(xlabel="Mass forced on the inner planet (Jupiters)", ylabel="Misfit to the transits (chi-squared)", ylim=(10, 6000),
           title="Lighter or heavier planets fit far worse")
    # chords 1985-2100
    ax = fig.add_subplot(g[1, :])
    kk = 1 + float(np.median(S[:, [6, 13]]))
    ax.axhspan(0, kk, color="#FFF3D6", zorder=0)
    ax.axhline(kk, color="#8A6D1B", lw=1, ls="--")
    ax.axvspan(2019, 2027, color="0.85", alpha=.8, zorder=0, lw=0)
    grid = np.arange(1985, 2101, .25)
    for i, c, ls in ((0, blue, "-"), (1, rust, (0, (6, 1.5)))):
        B = np.array([np.interp(grid, year(z[:, 0]), z[:, 1]) for z in (z[np.isfinite(z[:, 0])] for z in tr[i])])
        l, m, h = np.percentile(B, [2.5, 50, 97.5], axis=0)
        ax.fill_between(grid, l, h, color=c, alpha=.25, lw=0)
        ax.plot(grid, m, color=c, lw=1.8, ls=ls)
    ax.text(2001.5, 1.6, "Outer planet", color="#9A3F12", ha="center")
    ax.text(2003.5, .33, "Inner planet", color=blue, ha="center")
    ax.text(2023, .05, "TESS\ndata", ha="center", fontsize=9)
    ax.text(2099, 1.62, "misses the star", ha="right", color="#6B5312", fontsize=9)
    ax.text(2050, .05, "crosses the star", ha="center", color="#6B5312", fontsize=9)
    ax.set(xlim=(1985, 2100), ylim=(0, 1.78), xlabel="Year", ylabel="Distance from the star's centre\nin mid-transit (star radii)",
           title="The planets take turns drifting towards the star's edge")
    ASSETS.mkdir(parents=True, exist_ok=True)
    fig.savefig(ASSETS / "figure.webp", dpi=170, pil_kwargs={"quality": 82, "method": 6})
    plt.close(fig)


if __name__ == "__main__":
    main()
