"""Which companions fit the orbit when mass and light share are tested together?

Prompted by the correction of Tharindu Jayasinghe (@tjayasinghe, follow-up joint-mass-light-and-rvs-forecast); own code.
A: Gaia's published AstroSpectroSB1 orbit with its covariance.  B: the epoch positions (his ASTROMETRY.csv, from Gaia DR4)
and epoch velocities themselves.  python3 joint_test.py  (numpy, scipy; about 20 s) -> joint_results.json"""
import csv, json, re
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares

H = Path(__file__).resolve().parent
EPOCH = H.parents[1] / "followups" / H.name / "code" / "joint-mass-light-and-rvs-forecast" / "ASTROMETRY.csv"
rd = lambda f: list(csv.DictReader(open(f, encoding="utf-8-sig")))
u = json.load(open(H / "results.json"))["uv"]["companion_abs_mag"]
MN, sN, MF, sF = u["NUV"], u["NUV_err"], u["FUV"], u["FUV_err"]
star = rd(H / "star.csv")[0]; BIAS = -float(star["tentative_parallax_bias"])
MGtot = float(star["phot_g_mean_mag"]) + 5 * np.log10((float(star["parallax"]) + BIAS) / 100)
M1 = (0.628, 0.013); AU = 1.495978707e8; out = {}

# ---------- white-dwarf light (share of the observed total G) that reproduces the ultraviolet, against total mass ----------
T = np.arange(4500, 34001, 20.); g = {}
for r in rd(H / "montreal_da.csv"):
    try: g.setdefault(float(r["mass"]), []).append([float(r[k]) for k in ("teff", "G3", "NUV", "FUV")])
    except ValueError: pass
ms = np.array(sorted(g)); tab = np.array([[np.interp(T, *np.array(sorted(g[m])).T[[0, c]]) for c in (1, 2, 3)] for m in ms])
fl = lambda x: 10 ** (-.4 * x)


def at(m):
    j = np.clip(np.searchsorted(ms, m) - 1, 0, len(ms) - 2); w = (m - ms[j]) / (ms[j + 1] - ms[j]); return (1 - w) * tab[j] + w * tab[j + 1]


def pair(m1, m2):
    a, b = fl(at(m1)), fl(at(m2)); N = -2.5 * np.log10(a[1][:, None] + b[1]); F = -2.5 * np.log10(a[2][:, None] + b[2])
    c = ((N - MN) / sN) ** 2 + ((F - MF) / sF) ** 2; i, j = np.unravel_index(np.argmin(c), c.shape); return (a[0][i] + b[0][j]) / fl(MGtot), T[i], T[j]


def single(m):
    a = at(m); i = np.argmin(abs(a[2] - MF)); return fl(a[0][i]) / fl(MGtot), T[i], T[i]


mt = np.arange(.95, 1.33, .02)
curves = {"no light": None, "one white dwarf, far-UV only": [single(min(m, 1.3)) for m in mt], "two equal white dwarfs": [pair(m / 2, m / 2) for m in mt], "0.40 Msun + the rest": [pair(.4, m - .4) for m in mt]}
light = {k: (lambda m, y=np.array([x[0] for x in v]) if v else np.zeros(len(mt)): np.interp(m, mt, y)) for k, v in curves.items()}

# ---------- A: published orbit ----------
o = rd(H / "orbit_dr4.csv")[0]
nm = "ra dec parallax pmra pmdec period t_periastron eccentricity inclination arg_periastron pos_ascending_node semi_major_axis center_of_mass_velocity semi_amplitude_primary".split()
sg = np.array([float(o[n + "_error"]) for n in nm]); mu = np.array([0, 0] + [float(o[n]) for n in nm[2:]])
c = iter(float(x) for x in re.findall(r"[-+0-9.eE]+", o["correlations"])); C = np.eye(14)
for j in range(1, 14):
    for i in range(j): C[i, j] = C[j, i] = next(c)
V = C * np.outer(sg, sg); L = np.linalg.cholesky(V)


def reduce(x, m1):
    pl, P, e, i, a0, K = (x[..., nm.index(n)] for n in ("parallax", "period", "eccentricity", "inclination", "semi_major_axis", "semi_amplitude_primary"))
    a1 = K * P * 86400 * np.sqrt(1 - e * e) / (2 * np.pi * np.sin(np.radians(i))) / AU; f = a1 ** 3 / (P / 365.25) ** 2; m = np.ones(np.shape(f))
    for _ in range(40): m = m - (m ** 3 / (m1 + m) ** 2 - f) / (m * m * (m + 3 * m1) / (m1 + m) ** 3)
    return m, m / (m + m1) * (1 - a0 / (pl + BIAS) / a1), K


rng = np.random.default_rng(7); X = rng.multivariate_normal(mu, V, 1_000_000); m, b, _ = reduce(X, rng.normal(*M1, len(X)))
q = lambda v, n=3: [round(float(x), n) for x in np.percentile(v, [50, 16, 84])]
out["draws"] = {"mass": q(m), "correlation_mass_light": round(float(np.corrcoef(m, b)[0, 1]), 3), "mass_if_light_not_negative": q(m[b >= 0]), "mass_for_light_1.8_to_2.0_percent": q(m[(b > .018) & (b < .02)])}


def costA(fb, hold=None):
    def r(z):
        mm, bb, _ = reduce(mu + L @ z[:14], M1[0] + M1[1] * z[14]); return np.r_[z, (bb - fb(mm)) / 2e-5, [] if hold is None else (mm - hold) / 2e-4]
    z = least_squares(r, np.zeros(15), max_nfev=400).x; return float(z @ z), reduce(mu + L @ z[:14], M1[0] + M1[1] * z[14])


out["published_orbit"] = {}
for k, f in light.items():
    x, (mm, bb, kk) = costA(f); out["published_orbit"][k] = dict(cost=round(x, 2), mass=round(float(mm), 3), light_percent=round(float(100 * bb), 2), K=round(float(kk), 2), draws_there_relative_to_no_light=round(float(np.mean(abs(b - f(m)) < 1e-3) / np.mean(abs(b) < 1e-3)), 2))
out["published_orbit"]["two equal white dwarfs held at 1.063 Msun"] = dict(cost=round(costA(light["two equal white dwarfs"], 1.063)[0], 1))

# ---------- B: epoch data ----------
arr = lambda s: np.array([(x.strip() == "true") if x.strip() in ("true", "false") else float(x) for x in s.strip("()").split(",")])
D = []
for r in rd(EPOCH):
    k = arr(r["used_by_agis_al"]).astype(bool)
    if not k.any(): continue
    w = arr(r["centroid_pos_error_al"])[k] ** -2; av = lambda n: np.average(arr(r[n])[k], weights=w)
    D.append([(av("obs_time_tcb") + float(r["obs_time_bary_corr"])) / 86400e9, np.radians(av("scan_pos_angle")), float(r["parallax_factor_al"]), av("centroid_pos_al"), w.sum() ** -.5])
ta, th, pf, y, es = np.array(sorted(D)).T; rv = rd(H / "rv_epochs.csv"); tv, v, ev = (np.array([float(r[n]) for r in rv]) for n in ("obs_time_rv", "radial_velocity", "radial_velocity_error"))
S, Co, dt = np.sin(th), np.cos(th), (ta - 2739.375) / 365.25


def kepler(t, P, e):
    M = np.mod(2 * np.pi * t / P + np.pi, 2 * np.pi) - np.pi; E = M + .8 * np.sign(M) * e
    for _ in range(100): E = E - .9 * (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E


def resid(p, fb, floor, m1p, full=False):
    P, e, Tp, i, w, O, m, m1 = p[:8]; b = p[8] if fb is None else float(fb(m)); f = m / (m + m1); a1 = (m + m1) ** (1 / 3) * (P / 365.25) ** (2 / 3) * f
    E = kepler(ta - Tp, P, e); x, yy = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); cO, sO, cw, sw, ci = np.cos(O), np.sin(O), np.cos(w), np.sin(w), np.cos(i)
    d = a1 * (1 - b / f) * (((cO * cw - sO * sw * ci) * x + (-cO * sw - sO * cw * ci) * yy) * Co + ((sO * cw + cO * sw * ci) * x + (-sO * sw + cO * cw * ci) * yy) * S)
    s = np.hypot(es, floor); A = np.c_[S, Co, dt * S, dt * Co, pf + d] / s[:, None]; Y = (y - BIAS * d) / s; ra = Y - A @ np.linalg.lstsq(A, Y, rcond=None)[0]
    E = kepler(tv - Tp, P, e); nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); K = 2 * np.pi * a1 * np.sin(i) * AU / (P * 86400 * np.sqrt(1 - e * e))
    z = v - K * (np.cos(nu + w) + e * np.cos(w)); r = np.r_[ra, (z - np.average(z, weights=ev ** -2)) / ev, (m1 - m1p[0]) / m1p[1]]
    return (r, K, b) if full else r


def fit(fb, floor, m1p=M1):
    n = fb is None; best = None
    for flip in (0, np.pi):
        z = np.array([1757.4, .77, 3441.1, np.radians(106.5), np.radians(81.1) + flip, np.radians(287.4) + flip, 1.1, .628] + [0.] * n)
        s = least_squares(resid, z, args=(fb, floor, m1p), bounds=([1500, .6, 3420, 1.5, -1, 3, .5, .4] + [-.3] * n, [2000, .9, 3460, 2.2, 6, 10, 2., 1.1] + [.4] * n), x_scale=[2, .004, 1, .002, .004, .002, .05, .013] + [.02] * n, max_nfev=400)
        if best is None or s.cost < best.cost: best = s
    return best


out["epoch_data"] = {}
for floor in (.05, .10, .15):
    s0 = fit(None, floor); er = np.sqrt(np.diag(np.linalg.inv(s0.jac.T @ s0.jac))); e = {"free light": dict(chi2=round(2 * s0.cost, 1), points=len(ta) + len(tv), mass=[round(s0.x[6], 3), round(er[6], 3)], light_percent=[round(100 * s0.x[8], 2), round(100 * er[8], 2)])}
    for k, f in light.items():
        s = fit(f, floor); _, K, bb = resid(s.x, f, floor, M1, True); e[k] = dict(delta_chi2=round(2 * (s.cost - s0.cost), 2), mass=round(s.x[6], 3), light_percent=round(100 * bb, 2), K=round(K, 2))
    out["epoch_data"][f"position floor {floor:.2f} mas"] = e

# ---------- velocity change around a close approach ----------
t = np.arange(-120, 200, .25); P, e = float(o["period"]), float(o["eccentricity"]); w = np.radians(float(o["arg_periastron"])); E = kepler(t, P, e)
nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2)); z = float(o["center_of_mass_velocity"]) + float(o["semi_amplitude_primary"]) * (np.cos(nu + w) + e * np.cos(w)); i, j = np.argmax(z), np.argmin(z)
out["velocity_swing"] = dict(max_kms=round(z[i], 1), max_day=float(t[i]), min_kms=round(z[j], 1), min_day=float(t[j]), change_kms=round(z[i] - z[j], 1), days=float(t[j] - t[i]), largest_change_in_42_days=round(float(np.max(z[:-168] - z[168:])), 1))
json.dump(out, open(H / "joint_results.json", "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
