"""Independent check, without triple.c or model.py: Gaia orbit with free Thiele-Innes constants and free velocity
elements, the best-fit system integrated with scipy's DOP853, and the turning rates turned into minutes by hand."""
import csv, json, os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares
H = os.path.dirname(os.path.abspath(__file__)); Q = json.load(open(H + "/results.json")); out = {}

def E_of(M, e):
    M = np.atleast_1d(np.mod(M + np.pi, 2 * np.pi) - np.pi); E = M.copy()
    for _ in range(200): E = E - .8 * (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E

# 1. outer orbit: positions and velocities each keep their own size and orientation
r = [q for q in csv.DictReader(open(H + "/data/rv.csv")) if q["rv_validity_flag"] == "True"]
t, v, s = (np.array([float(q[k]) for q in r]) for k in ("obs_time_rv", "radial_velocity", "radial_velocity_error")); s = np.hypot(s, .2)
a = [q for q in csv.DictReader(open(H + "/data/ast.csv")) if q["used"] == "1"]; g = lambda k: np.array([float(q[k]) for q in a])
ta, th, pf, al = (g("t_ns") + g("bary_ns")) / 86400e9, np.radians(g("theta")), g("plxf"), g("al"); sa = np.full(len(ta), .2)
def lin(D, y, s): x = np.linalg.lstsq(D / s[:, None], y / s, rcond=None)[0]; return x, (y - D @ x) / s
def parts(p):
    P, e, T = p; E = E_of(2 * np.pi * (ta - T) / P, e); X, Y = np.cos(E) - e, np.sqrt(1 - e * e) * np.sin(E); S, C = np.sin(th), np.cos(th); d = (ta - 2739.375) / 365.25
    xa, ra = lin(np.c_[S, C, pf, S * d, C * d, C * X, S * X, C * Y, S * Y], al, sa)
    E = E_of(2 * np.pi * (t - T) / P, e); nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    xv, rv = lin(np.c_[np.ones_like(t), np.cos(nu), np.sin(nu)], v, s); return xa, ra, xv, rv
f = least_squares(lambda p: np.r_[parts(p)[1], parts(p)[3]], [3400, .69, 3115], x_scale=[50, .01, 1]); P, e, T = f.x; xa, ra, xv, rv = parts(f.x)
A, B, F, W = xa[5:]; k, m = (A * A + B * B + F * F + W * W) / 2, A * W - B * F; j = np.sqrt(k * k - m * m); a0 = np.sqrt(j + k); inc = np.arccos(m / (j + k))
w_a = (np.arctan2(B - F, A + W) + np.arctan2(-B - F, A - W)) / 2; K = np.hypot(xv[1], xv[2]); w_v = np.arctan2(-xv[2], xv[1])
a1 = K * P * 86400 * np.sqrt(1 - e * e) / (2 * np.pi * np.sin(inc)) / 1.495978707e8
out["outer orbit"] = dict(P_d=round(P, 0), P_err=round(float(np.sqrt(np.linalg.inv(f.jac.T @ f.jac)[0, 0])), 0), e=round(e, 3), i_deg=round(np.degrees(inc), 1), a_from_positions_au=round(a0 / xa[2], 3), a_from_velocities_au=round(a1, 3),
    omega_from_positions_deg=round(np.degrees(w_a) % 180, 1), omega_from_velocities_deg=round(np.degrees(w_v) % 180, 1), rms_positions_mas=round(float(np.std(ra * sa)), 3), rms_velocities_kms=round(float(np.std(rv * s)), 2))
M1 = Q["best"]["bright_star_mass"][0]; fm = a1 ** 3 / (P / 365.25) ** 2
out["unseen mass for the fitted bright star"] = round(brentq(lambda x: x ** 3 / (M1 + x) ** 2 - fm, .01, 3), 3)

# 2. integrate the best-fit system with other code
p = Q["best_fit_parameters"]; GM = 2.959122082855911e-4; c = 173.1446326846693
def state(P, e, dt, i, O, w, M):
    n = 2 * np.pi / P; a = np.cbrt(GM * M / n / n); E = E_of(n * dt, e)[0]; q = np.sqrt(1 - e * e)
    Rz = lambda x: np.array([[np.cos(x), -np.sin(x), 0], [np.sin(x), np.cos(x), 0], [0, 0, 1]]); Rx = np.array([[1, 0, 0], [0, np.cos(i), -np.sin(i)], [0, np.sin(i), np.cos(i)]])
    R = Rz(O) @ Rx @ Rz(w); return R @ [a * (np.cos(E) - e), a * q * np.sin(E), 0], R @ [-a * np.sin(E) * n / (1 - e * np.cos(E)), a * q * np.cos(E) * n / (1 - e * np.cos(E)), 0]
rd = np.radians; m0, m1, m2 = p["Mp"] / (1 + p["q"]), p["Mp"] * p["q"] / (1 + p["q"]), p["M3"]; e1, w1 = np.hypot(p["h"], p["k"]), np.arctan2(p["k"], p["h"])
nu = np.pi / 2 - w1; E = 2 * np.arctan2(np.sqrt(1 - e1) * np.sin(nu / 2), np.sqrt(1 + e1) * np.cos(nu / 2)); tp = p["TA"] - (E - e1 * np.sin(E)) * p["P1"] / 2 / np.pi
d, u = state(p["P1"], e1, 1439. - tp, rd(p["i1"]), rd(p["O1"]), w1, m0 + m1); D, U = state(p["P2"], p["e2"], 1439. - p["T2"], rd(p["i2"]), rd(p["O2"]), rd(p["w2"]), m0 + m1 + m2)
TD = 6 * .14 * (p["q"] * (p["R0"] * .00465047) ** 5 + (p["R1"] * .00465047) ** 5 / p["q"])          # tides
def rhs(t, y):      # y: pair separation (0 minus 1), bright star minus pair centre
    d, D = y[:3], y[6:9]; r = np.sqrt(d @ d); mp = m0 + m1; r0, r1 = D - d * m1 / mp, D + d * m0 / mp; f0, f1 = r0 / (r0 @ r0) ** 1.5, r1 / (r1 @ r1) ** 1.5
    return np.r_[y[3:6], -GM * mp * d / r ** 3 * (1 + 6 * GM * mp / c / c / r + p["cq"] * 1e-9 / r / r + TD / r ** 5) + GM * m2 * (f0 - f1), y[9:], -GM * (mp + m2) * (m0 * f0 + m1 * f1) / mp]
ev = lambda t, y: y[0] * y[3] + y[1] * y[4]; ev.direction = 1
so = solve_ivp(rhs, (1439., 4346.), np.r_[d, u, D, U], method="DOP853", rtol=1e-12, atol=1e-15, events=ev, max_step=.3)
te, ye = so.t_events[0], so.y_events[0]; ok = np.hypot(ye[:, 0], ye[:, 1]) < .02; te, ye = te[ok], ye[ok]; tt = te - ye[:, 8] * m2 / (m0 + m1 + m2) / c; kind = np.where(ye[:, 2] > 0, "A", "B")
rows = list(csv.DictReader(open(H + "/eclipse_times.csv"))); N = {k: tt[kind == k] for k in "AB"}
oc = np.array([1440 * (float(r["btjd"]) - N[r["type"]][int(r["cycle"])]) for r in rows]); ref = np.array([float(r["obs_minus_model_min"]) for r in rows]); er = np.array([float(r["err_min"]) for r in rows])
out["eclipse times"] = dict(n=len(oc), largest_difference_from_audit_min=round(float(abs(oc - ref).max()), 3), chi2=round(float(((oc / np.hypot(er, .15)) ** 2).sum()), 1))

# 3. how many minutes the turning of the orbit is worth
e_med = Q["best"]["pair_eccentricity"][0]
def gap(w, e=e_med, P=p["P1"]):
    x = []
    for th in (np.pi / 2 - w, 3 * np.pi / 2 - w - 2 * np.pi): E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(th / 2), np.sqrt(1 + e) * np.cos(th / 2)); x.append((E - e * np.sin(E)) / 2 / np.pi)
    return ((x[0] - x[1]) % 1) * P
yr = (4290 - 2186) / 365.25; b = Q["best"]
out["gap change S32 to S106-109 from steady turning (min)"] = {k: round(1440 * (gap(w1 + np.radians(q * yr)) - gap(w1)), 1) for k, q in (("tides", b["tides_deg_per_yr"][0]), ("spin", b["spin_deg_per_yr"][0]), ("relativity", b["relativity_deg_per_yr"][0]))}
json.dump(out, open(H + "/check_results.json", "w"), indent=1, default=float); print(json.dumps(out, indent=1, default=float))
