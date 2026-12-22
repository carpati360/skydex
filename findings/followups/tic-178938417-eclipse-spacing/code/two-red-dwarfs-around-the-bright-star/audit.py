"""Three-body test of the changing eclipse spacing of TIC 178938417.

  audit.py search   all orientations of the pair's orbit, full model        -> work/modes.jsonl
  audit.py tests    velocity limit, refits with one ingredient removed,
                    held-out eclipses, blind prediction of 2026              -> work/tests.json
  audit.py sample   posterior of the best solution, two separate chains      -> work/chain_*.npz
  audit.py summary  results.json, eclipse_times.csv, forecast.csv
Run in this order from a clone of the Skydex repository (about 70 min on two cores; needs gcc, numpy, scipy)."""
import csv, json, os, sys, time
import multiprocessing as mp
import numpy as np
from scipy.optimize import brentq, least_squares
import model
from model import *

WORK = os.environ.get("TRIPLE_WORK", os.path.join(HERE, "work"))
os.makedirs(WORK, exist_ok=True)
G, X = load_gaia(), load_eclipses()
R = np.radians
START_OUTER = [.88, .47, 3500, .695, 1312.8, 50.55, 238.4, 232.6]


def jacobian(fun, d=2e-3):
    def jac(p):
        J = []
        for k in range(len(p)):
            e = np.zeros(len(p)); e[k] = d * SCALE[k]
            J.append((fun(np.clip(p + e, LO, HI)) - fun(np.clip(p - e, LO, HI))) / (2 * e[k]))
        return np.array(J).T
    return jac


def fit(p, X, prior=PRIOR, nfev=50, rounds=3):
    f = lambda q: residuals(q, G, X, prior)
    for _ in range(rounds):
        s = least_squares(f, np.clip(p, LO + 1e-9, HI - 1e-9), jac=jacobian(f), x_scale=SCALE, bounds=(LO, HI), max_nfev=nfev)
        p = s.x
        if s.status:
            break
    return s


def tilt(x):
    return np.degrees(np.arccos(np.cos(R(x[7])) * np.cos(R(x[12])) + np.sin(R(x[7])) * np.sin(R(x[12])) * np.cos(R(x[8] - x[13]))))


# ---------- search ----------
def search_one(a):
    O1, i1, k1 = a
    z = START_OUTER
    p = np.array([z[0], z[1], .9, 5.9753, .12, k1, 1443.004, i1, O1, *z[2:], .01, .25, .25, .3])
    def gap(h):
        q = p.copy(); q[4] = h; q[0] = 1e-6
        o = eclipses(q, 1470.); a = o[o[:, 1] == 0, 0]; b = o[o[:, 1] == 1, 0]; b = b[b < a[-1]]
        return a[-1] - b[-1] - 2.526
    p[4] = brentq(gap, -.5, .5)
    s = fit(p, X)
    print('start', a, 'chi2 %.1f tilt %.1f' % (2 * s.cost, tilt(s.x)), flush=True)
    return [2 * s.cost, tilt(s.x), list(s.x)]


def search():
    jobs = [(O, i, (.58, .66)[(O // 30 + j) % 2]) for O in range(0, 360, 30) for j, i in enumerate((89.4, 90.6))]
    with mp.get_context("spawn").Pool(2) as pool:
        r = sorted(pool.imap_unordered(search_one, jobs), key=lambda q: q[0])
    keep = []
    for c, t, x in r:
        if not any(abs((x[8] - y[8] + 180) % 360 - 180) < 6 and (x[7] > 90) == (y[7] > 90) for _, _, y in keep):
            keep.append([c, t, x]); err = timing_error(np.array(x)); assert err < .05, 'integration too coarse: %g min' % err
            print("chi2 %.1f  tilt %.1f  node %.1f  i %.2f  M_bright %.3f  spin term %.2f  e %.3f  timing error %.4f min" % (c, t, x[8] % 360, x[7], x[0], x[18], np.hypot(x[4], x[5]), err), flush=True)
    open(f"{WORK}/modes.jsonl", "w").write("\n".join(json.dumps(k) for k in keep) + "\n")


def modes():
    return [json.loads(l) for l in open(f"{WORK}/modes.jsonl")]


# ---------- tests ----------
SEC = [(5,), (32,), (98,), (106, 107, 108, 109)]


def gaps(t):
    d = {}
    for x, u in zip(X, t):
        d.setdefault((int(x[0]), int(x[1])), {})[int(x[2])] = u
    g = [1440 * np.median([v[0] - v[1] for (s, _), v in d.items() if s in S]) for S in SEC]
    return [round(a - g[1], 2) for a in g]


def switches(rel=1., pull=1, ltt=1, k2=.14):
    model.REL, model.K2 = rel, k2; L.settide(pull); L.setltt(ltt)


def tests():
    out, M = {}, modes()
    best = np.array(M[0][2])
    # 1. does the bright star move with the eclipse period?
    _, ra, g, rr = gaia_parts(best, G)
    v, t = rr * G["ev"], G["tr"]
    D = np.c_[np.ones_like(t), np.cos(2 * np.pi * (t - 1443.004) / 5.97535), np.sin(2 * np.pi * (t - 1443.004) / 5.97535)]
    x, _ = solve(D, v, G["ev"]); C = np.linalg.inv((D / G["ev"][:, None]).T @ (D / G["ev"][:, None]))
    out["bright_star_K_at_eclipse_period_kms"] = [round(np.hypot(x[1], x[2]), 2), round(np.sqrt((C[1, 1] + C[2, 2]) / 2), 2)]
    out["K_expected_if_partner_0.1Msun_kms"] = round(212.9 * .1 / (.98 ** (2 / 3)) * 5.97535 ** (-1 / 3) / np.sqrt(1 - .604 ** 2), 1)
    # 2. what drives the change of the gap, in every solution
    cases = [("full model", 1, {}), ("third star's pull off", 1, dict(pull=0)), ("tides and spin off", 0, dict(k2=0.)),
             ("relativity off", 1, dict(rel=0.)), ("third star only", 0, dict(rel=0., k2=0.))]
    out["gap_vs_S32_min"] = {"sectors": ["5", "32", "98", "106-109"], "observed": gaps(X[:, 3]), "solutions": []}
    for c, tl, x in M:
        r = dict(chi2=round(c, 1), tilt_deg=round(tl, 1))
        for name, cq, kw in cases:
            q = np.array(x); q[18] *= cq; switches(**kw); r[name] = gaps(eclipse_parts(q, X, shapes=False)[1][:, 0])
        out["gap_vs_S32_min"]["solutions"].append(r)
    switches()
    # 3. refits with one ingredient removed
    def refit(first, change=lambda q: q, **k):               # best refit over the leading orientations, run to convergence
        r = [fit(change(np.array(m[2])), X, rounds=8, **k) for m in M[:first]]
        return min(r, key=lambda q: q.cost)
    out["refit_chi2"] = {"full": round(M[0][0], 1)}
    switches(pull=0); s = refit(1); out["refit_chi2"]["no pull of the third star"] = round(2 * s.cost, 1)
    switches(ltt=0); s = refit(3); out["refit_chi2"]["no light-travel time"] = round(2 * s.cost, 1); out["no_light_travel_status"] = int(s.status)
    switches(k2=0.); hi = HI[18]; HI[18] = 1e-6
    s = refit(3, lambda q: np.r_[q[:18], 0.]); HI[18] = hi
    out["refit_chi2"]["no tides, no spin"] = round(2 * s.cost, 1); out["no_tides_eccentricity"] = round(float(np.hypot(s.x[4], s.x[5])), 3)
    switches(k2=0., rel=0.); HI[18] = 1e-6
    s = refit(3, lambda q: np.r_[q[:18], 0.]); HI[18] = hi; switches()
    out["refit_chi2"]["third star's pull only (no tides, spin or relativity)"] = round(2 * s.cost, 1)
    s = refit(3, prior={}); C = np.linalg.pinv(s.jac.T @ s.jac)
    out["without_mass_prior"] = {"chi2": round(2 * s.cost, 1), "bright": [round(s.x[0], 2), round(C[0, 0] ** .5, 2)], "pair": [round(s.x[1], 2), round(C[1, 1] ** .5, 2)], "tilt_deg": round(float(tilt(s.x)), 1)}
    # 4. eclipses that are not in windows.csv, so were not fitted: the parent's own times
    have = {tuple(int(q) for q in x[:3]) for x in X}
    H = [(int(r["sector"]), int(r["cycle"]), 0 if r["kind"] == "A" else 1, float(r["center"])) for r in rows(f"{WINDOWS}/raw.csv")]
    par = {h[:3]: h[3] for h in H}
    d = np.array([1440 * (x[3] - par[tuple(int(q) for q in x[:3])]) for x in X if tuple(int(q) for q in x[:3]) in par])
    out["our_times_minus_parent_min"] = dict(mean=round(d.mean(), 2), sd=round(d.std(), 2), n=len(d))
    H = np.array([[*h, (.45 if h[2] == 0 else 1.8) / 1440] for h in H if h[:3] not in have])
    rt, m = eclipse_parts(best, H, shapes=False)
    out["held_out"] = dict(n=len(H), chi2=round(float(rt @ rt), 1), obs_minus_model_min=[round(1440 * q, 1) for q in H[:, 3] - m[:, 0]])
    # 5. fit without 2026, predict 2026 (first three solutions)
    E, F = X[X[:, 0] <= 98], X[X[:, 0] > 98]; f = lambda q: residuals(q, G, E); h = 2e-3 * SCALE; out["blind_2026"] = []
    for c, tl, x in M[:3]:
        s = fit(np.array(x), E, nfev=80); C = np.linalg.pinv(s.jac.T @ s.jac); m = eclipse_parts(s.x, F, shapes=False)[1][:, 0]
        P = np.array([(eclipse_parts(s.x + h * (np.arange(19) == k), F, shapes=False)[1][:, 0] - m) / h[k] for k in range(19)]).T
        V = P @ C @ P.T + np.diag(F[:, 4] ** 2 + (.15 / 1440) ** 2); d = F[:, 3] - m
        w = np.where(F[:, 2] == 0, 1. / (F[:, 2] == 0).sum(), -1. / (F[:, 2] == 1).sum())       # mean gap
        out["blind_2026"].append(dict(tilt_deg=round(tilt(s.x), 1), n=len(F), chi2=round(float(d @ np.linalg.solve(V, d)), 1), mean_offset_min=round(1440 * d.mean(), 1),
            offset_error_min=round(1440 * np.sqrt(np.ones(len(F)) @ V @ np.ones(len(F))) / len(F), 1), gap_obs_minus_pred_min=round(1440 * w @ d, 1), gap_error_min=round(1440 * np.sqrt(w @ V @ w), 1)))
    json.dump(out, open(f"{WORK}/tests.json", "w"), indent=1, default=float)
    print(json.dumps(out, indent=1, default=float))


# ---------- posterior ----------
def sample_one(a):
    name, p, nstep, seed = a
    p = np.array(p); f = lambda q: residuals(q, G, X)
    def lp(q):
        if np.any(q <= LO) or np.any(q >= HI): return -np.inf
        v = -.5 * float((f(q) ** 2).sum()); return v if np.isfinite(v) else -np.inf
    rng = np.random.default_rng(seed); nd, nw = len(p), 48
    J = jacobian(f)(p); w, V = np.linalg.eigh(np.linalg.pinv(J.T @ J + np.diag(1e-6 / SCALE ** 2)))
    S = V * np.sqrt(np.clip(w, 0, None))
    W = np.clip([p + S @ rng.normal(size=nd) * .5 for _ in range(nw)], LO + 1e-6 * SCALE, HI - 1e-6 * SCALE)
    P = np.array([lp(q) for q in W]); ch, cl = np.zeros((nstep, nw, nd)), np.zeros((nstep, nw))
    for s in range(nstep):
        for h in (0, 1):
            ot = np.arange(1 - h, nw, 2)
            for i in range(h, nw, 2):
                if rng.random() < .3:                     # stretch move
                    z = (rng.random() * (2 ** .5 - .5 ** .5) + .5 ** .5) ** 2; j = rng.choice(ot)
                    q = W[j] + z * (W[i] - W[j]); lq = (nd - 1) * np.log(z)
                else:                                     # differential move
                    a, b = rng.choice(ot, 2, replace=False); g = 1. if rng.random() < .1 else 2.38 / np.sqrt(2 * nd) * rng.uniform(.5, 1.2)
                    q = W[i] + g * (W[a] - W[b]) + rng.normal(size=nd) * 1e-4 * SCALE; lq = 0
                l = lp(q)
                if np.log(rng.random()) < l + lq - P[i]: W[i], P[i] = q, l
        ch[s], cl[s] = W, P
    np.savez_compressed(f"{WORK}/chain_{name}.npz", ch=ch, cl=cl)


def sample(nstep=800):
    M = modes()
    with mp.get_context("spawn").Pool(2) as pool:
        pool.map(sample_one, [("best", M[0][2], nstep, 100), ("repeat", M[0][2], nstep, 102)])


# ---------- summary ----------
def q3(v, n=3):
    a = np.percentile(v, [50, 16, 84]); return [round(float(x), n) for x in a]


def derived(c):
    e = np.hypot(c[:, 4], c[:, 5]); a = (c[:, 1] ) ** (1 / 3) * (c[:, 3] / 365.25) ** (2 / 3); pl = a * (1 - e * e)
    spin = 2 * np.pi * c[:, 18] * 1e-9 / pl ** 2; gr = 6 * np.pi * GG * c[:, 1] / (CLIGHT ** 2 * pl)
    r0, r1 = c[:, 16] * RSUN / a, c[:, 17] * RSUN / a
    fe = (1 + 1.5 * e ** 2 + .125 * e ** 4) / (1 - e ** 2) ** 5
    tide = 2 * np.pi * 15 * model.K2 * fe * (c[:, 2] * r0 ** 5 + r1 ** 5 / c[:, 2])
    yr = 365.25 / c[:, 3]; dg = np.degrees
    a2 = (c[:, 0] + c[:, 1]) ** (1 / 3) * (c[:, 9] / 365.25) ** (2 / 3)
    return dict(bright_star_mass=c[:, 0], pair_mass=c[:, 1], pair_period_d=c[:, 3], pair_eccentricity=e, pair_inclination_deg=c[:, 7],
                pair_semimajor_axis_rsun=a / RSUN, radius_1_rsun=c[:, 16], radius_2_rsun=c[:, 17],
                outer_period_d=c[:, 9], outer_eccentricity=c[:, 10], outer_periastron_btjd=c[:, 11], outer_inclination_deg=c[:, 12],
                outer_semimajor_axis_au=a2, outer_periastron_distance_au=a2 * (1 - c[:, 10]),
                pair_light_share_G=c[:, 15], orbit_tilt_deg=tilt(c.T), tides_deg_per_yr=dg(tide) * yr, spin_deg_per_yr=dg(spin) * yr, relativity_deg_per_yr=dg(gr) * yr)


CLIGHT = 173.1446326846693


def btjd2iso(t):
    return str(np.datetime64("2014-12-08T12:00") + np.timedelta64(int(round(t * 1440)), "m")).replace("T", " ")


def summary():
    res, F = {}, {}
    for name in ("best", "repeat"):
        z = np.load(f"{WORK}/chain_{name}.npz"); n = len(z["ch"]); ch, cl = z["ch"][n // 3:], z["cl"][n // 3:]
        h = len(ch) // 2; W = ch.reshape(-1, ch.shape[2])
        drift = np.abs(ch[:h].reshape(-1, ch.shape[2]).mean(0) - ch[h:].reshape(-1, ch.shape[2]).mean(0)) / W.std(0)
        d = {k: q3(v, 4) for k, v in derived(W).items()}
        d["min_chi2"] = round(float(-2 * z["cl"].max()), 1); d["chain_half_drift_sigma_max"] = round(float(drift.max()), 2)
        err = max(timing_error(q) for q in W[:: len(W) // 20]); assert err < .05, 'integration too coarse: %g min' % err
        d['timing_error_max_min'] = round(err, 4); rng = np.random.default_rng(1); pick = W[rng.choice(len(W), 200, replace=False)]
        ev = [eclipses(p, 5150.) for p in pick]
        F[name] = {k: np.array([[*e[e[:, 1] == k][:600, 0]] for e in ev]) for k in (0, 1)}
        res[name] = d
    out = dict(solutions=[dict(chi2=round(c, 1), tilt_deg=round(t, 1), bright_star_mass=round(x[0], 3)) for c, t, x in modes()],
               data_points=dict(gaia_positions=len(G["t"]), gaia_velocities=len(G["tr"]), eclipses=len(X), values_per_eclipse=3),
               best_fit_parameters={n: float(v) for n, v in zip(NAMES, modes()[0][2])}, tests=json.load(open(f"{WORK}/tests.json")), **res)
    json.dump(out, open(f"{HERE}/results.json", "w"), indent=1, default=float)
    b = np.array(modes()[0][2]); m = eclipse_parts(b, X)[3][:, 0]
    with open(f"{HERE}/eclipse_times.csv", "w") as f:
        f.write("sector,cycle,type,btjd,err_min,obs_minus_model_min,fwhm_min,fwhm_err_min,depth_ppt,depth_err_ppt\n")
        for x, u in zip(X, m):
            f.write("%d,%d,%s,%.5f,%.2f,%.2f,%.1f,%.1f,%.2f,%.2f\n" % (x[0], x[1], "AB"[int(x[2])], x[3], x[4] * 1440, (x[3] - u) * 1440, x[5] * 1440, x[6] * 1440, x[7], x[8]))
    alt = [eclipses(np.array(x), 5150.) for _, _, x in modes()[:4]]          # best fits of the other tilts
    lines = []
    for k in (0, 1):
        A = F["best"][k]
        for j in range(A.shape[1]):
            md = np.median(A[:, j])
            if 4374 <= md <= 5136:
                o = [1440 * (e[e[:, 1] == k][j, 0] - alt[0][alt[0][:, 1] == k][j, 0]) for e in alt[1:]]
                lines.append((md, "%s,%d,%.4f,%s,%.1f,%.1f,%.1f,%.1f\n" % ("AB"[k], j, md, btjd2iso(md), 1440 * A[:, j].std(), *o)))
    with open(f"{HERE}/forecast.csv", "w") as f:
        f.write("type,cycle,btjd,bjd_tdb_date,err_min," + ",".join("tilt_%.0f_minus_best_min" % t for _, t, _ in modes()[1:4]) + "\n"); f.writelines(l for _, l in sorted(lines))
    print(json.dumps({k: out[k] for k in ("best", "solutions")}, indent=0)); print("".join(l for _, l in sorted(lines)[:6])); print("".join(l for _, l in sorted(lines)[-3:]))


if __name__ == "__main__":
    t = time.time()
    for c in sys.argv[1:] or ["search", "tests", "sample", "summary"]:
        globals()[c](); print(c, "done, %.0f s" % (time.time() - t), flush=True)
