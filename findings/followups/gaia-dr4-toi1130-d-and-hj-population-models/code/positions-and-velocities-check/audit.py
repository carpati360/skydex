#!/usr/bin/env python3
"""Independent check of TOI-1130 d: Gaia DR4 positions + Korth et al. (2023) velocities.

Needs numpy, astropy, matplotlib. Downloads the epoch astrometry from the ESA archive;
reads the velocity table already bundled with the parent finding.
"""
import json, math, urllib.request
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt
from astropy.io.votable import parse_single_table

HERE = Path(__file__).resolve().parent
PARENT = "gaia-dr4-toi1130-d-and-hj-population-models"
RVCSV = HERE.parents[3] / "code" / PARENT / "toi1130_harps_pfs_rvs.csv"
FIG = HERE.parents[1] / "assets" / HERE.name / "figure.webp"
CACHE = HERE / "epoch_astrometry.vot"
SID = "6715688452614516736"
MSTAR, MSTAR_ERR = 0.671, 0.018          # Huang et al. 2020, Sect. 3.1 (M_K-mass relation)
NPERM, NDRAW = 2000, 20000
rng = np.random.default_rng(1)

if not CACHE.exists():
    url = ("https://gea.esac.esa.int/data-server/data?RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY"
           f"&ID=Gaia+DR4+{SID}&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=votable")
    CACHE.write_bytes(urllib.request.urlopen(url, timeout=300).read())
tab = parse_single_table(CACHE).to_table()

# ---- one position per field-of-view transit ----
rows = []
for i in range(len(tab)):
    a = lambda n: np.ma.asarray(tab[n][i])
    w_, e_ = a("centroid_pos_al"), a("centroid_pos_error_al")
    ok = np.ma.filled(a("used_by_agis_al"), False).astype(bool) & np.isfinite(np.ma.filled(w_, np.nan))
    if ok.sum() < 3 or tab["multipeak"][i] or tab["blended"][i]:
        continue
    ww, ee = np.ma.filled(w_, np.nan)[ok], np.ma.filled(e_, np.nan)[ok]
    k = 1 / ee**2
    m = (ww * k).sum() / k.sum()
    red = ((ww - m) ** 2 * k).sum() / (ok.sum() - 1)
    t = np.ma.filled(a("obs_time_tcb").astype(float), np.nan)[ok].mean() * 1e-9 / 86400 / 365.25 + 2010.0
    rows.append((t, math.radians(np.ma.filled(a("scan_pos_angle"), np.nan)[ok].mean()),
                 float(tab["parallax_factor_al"][i]), m, math.sqrt(max(red, 1) / k.sum()),
                 (int(tab["transit_id"][i]) >> 15) & 1, ok.sum()))
T, psi, pf, w, err, fov, nccd = np.array(rows).T
s, c = np.sin(psi), np.cos(psi)
tr, td = T - 2017.5, (T - 2017.5) * 365.25
X5 = np.c_[s, c, pf, tr * s, tr * c]
out = {"transits": len(w), "ccds": int(nccd.sum())}

def lsq(X, y, sg):
    return np.linalg.lstsq(X / sg[:, None], y / sg, rcond=None)[0]

def chi(X, y, sg):
    return float((((y - X @ lsq(X, y, sg)) / sg) ** 2).sum())

def kepler(M, e):
    E = M + e * np.sin(M)
    for _ in range(14):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return E

# ---- circular period search ----
logP = np.arange(np.log(150), np.log(4500), 0.008)
Ps = np.exp(logP)

def scanner(sg):
    Q = np.linalg.qr(X5 / sg[:, None])[0]
    B = []
    for P in Ps:
        cp, sp = np.cos(2 * np.pi * td / P), np.sin(2 * np.pi * td / P)
        Z = np.c_[cp * s, sp * s, cp * c, sp * c] / sg[:, None]
        B.append(np.linalg.qr(Z - Q @ (Q.T @ Z))[0])
    B = np.array(B)
    def scan(y):
        r = y / sg - Q @ (Q.T @ (y / sg))
        return float(r @ r), ((B.transpose(0, 2, 1) @ r) ** 2).sum(1)
    return scan

# extra noise: chosen so that the best circular orbit has reduced chi2 = 1
jit = 0.0
for _ in range(8):
    sg = np.hypot(err, jit)
    base, gain = scanner(sg)(w)
    best, dof = base - gain.max(), len(w) - 9
    jit = math.sqrt(jit**2 + (best / dof - 1) * np.median(sg) ** 2) if best > dof else jit * 0.95
sig = np.hypot(err, jit)
scan = scanner(sig)
base, gain = scan(w)
model = X5 @ lsq(X5, w, sig)
res = (w - model) / sig
null = np.array([scan(model + rng.permutation(res) * sig)[1].max() for _ in range(NPERM)])
out.update(extra_noise_mas=round(jit, 4), chi2_single=round(base, 1), best_circular_period_d=round(float(Ps[gain.argmax()])),
           gain=round(float(gain.max()), 1), shuffles_reaching_gain=int((null >= gain.max()).sum()),
           largest_shuffle_gain=round(float(null.max()), 1), shuffles=NPERM)

# ---- eccentric orbit grid, positions only ----
def cols(P, e, ph, m=slice(None)):
    E = kepler(2 * np.pi * ((td[m] / P - ph) % 1), e)
    X, Y = np.cos(E) - e, math.sqrt(1 - e * e) * np.sin(E)
    return np.c_[X * s[m], Y * s[m], X * c[m], Y * c[m]]

def design(P, e, ph, m=slice(None)):
    return np.c_[X5[m], cols(P, e, ph, m)]

es, phs = np.arange(0, 0.81, 0.05), np.arange(0, 1, 1 / 48)
Q = np.linalg.qr(X5 / sig[:, None])[0]
yr = w / sig - Q @ (Q.T @ (w / sig))
G = np.zeros((len(Ps), len(es), len(phs)))
for i, P in enumerate(Ps):
    phase = (td[None, :] / P - phs[:, None]) % 1
    for j, e in enumerate(es):
        E = kepler(2 * np.pi * phase, e)
        X, Y = np.cos(E) - e, math.sqrt(1 - e * e) * np.sin(E)
        Z = np.stack([X * s, Y * s, X * c, Y * c], 2) / sig[None, :, None]
        Z = Z - Q @ (Q.T @ Z)
        N = Z.transpose(0, 2, 1) @ Z
        v = Z.transpose(0, 2, 1) @ yr
        G[i, j] = (v * np.linalg.solve(N + 1e-10 * np.eye(4), v[..., None])[..., 0]).sum(1)
chi2 = base - G
i1, i2, i3 = np.unravel_index(chi2.argmin(), chi2.shape)
out["chi2_orbit"] = round(float(chi2.min()), 1)
H = np.c_[np.cos(2 * psi), np.sin(2 * psi), np.cos(3 * psi), np.sin(3 * psi)]
out["chi2_scan_harmonics_instead"] = round(chi(np.c_[X5, H], w, sig), 1)

# split by telescope (field of view): choose the orbit on one, predict the other
pred = []
for k in (0, 1):
    a_, b_ = fov == k, fov != k
    best = (1e99,)
    for P in Ps:
        for e in es[::2]:
            for ph in phs[::2]:
                v = chi(design(P, e, ph, a_), w[a_], sig[a_])
                if v < best[0]:
                    best = (v, P, e, ph)
    bo, b0 = lsq(design(*best[1:], a_), w[a_], sig[a_]), lsq(X5[a_], w[a_], sig[a_])
    gain_other = (((w - X5 @ b0) / sig)[b_] ** 2).sum() - (((w - design(*best[1:]) @ bo) / sig)[b_] ** 2).sum()
    pred.append(round(float(gain_other), 1))
out["other_telescope_improvement"] = pred

# posterior samples (flat in log P, e, phase and the linear terms)
p = np.exp(-0.5 * (chi2 - chi2.min())).ravel()
cand = np.flatnonzero(p > 1e-7)
fits, lv = [], []
for k in cand:
    i, j, l = np.unravel_index(k, chi2.shape)
    Z = design(Ps[i], es[j], phs[l]) / sig[:, None]
    N = Z.T @ Z
    fits.append((Ps[i], es[j], phs[l], np.linalg.solve(N, Z.T @ (w / sig)), np.linalg.cholesky(np.linalg.inv(N))))
    lv.append(-0.5 * np.linalg.slogdet(N)[1])
q = p[cand] * np.exp(np.array(lv) - max(lv))
q /= q.sum()

# ---- velocities ----
d = np.genfromtxt(RVCSV, delimiter=",", names=True, dtype=None, encoding="utf-8")
tv, v, ev, inst = d["btjd"], d["rv_ms"], d["err_ms"], d["instrument"]
names = sorted(set(inst))
t0 = tv.mean()
PB, PC = 4.0744, 8.3503                     # the two known transiting planets
def rvX(slope, nh=2):
    cl = [(inst == n).astype(float) for n in names]
    for P in (PB, PC):
        for h in range(1, nh + 1):
            cl += [np.cos(2 * np.pi * h * (tv - t0) / P), np.sin(2 * np.pi * h * (tv - t0) / P)]
    if slope:
        cl.append(tv - t0)
    return np.array(cl).T
Xs, Xn = rvX(True), rvX(False)
jv = {n: 2.0 for n in names}
for _ in range(6):
    sv = np.sqrt(ev**2 + np.array([jv[n] for n in inst]) ** 2)
    r = v - Xs @ lsq(Xs, v, sv)
    for n in names:
        m = inst == n
        jv[n] = math.sqrt(max((r[m] ** 2).sum() / (m.sum() * (1 - Xs.shape[1] / len(v))) - np.mean(ev[m] ** 2), 0.01))
sv = np.sqrt(ev**2 + np.array([jv[n] for n in inst]) ** 2)
bs = lsq(Xs, v, sv)
cov = np.linalg.inv((Xs / sv[:, None]).T @ (Xs / sv[:, None]))
rv_free = chi(Xs, v, sv)
out.update(rv_points=len(v), rv_slope_ms_per_day=round(float(bs[-1]), 3), rv_slope_err=round(float(math.sqrt(cov[-1, -1])), 3),
           rv_chi2_with_slope=round(rv_free, 1), rv_chi2_no_outer=round(chi(Xn, v, sv), 1))
# projector for fast velocity misfit without a free slope
Qv = np.linalg.qr(Xn / sv[:, None])[0]
def rv_misfit(curve):
    r = (v - curve) / sv
    r = r - Qv @ (Qv.T @ r)
    return float(r @ r)

yr_rv = (2457000 + tv - 2451545) / 365.25 + 2000
AU = 1.495978707e11

def elements(P, e, ph, x, mstar):
    plx = x[2]
    B, Gt, A, F = x[5:9]
    u, det = (A*A + B*B + F*F + Gt*Gt) / 2, A*Gt - B*F
    a0 = math.sqrt(u + math.sqrt(max(u*u - det*det, 0)))
    inc = math.acos(max(-1, min(1, det / a0**2)))
    a1, Py, m2 = a0 / plx, P / 365.25, 0.01
    for _ in range(60):
        m2 = a1 * (mstar + m2) ** (2 / 3) / Py ** (2 / 3)
    s_, d_ = math.atan2(B - F, A + Gt), math.atan2(-B - F, A - Gt)
    om, Om = (s_ + d_) / 2, (s_ - d_) / 2
    if Om < 0:
        om += math.pi
    K = 2 * math.pi * a1 * math.sin(inc) * AU / (P * 86400 * math.sqrt(1 - e * e))
    return [P, e, a0 * 1000, math.degrees(inc), m2 * 1047.57], om, K

def rv_curve(P, e, ph, om, K, years):
    E = kepler(2 * np.pi * (((years - 2017.5) * 365.25 / P - ph) % 1), e)
    nu = 2 * np.arctan2(math.sqrt(1 + e) * np.sin(E / 2), math.sqrt(1 - e) * np.cos(E / 2))
    return K * (np.cos(nu + om) + e * math.cos(om))

mid = np.array([yr_rv.mean() - 1 / 365.25, yr_rv.mean() + 1 / 365.25])
S, MS = [], []
for k in rng.choice(len(cand), NDRAW, p=q):
    P, e, ph, bh, L = fits[k]
    x = bh + L @ rng.normal(size=9)
    MS.append(rng.normal(MSTAR, MSTAR_ERR))
    el, om, K = elements(P, e, ph, x, MS[-1])
    cur = rv_curve(P, e, ph, om, K, yr_rv)
    # positions cannot tell which node is which, so both velocity signs are tried
    mis = min(rv_misfit(cur), rv_misfit(-cur))
    ends = rv_curve(P, e, ph, om, K, mid)
    S.append(el + [abs(ends[1] - ends[0]) / 2, mis - rv_free, rv_misfit(cur) < rv_misfit(-cur), x[2]])
S = np.array(S, dtype=float)
keys = ["period_d", "eccentricity", "a0_uas", "inclination_deg", "mass_mjup"]
pct = lambda x, wt: [round(float(z), 3) for z in np.interp((0.16, 0.5, 0.84), np.cumsum(wt[np.argsort(x)]), np.sort(x))]
flat = np.full(NDRAW, 1 / NDRAW)
wt = np.exp(-0.5 * (S[:, 6] - S[:, 6].min()))
wt /= wt.sum()
out["positions_only_16_50_84"] = {k: pct(S[:, i], flat) for i, k in enumerate(keys)}
out["positions_and_velocities_16_50_84"] = {k: pct(S[:, i], wt) for i, k in enumerate(keys)}
# the same orbit samples turned into masses with each published host mass
ZM = (np.array(MS) - MSTAR) / MSTAR_ERR
out["mass_mjup_16_50_84_by_host_mass"] = {}
for name, ms, err in (("Huang2020_MK_relation", 0.671, 0.018), ("Huang2020_global_fit", 0.684, 0.017),
                      ("Borsato2024_photodynamical", 0.745, 0.008)):
    a1, Py, host = S[:, 2] / 1000 / S[:, 8], S[:, 0] / 365.25, ms + err * ZM
    m2 = np.full(NDRAW, 0.003)
    for _ in range(60):
        m2 = a1 * (host + m2) ** (2 / 3) / Py ** (2 / 3)
    out["mass_mjup_16_50_84_by_host_mass"][f"{name} {ms}"] = {
        "positions_only": pct(m2 * 1047.57, flat), "positions_and_velocities": pct(m2 * 1047.57, wt)}
out["positions_only_predicted_abs_slope_16_50_84"] = pct(S[:, 5], flat)
out["share_of_positions_only_draws_fitting_velocities"] = round(float((S[:, 6] < 4).mean()), 3)
out["effective_joint_draws"] = round(float(1 / (wt**2).sum()))

# the parent's two listed solutions, evaluated on the parent's own transit table with its own conventions
summ = json.loads((RVCSV.parent / "summary.json").read_text())
own = np.genfromtxt(RVCSV.parent / "toi1130_gaia_dr4_transits.csv", delimiter=",", names=True)
ot, op, ow, osg = own["t_yr_j20175"], own["psi_rad"], own["w_al_mas"], own["sig_al_mas"]
OX = np.c_[np.sin(op), np.cos(op), own["parallax_factor_al"], ot * np.sin(op), ot * np.cos(op)]
chk = {"no_orbit": round(chi(OX, ow, osg), 1)}
for key in ("toi1130_joint_map", "toi1130_astrom_only"):
    par = summ[key]
    a0, i_, Om, om = par["a0_uas"] / 1000, math.radians(par["inc_deg"]), math.radians(par["Omega_deg"]), math.radians(par["omega_star_deg"])
    co, so, cO, sO, ci = math.cos(om), math.sin(om), math.cos(Om), math.sin(Om), math.cos(i_)
    A, B = a0 * (co*cO - so*sO*ci), a0 * (co*sO + so*cO*ci)
    F, Gt = a0 * (-so*cO - co*sO*ci), a0 * (-so*sO + co*cO*ci)
    E = kepler(np.mod(2 * np.pi * ot / par.get("P_yr", par.get("P_d", 0) / 365.25) - par["phi0"], 2 * np.pi), par["e"])
    X, Y = np.cos(E) - par["e"], math.sqrt(1 - par["e"] ** 2) * np.sin(E)
    chk[key] = round(chi(OX, ow - ((B*X + Gt*Y) * np.sin(op) + (A*X + F*Y) * np.cos(op)), osg), 1)
out["parent_listed_solutions_chi2_on_parent_data"] = chk
(HERE / "results.json").write_text(json.dumps(out, indent=1))
print(json.dumps(out, indent=1))

# ---- figure ----
# Shows: TOI-1130 d check: left, period search of Gaia positions against period; right, radial velocity after the two known planets, against time, with a straight-line trend.
# Methods:
# 1. Gaia DR4 positions averaged per transit; circular orbits of 150-4500 days added to the single-star model.
# 2. The dashed line is the largest peak found in any shuffled copy of the residuals.
# 3. Korth et al. velocities with offsets and both known planets removed; instrument shown by marker.
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.8), layout="constrained")
ax[0].plot(Ps, gain, color="#1f5fa8", lw=1.2)
ax[0].axhline(null.max(), color="#6B6B6B", ls="--", lw=0.8)
ax[0].text(4300, null.max() + 3, f"best of {NPERM} shuffles", ha="right", color="#555555", fontsize=7)
ax[0].set_xscale("log")
ax[0].set_xticks([200, 500, 1000, 2000, 4000], ["200", "500", "1000", "2000", "4000"])
ax[0].minorticks_off()
ax[0].set_xlabel("Trial period (days)")
ax[0].set_ylabel(r"Improvement in $\chi^2$")
ax[0].set_title(f"Gaia positions peak near {Ps[gain.argmax()]:.0f} days", fontsize=9)
left = v - Xs @ bs + bs[-1] * (tv - t0)
for n, mk, col in zip(names, ("o", "s"), ("#1f5fa8", "#b4531f")):
    m = inst == n
    ax[1].errorbar(tv[m], left[m], sv[m], fmt=mk, ms=3, lw=0.7, color=col, label=n)
ax[1].plot([tv.min(), tv.max()], bs[-1] * (np.array([tv.min(), tv.max()]) - t0), color="black", lw=1)
ax[1].set_xlabel("Time (BJD - 2457000)")
ax[1].set_ylabel("Velocity left over (m/s)")
ax[1].set_title(f"Velocities drift {bs[-1]:.2f} m/s per day", fontsize=9)
ax[1].legend(loc="upper left", fontsize=7)
FIG.parent.mkdir(parents=True, exist_ok=True)
fig.savefig(FIG, dpi=200, pil_kwargs={"quality": 82})
