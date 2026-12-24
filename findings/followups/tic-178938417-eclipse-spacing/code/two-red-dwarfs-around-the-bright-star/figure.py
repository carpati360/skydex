"""Figure of the follow-up, from results.json and the data. Usage: figure.py [output.webp]"""
import json, os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import model
from model import *

Q = json.load(open(os.path.join(HERE, "results.json")))
p = np.array([Q["best_fit_parameters"][n] for n in NAMES])
G, X = load_gaia(), load_eclipses()
BLUE, RED, GREY, GOLD = "#1F4E9E", "#C2410C", "#6B6B6B", "#8A6A00"
plt.rcParams.update({"font.size": 8, "axes.titlesize": 9, "axes.labelsize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False,
                     "axes.spines.right": False, "axes.titlelocation": "left", "legend.frameon": False, "font.family": "DejaVu Sans"})
yr = lambda t: 2014.936 + np.asarray(t) / 365.25


def curves(q, rel=1., pull=1, k2=.14):
    model.REL, model.K2 = rel, k2; L.settide(pull); o = eclipses(q, 5100.); model.REL, model.K2 = 1., .14; L.settide(1)
    a, b = o[o[:, 1] == 0, 0], o[o[:, 1] == 1, 0]; n = min(len(a), len(b)); return a[:n], b[:n]


fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.6)); fig.subplots_adjust(left=.085, right=.985, top=.94, bottom=.085, hspace=.42, wspace=.27)

# a: no motion of the bright star at the eclipse period
_, ra, _, rr = gaia_parts(p, G); ph = ((G["tr"] - 1443.004) / 5.97535) % 1
a = ax[0, 0]; a.errorbar(ph, rr * G["ev"], G["ev"], fmt="o", ms=3, lw=.7, color=BLUE)
e1, w = np.hypot(p[4], p[5]), np.arctan2(p[5], p[4]); x = np.linspace(0, 1, 400); nu0 = np.pi / 2 - w
E0 = 2 * np.arctan2(np.sqrt(1 - e1) * np.sin(nu0 / 2), np.sqrt(1 + e1) * np.cos(nu0 / 2)); E = kepler(2 * np.pi * x + E0 - e1 * np.sin(E0), e1)
nu = 2 * np.arctan2(np.sqrt(1 + e1) * np.sin(E / 2), np.sqrt(1 - e1) * np.cos(E / 2)); K = Q["tests"]["K_expected_if_partner_0.1Msun_kms"]
a.plot(x, K * (np.cos(nu + w) + e1 * np.cos(w)), "--", color=RED, lw=1.2)
a.text(.3, 12.5, "expected if a 0.1-Sun\npartner eclipsed it", color=RED, va="center"); a.text(.62, -4.2, "measured by Gaia", color=BLUE)
a.set(xlabel="Phase of the 5.975-day eclipses", ylabel="Speed around the orbit (km/s)", xlim=(-.03, 1.03), ylim=(-17, 19), title="The bright star is not the one eclipsed")

# b: gap between the eclipses
d = {}
for q in X: d.setdefault((int(q[0]), int(q[1])), {})[int(q[2])] = (q[3], q[4])
S = [(s, v[0][0], 1440 * (v[0][0] - v[1][0]), 1440 * np.hypot(v[0][1], v[1][1])) for (s, n), v in d.items()]
s, t, gp, er = map(np.array, zip(*S)); zero = np.median(gp[s == 32]); b = ax[0, 1]
for q, kw, c, ls in [(p, {}, "black", "-"), (p, dict(pull=0), GREY, "--"), (np.r_[p[:18], 0], dict(k2=0., rel=0.), GOLD, ":")]:
    A, B = curves(q, **kw); g = 1440 * (A - B); z = np.median(g[123:127]); b.plot(yr(A), g - z, ls=ls, color=c, lw=1.3)
b.errorbar(yr(t), gp - zero, er, fmt="o", ms=3, lw=.7, color=BLUE, zorder=5)
b.set(xlabel="Year", ylabel="Change of gap since 2020 (min)", ylim=(-20, 36), xlim=(2018.5, 2028.7), title="Mostly the pair's own orbit slowly turning")
b.text(2025.2, 30, "all effects", ha="right"); b.annotate("", (2026.9, 28.5), (2025.3, 31), arrowprops=dict(arrowstyle="-", lw=.6)); b.text(2022.6, 14.5, "no pull from\nthe bright star", color=GREY, ha="center"); b.text(2023.5, -8, "only the bright star's pull", color=GOLD, ha="center"); b.annotate("closest approach,\nJan 2028", (2027.95, -7), (2027.2, -14.5), ha="right", va="center", arrowprops=dict(arrowstyle="-", lw=.6))

# c: arrival times
c = ax[1, 0]; k, n = X[:, 2] == 0, X[:, 1]; A, B = curves(p)
for sel, col, off, M in ((k, BLUE, 0, A), (~k, RED, -45, B)):
    P, T = np.polyfit(n[sel], X[sel, 3], 1); m = np.arange(len(M))
    c.plot(yr(M), 1440 * (M - T - P * m) + off, color=col, lw=1); c.errorbar(yr(X[sel, 3]), 1440 * (X[sel, 3] - T - P * n[sel]) + off, X[sel, 4] * 1440, fmt="o", ms=3, lw=.7, color=col)
c.text(2021.6, 9, "short eclipses", color=BLUE); c.text(2021.4, -68, "long eclipses (shifted by −45)", color=RED)
c.set(xlabel="Year", ylabel="Early or late (min)", xlim=(2018.5, 2027.2), ylim=(-75, 26), xticks=range(2019, 2028, 2), title="One model matches every eclipse time")

# d: tilt
m = ax[1, 1]; sol = Q["solutions"]; ti, ch = np.array([z["tilt_deg"] for z in sol]), np.array([z["chi2"] for z in sol]) - sol[0]["chi2"]
m.axvspan(0, 38, color="#E5E5E5", lw=0); m.axvspan(142, 180, color="#E5E5E5", lw=0); m.vlines(ti, 0, ch, color="#B8B8B8", lw=1); m.plot(ti[1:], ch[1:], "o", color=GREY, ms=5); m.plot(ti[0], 0, "o", color=BLUE, ms=7)
m.text(ti[0] + 6, -2.1, "best fit, %.0f°" % ti[0], color=BLUE); m.text(19.5, 14, "no eclipses\npossible", ha="center", color=GREY, fontsize=7); m.text(160.5, 14, "no eclipses\npossible", ha="center", color=GREY, fontsize=7)
m.set(xlabel="Tilt between the two orbits (degrees)", ylabel="Worse fit than the best (Δχ²)", xlim=(0, 180), ylim=(-3.5, 26), xticks=range(0, 181, 30), title="The orbits are strongly tilted, by 38° or more")
for q, l in zip(ax.flat, "abcd"): q.text(-.13, 1.05, l, transform=q.transAxes, fontweight="bold", fontsize=10)
if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "..", "..", "assets", os.path.basename(HERE), "figure.webp")
    fig.savefig(out, dpi=220, pil_kwargs=dict(quality=85))
