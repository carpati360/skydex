"""Draws figure.png from results.json (written by audit.py). Usage: python3 figure.py [OUT.png]"""
import json, sys, pathlib
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
from datetime import datetime, timedelta

HERE = pathlib.Path(__file__).resolve().parent
R = json.load(open(HERE / "results.json"))
out = sys.argv[1] if len(sys.argv) > 1 else str(HERE / "figure.png")
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "savefig.dpi": 400, "savefig.bbox": "tight", "axes.titlelocation": "left"})
BLUE, ORANGE, GREY, DARK = "#1f5fa8", "#c4661f", "#8a8a8a", "#222222"
fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.7), gridspec_kw=dict(width_ratios=[1.0, 1.45], wspace=0.32))
jd2dt = lambda jd: datetime(2000, 1, 1, 12) + timedelta(days=float(jd) - 2451545.0)

# a: companion mass from the catalogue orbit and its covariance
h = R["mass_hist"]; ed = np.array(h["edges"]); c = np.array(h["counts"], float)
a.stairs(c / c.sum() / np.diff(ed), ed, fill=True, color=BLUE, alpha=0.35, lw=0)
a.stairs(c / c.sum() / np.diff(ed), ed, color=BLUE, lw=1.0)
m = R["mass"]["bias_corrected"]["lamost_0.68"]["M2"]
ytop = (c / c.sum() / np.diff(ed)).max()
g = R["nss_masses_supp"]
rows = [(m[2], m[1], m[3], "o", BLUE, "this work"), (g["m2"], g["m2_lower"], g["m2_upper"], "s", DARK, "Gaia nss_masses_supp"),
        (1.13, 1.07, 1.19, "D", ORANGE, "parent finding")]
for k, (x, lo_, hi_, mk, col, lab) in enumerate(rows):
    y = ytop * (1.15 + 0.16 * k)
    a.errorbar(x, y, xerr=[[x - lo_], [hi_ - x]], fmt=mk, ms=3.5, color=col, elinewidth=1.2)
    a.text(hi_ + 0.008, y, lab, va="center", ha="left", fontsize=7, color=col if col != BLUE else "#1a4f8c")
a.set_xlabel("Companion mass (Msun)"); a.set_ylabel("Probability density")
a.set_xlim(0.95, 1.36); a.set_ylim(0, ytop * 1.65)
a.set_title("Mass of the unseen companion")

# b: radial velocity around the 2027 periastron, both astrometric branches
cv = R["rv_curves"]; t = [jd2dt(x) for x in cv["jd"]]
for br, col, lab in [("omega", BLUE, "branch ω"), ("omega_plus_180", ORANGE, "branch ω + 180°")]:
    b.fill_between(t, cv[br]["p16"], cv[br]["p84"], color=col, alpha=0.25, lw=0)
    b.plot(t, cv[br]["p50"], color=col, lw=1.2, label=lab)
ep = R["ephemeris"]; pj = ep["periastron_jd"]
b.axvspan(jd2dt(pj[1]), jd2dt(pj[3]), color=GREY, alpha=0.18, lw=0, label="periastron, 1σ")
pw = ep["parent_window_jd"]
b.axvspan(jd2dt(pw[0]), jd2dt(pw[1]), color=DARK, alpha=0.9, lw=0, label="parent's window")
b.axhline(0, color=GREY, lw=0.5)
b.xaxis.set_major_locator(mdates.MonthLocator(bymonth=[11, 1, 3, 5])); b.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
b.set_ylabel("Velocity minus systemic (km/s)")
b.set_title("Velocity swing around the 2027 periastron")
b.legend(loc="lower left", fontsize=7, ncol=2, handlelength=1.4, columnspacing=0.8, borderaxespad=0.1)
lo = min(min(cv["omega"]["p16"]), min(cv["omega_plus_180"]["p16"])); hi = max(max(cv["omega"]["p84"]), max(cv["omega_plus_180"]["p84"]))
b.set_ylim(lo - 7, hi + 1); b.margins(x=0.01)
for ax, l, dx in [(a, "a", -0.2), (b, "b", -0.12)]:
    ax.text(dx, 1.05, l, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
fig.savefig(out)
print("saved", out)
