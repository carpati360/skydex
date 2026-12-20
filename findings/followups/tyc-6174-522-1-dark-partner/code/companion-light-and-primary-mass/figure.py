"""Draws figure.png from results.json (written by audit.py). Usage: python3 figure.py [OUT.png]"""
import json, sys, pathlib
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = pathlib.Path(__file__).resolve().parent
R = json.load(open(HERE / "results.json"))
out = sys.argv[1] if len(sys.argv) > 1 else str(HERE / "figure.png")
plt.rcParams.update({"font.size": 9, "axes.labelsize": 9, "axes.titlesize": 9, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 8, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "savefig.dpi": 400, "savefig.bbox": "tight", "axes.titlelocation": "left"})
BLUE, ORANGE, GREY, DARK = "#1f5fa8", "#c4661f", "#8a8a8a", "#222222"
fig, (a, b, c) = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(width_ratios=[1.15, 1.1, 1.0], wspace=0.62))


def kep(t, P, Tp, e, w, K, g):
    M = 2 * np.pi * (t - Tp) / P; E = M.copy()
    for _ in range(60): E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return g + K * (np.cos(nu + w) + e * np.cos(w))


# a: Gaia epoch velocities with the DR4 orbit, t_periastron counted from J2017.5 or J2016.0
rc = R["rv_curve"]; t = np.array(rc["t"]); v = np.array(rc["v"]); s = np.array(rc["s"])
o = R["orbit"]; yr = lambda tt: 2010.0 + tt / 365.25  # Gaia time = BJD - 2455197.5 (J2010.0)
tt = np.linspace(t.min() - 30, t.max() + 30, 2000)
for ref, col, ls, lab in [(2457936.875 - 2455197.5, BLUE, "-", "DR4 orbit, J2017.5 epoch"),
                          (2457389.0 - 2455197.5, GREY, "--", "DR4 orbit, J2016.0 epoch")]:
    a.plot(yr(tt), kep(tt, o["P"], ref + o["Tp"], o["e"], np.radians(o["w"]), o["K"], o["g"]), color=col, ls=ls, lw=1.1, label=lab, zorder=1)
a.errorbar(yr(t), v, s, fmt="o", ms=2.6, color=DARK, mew=0, elinewidth=0.6, label="Gaia velocities", zorder=3)
a.set_xlabel("Year"); a.set_ylabel("Radial velocity (km/s)")
f = R["rv_free_fit"]
a.set_title("Periastron from J2017.5")
a.legend(loc="upper left", bbox_to_anchor=(0, 1.0), fontsize=7, handlelength=1.6, borderaxespad=0.2)
a.set_ylim(v.min() - 2.5, v.max() + 11); a.margins(x=0.03)

# b: companion's share of G light: measured (from a0 vs a1) and for a normal star, for each primary mass
cases = [("gaia_nss_m1", "Gaia nss\n1.33 Msun"), ("sse_this_work", "This work\n(SSE)"),
         ("flame_rvs", "FLAME-RVS\n1.53 Msun"), ("flame_xp", "FLAME-XP\n1.74 Msun")]
for i, (k, lab) in enumerate(cases):
    x = R["ms_test"][f"{k}|biascorr|corr"]; y = len(cases) - 1 - i
    lo, me, hi = x["ms_share"]
    b.errorbar(me * 100, y - 0.13, xerr=[[100 * (me - lo)], [100 * (hi - me)]], fmt="s", ms=4, color=ORANGE, mew=0, elinewidth=1.2, zorder=3)
    lo, me, hi = x["beta"]
    b.errorbar(me * 100, y + 0.13, xerr=[[100 * (me - lo)], [100 * (hi - me)]], fmt="o", ms=4, color=BLUE, mew=0, elinewidth=1.2, zorder=3)
    b.text(1.03, y, f"{x['z']:.1f}σ", va="center", ha="left", fontsize=7, color=DARK, transform=b.get_yaxis_transform())
b.axvline(0, color=GREY, lw=0.6, zorder=0)
b.set_yticks(range(len(cases))); b.set_yticklabels([c_[1] for c_ in cases][::-1])
b.set_xlim(-3.2, 4.2); b.set_ylim(-1.45, len(cases) - 0.4)
b.set_xlabel("Companion's share of G light (%)")
b.set_title("Measured vs normal-star light")
b.plot([], [], "o", color=BLUE, ms=4, label="measured (orbit sizes)"); b.plot([], [], "s", color=ORANGE, ms=4, label="if a normal star")
b.legend(loc="lower left", bbox_to_anchor=(0, -0.02), ncol=1, fontsize=7, handletextpad=0.3, borderaxespad=0.1)

# c: how strongly a normal-star companion is disfavoured, against the primary mass
zm = R["ms_test_vs_m1"]; m = np.array(list(map(float, zm))); z = np.array(list(zm.values()))
lo, hi = R["primary_mass_sse"]["min"], R["primary_mass_sse"]["max"]
c.axvspan(lo, hi, color=BLUE, alpha=0.15, lw=0)
c.text((lo + hi) / 2, 0.25, "SSE\nmass", ha="center", va="bottom", fontsize=7, color=BLUE)
floor = z >= 4.25  # Monte Carlo floor (no draw of 200,000 reached zero): lower limits
c.plot(m, z, "-", color=DARK, lw=1.1)
c.plot(m[~floor], z[~floor], "o", color=DARK, ms=3)
c.plot(m[floor], z[floor], "^", color=DARK, ms=4, mfc="white", label="lower limit")
c.legend(loc="upper left", bbox_to_anchor=(0.0, 0.8), fontsize=7, handletextpad=0.2, borderaxespad=0.1)
for mm, lab in [(1.327, "nss"), (1.53, "RVS"), (1.74, "XP")]:
    c.axvline(mm, color=GREY, lw=0.6, ls=":")
    c.text(mm, z.max() * 1.02 + 0.1, lab, ha="center", va="bottom", fontsize=7, color="#6B6B6B")
for lev in (2, 3): c.axhline(lev, color=GREY, lw=0.5, ls="--", zorder=0)
c.set_xlabel("Primary mass (Msun)"); c.set_ylabel("Normal star disfavoured (σ)")
c.set_title("Depends on the primary's mass")
c.set_ylim(0, z.max() * 1.02 + 0.6); c.margins(x=0.04)
for ax, l in zip((a, b, c), "abc"):
    ax.text({"a": -0.2, "b": -0.4, "c": -0.22}[l], 1.05, l, transform=ax.transAxes, fontweight="bold", fontsize=10, va="bottom")
fig.savefig(out)
print("saved", out)
