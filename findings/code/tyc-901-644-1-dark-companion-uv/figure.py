"""Draw the finding's figure from the CSV files and results.json (run analysis.py first).

python3 figure.py   -> figure.png here and ../../assets/tyc-901-644-1-dark-companion-uv/figure.webp
"""
import csv, json, math
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = Path(__file__).resolve().parent
ASSET = HERE.parent.parent / "assets" / "tyc-901-644-1-dark-companion-uv" / "figure.webp"
R = json.loads((HERE / "results.json").read_text())
read = lambda n: list(csv.DictReader(open(HERE / n)))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def make():
    plt.rcParams.update({"font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "legend.fontsize": 7, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                         "savefig.dpi": 300, "savefig.bbox": "tight"})
    star = read("star.csv")[0]; orb = read("orbit_dr4.csv")[0]
    red, grey, dark = "#C0392B", "#9A9A9A", "#333333"
    fig, ax = plt.subplots(2, 2, figsize=(7.2, 5.4), gridspec_kw=dict(wspace=0.38, hspace=0.62))
    ax = ax.ravel()

    # a: velocities on the orbit
    P, e, w = num(orb["period"]), num(orb["eccentricity"]), math.radians(num(orb["arg_periastron"]))
    Tp = 2457936.875 - 2455197.5 + num(orb["t_periastron"])
    rv = read("rv_epochs.csv")
    t = np.array([num(r["obs_time_rv"]) for r in rv]); v = np.array([num(r["radial_velocity"]) for r in rv]); s = np.array([num(r["radial_velocity_error"]) for r in rv])

    def model(tt):
        M = 2 * np.pi * (tt - Tp) / P; E = M.copy()
        for _ in range(80):
            E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
        nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
        return R["rv_fit"]["gamma"] + R["rv_fit"]["K"] * (np.cos(nu + w) + e * np.cos(w))
    ph = ((t - Tp) / P + 0.5) % 1 - 0.5
    tt = Tp + np.linspace(-0.5, 0.5, 2000) * P
    a = ax[0]
    a.plot(np.linspace(-0.5, 0.5, 2000), model(tt), color=dark, lw=1, label="orbit fit")
    a.errorbar(ph, v, s, fmt="o", ms=3, color="#2E6DB4", ecolor="#2E6DB4", elinewidth=0.8, label=f"Gaia DR4 (n = {len(t)})")
    a.set_xlabel("Orbital phase (0 = closest approach)"); a.set_ylabel("Radial velocity (km/s)")
    a.set_title(f"4.8-year orbit, K = {R['rv_fit']['K']:.1f} km/s", loc="left")
    a.legend(loc="lower left", handlelength=1.2, borderaxespad=0.1)

    # b: colour at the star's infrared brightness
    mk = read("mks_sample.csv"); bprp = np.array([num(r["bp_rp"]) for r in mk]); bprp = bprp[np.isfinite(bprp)]
    b = ax[1]
    b.hist(bprp, bins=np.arange(1.1, 2.3, 0.025), color=grey)
    b.axvline(R["fixed_MKs"]["bp_rp"]["star"], color=red, lw=1.2)
    b.text(R["fixed_MKs"]["bp_rp"]["star"] + 0.03, b.get_ylim()[1] * 0.6, "TYC 901-644-1", color=red, fontsize=7, rotation=90, va="center")
    b.set_xlabel("BP − RP (mag)"); b.set_ylabel(f"Stars with the same $M_{{K_s}}$ (n = {len(bprp)})")
    b.set_title("Bluer than its infrared brightness implies", loc="left")

    # c: ultraviolet
    nb = read("neighbours.csv")
    G = np.array([num(r["phot_g_mean_mag"]) for r in nb]); sep = np.array([num(r["galex_sep"]) for r in nb])
    nuv = np.array([num(r["nuv"]) for r in nb]); fuv = np.array([num(r["fuv"]) for r in nb]); art = np.array([num(r["nuv_artifact"]) for r in nb])
    use = (sep < 3) & np.isfinite(nuv) & (art == 0)
    c = ax[2]
    bins = np.arange(3.5, 15, 0.25)
    c.hist((nuv - G)[use], bins=bins, color=grey, label=f"NUV, same-colour stars (n = {use.sum()})")
    fg = (fuv - G)[use]; fg = fg[np.isfinite(fg)]
    c.hist(fg, bins=bins, histtype="step", color=dark, lw=1, label=f"FUV, detected ones (n = {len(fg)})")
    u = R["uv"]["star"]
    c.axvline(u["nuv_minus_G"], color=red, lw=1.2); c.axvline(u["fuv_minus_G"], color=red, lw=1.2, ls="--")
    yt = c.get_ylim()[1]; c.set_ylim(0, yt * 1.45)
    c.text(u["nuv_minus_G"] - 0.3, yt * 0.5, "star NUV", color=red, fontsize=7, rotation=90, va="center", ha="right")
    c.text(u["fuv_minus_G"] - 0.3, yt * 0.5, "star FUV", color=red, fontsize=7, rotation=90, va="center", ha="right")
    c.set_xlim(3.5, 19); c.set_xticks([4, 8, 12, 16]); c.set_xlabel("UV − G (mag)"); c.set_ylabel("Stars")
    c.set_title(f"About {R['uv']['nuv_excess_factor']:.0f}× more near-UV light", loc="left")
    c.legend(loc="upper right", handlelength=1, bbox_to_anchor=(1.04, 1.0))

    # d: one hydrogen white dwarf of each mass
    d = ax[3]
    lo, hi = R["mass"]["M2_from_velocities"][1], R["mass"]["M2_from_velocities"][3]
    d.axvspan(lo, hi, color="#F5B7B1", lw=0)
    d.text((lo + hi) / 2, 2.5e3, "orbit\nmass", ha="center", va="top", fontsize=7, color="#922B21")
    ms = [r["mass"] for r in R["single_DA"]]; ch = [r["chi2"] for r in R["single_DA"]]
    d.plot(ms, ch, "o-", color=dark, ms=3, lw=1)
    d.set_yscale("log"); d.set_ylim(0.3, 5e3)
    d.yaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v_, _: f"{v_:g}"))
    d.set_xlabel("White-dwarf mass ($M_\\odot$)"); d.set_ylabel("χ² (NUV + FUV), one DA")
    d.set_title("No single heavy white dwarf fits", loc="left")
    for x, l in zip(ax, "abcd"):
        x.text(-0.2, 1.08, l, transform=x.transAxes, fontsize=9, fontweight="bold", va="bottom")
    return fig


if __name__ == "__main__":
    fig = make()
    fig.savefig(HERE / "figure.png")
    ASSET.parent.mkdir(parents=True, exist_ok=True)
    from PIL import Image
    im = Image.open(HERE / "figure.png").convert("RGB")
    im.thumbnail((2000, 2000))
    im.save(ASSET, "WEBP", quality=88)
    print("wrote", ASSET)
