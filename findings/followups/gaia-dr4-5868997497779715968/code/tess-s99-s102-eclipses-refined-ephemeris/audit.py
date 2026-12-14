"""Independent audit of Skydex finding gaia-dr4-5868997497779715968 (TIC 321203098).

1. Gaia: neighbours inside one TESS pixel and per-source DR4 variability flags.
2. TESS QLP light curves (all sectors at MAST): eclipse times, depths, durations.
3. Linear ephemerides for both eclipse types; O-C against the parent's P = 26.858 d.

Public data only. Needs: numpy, astropy, astroquery, requests, matplotlib.
Run: python3 audit.py  (writes eclipse_times.csv and figure.png next to the script)
"""
import os, io, numpy as np, requests, warnings
warnings.filterwarnings("ignore")
from astropy.io import fits, ascii
from astropy.coordinates import SkyCoord
from astroquery.mast import Observations

HERE = os.path.dirname(os.path.abspath(__file__))
RA, DEC, SRC = 205.494154, -60.214769, 5868997497779715968
P0, TA0, TB0 = 26.858, 1607.681, 1617.681          # parent ephemeris (BTJD), fixed before the new sectors were inspected
GAIA = "https://gea.esac.esa.int/tap-server/tap/sync"

def tap(q):
    r = requests.post(GAIA, data=dict(REQUEST="doQuery", LANG="ADQL", FORMAT="csv", QUERY=q), timeout=300)
    return ascii.read(r.text, format="csv") if r.text.strip() else None

# --- 1. Gaia neighbours (63" = 3 TESS px) and DR4 classifier rows
nb = tap(f"""SELECT source_id, phot_g_mean_mag, bp_rp,
  DISTANCE(POINT(ra,dec),POINT({RA},{DEC}))*3600 AS sep_arcsec
  FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT(ra,dec),CIRCLE({RA},{DEC},0.0175))
  AND phot_g_mean_mag<14 ORDER BY sep_arcsec""")
print("Gaia DR3 sources G<14 within 63 arcsec:\n", nb)
ids = ",".join(str(s) for s in nb["source_id"])
cl = tap(f"SELECT source_id, prob_ecl, prob_ea_eb FROM gaiadr4.vari_classifier_result WHERE source_id IN ({ids})")
print("Gaia DR4 vari_classifier_result rows:\n", cl)
eb = tap(f"SELECT source_id FROM gaiadr4.vari_eclipsing_binary WHERE source_id IN ({ids})")
print("Gaia DR4 vari_eclipsing_binary rows:", 0 if eb is None else len(eb))

# --- 2. TESS QLP light curves
obs = Observations.query_criteria(coordinates=SkyCoord(RA, DEC, unit="deg"), radius="0.003 deg",
                                  obs_collection="HLSP", provenance_name="QLP", dataproduct_type="timeseries")
prods = Observations.get_product_list(obs)
prods = prods[[str(f).endswith("_llc.fits") for f in prods["productFilename"]]]
paths = Observations.download_products(prods, download_dir=os.path.join(HERE, "_cache"))["Local Path"]

rows, curves = [], []
for f in sorted(paths):
    d = fits.getdata(f, 1); sec = int(fits.getheader(f)["SECTOR"])
    t, y, q = d["TIME"], d["SAP_FLUX"], d["QUALITY"]
    ok = np.isfinite(t) & np.isfinite(y) & (q == 0); t, y = t[ok], y[ok] / np.nanmedian(y[ok])
    curves.append((sec, t, y))
    idx = np.where(y < 0.93)[0]
    for g in (np.split(idx, np.where(np.diff(t[idx]) > 0.5)[0] + 1) if len(idx) else []):
        if len(g) < 2: continue
        j = g[np.argmin(y[g])]; w = abs(t - t[j]) < 0.15
        a, b, _ = np.polyfit(t[w] - t[j], y[w], 2); tmin = t[j] - b / (2 * a) if a > 0 else t[j]
        depth = 1 - y[g].min()
        half = t[(y < 1 - 0.5 * depth) & (abs(t - t[j]) < 1)]
        nA, nB = (tmin - TA0) / P0, (tmin - TB0) / P0
        typ = "A" if abs(nA - round(nA)) < abs(nB - round(nB)) else "B"
        n = round(nA) if typ == "A" else round(nB)
        rows.append((sec, typ, int(n), tmin, depth, np.ptp(half) * 24 if len(half) else np.nan))

# --- 3. ephemerides
print("\nsector type cycle t_min_BTJD depth dur_h")
for r in rows: print(f"{r[0]:>4} {r[1]} {r[2]:>4} {r[3]:.4f} {r[4]:.3f} {r[5]:.1f}")
for typ, T0 in (("A", TA0), ("B", TB0)):
    x = [r for r in rows if r[1] == typ]
    n = np.array([r[2] for r in x]); tt = np.array([r[3] for r in x])
    c, cov = np.polyfit(n, tt, 1, cov=True) if len(x) > 2 else (np.polyfit(n, tt, 1), np.zeros((2, 2)))
    res = (tt - np.polyval(c, n)) * 1440
    print(f"Eclipse {typ}: P = {c[0]:.5f} +/- {np.sqrt(cov[0,0]):.5f} d, T0 = {c[1]:.4f} BTJD, "
          f"N = {len(x)}, rms = {res.std():.1f} min; parent-ephemeris O-C range "
          f"{((tt-(T0+n*P0))*1440).min():+.0f} to {((tt-(T0+n*P0))*1440).max():+.0f} min")
with open(os.path.join(HERE, "eclipse_times.csv"), "w") as fh:
    fh.write("sector,type,cycle,t_min_btjd,depth_qlp_sap,dur_below_half_depth_h\n")
    for r in rows: fh.write(f"{r[0]},{r[1]},{r[2]},{r[3]:.4f},{r[4]:.3f},{r[5]:.1f}\n")

import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
fig, axs = plt.subplots(len(curves), 1, figsize=(10, 1.6 * len(curves)))
for ax, (sec, t, y) in zip(axs, curves):
    ax.plot(t, y, ".", ms=1, color="k")
    for T0, col in ((TA0, "tab:red"), (TB0, "tab:blue")):
        for k in np.arange(np.ceil((t.min() - T0) / P0), np.floor((t.max() - T0) / P0) + 1):
            ax.axvline(T0 + k * P0, color=col, alpha=.5, lw=1)
    ax.set_ylim(0.6, 1.06); ax.text(0.01, 0.08, f"S{sec}", transform=ax.transAxes, fontsize=8)
axs[-1].set_xlabel("BTJD")
fig.suptitle("TIC 321203098 QLP SAP flux; lines = parent-ephemeris predictions (red A, blue B)", fontsize=9)
plt.tight_layout(); plt.savefig(os.path.join(HERE, "figure.png"), dpi=70)
