"""Second, separate check with simpler methods. Run after audit.py with the same data folder.
Usage: python3 check.py DATA_DIR      Writes check_results.json next to this script.

1. Light share by plain error propagation (no Monte Carlo, no correlations), using K from our own
   fit of the Gaia epoch velocities instead of the catalogue K.
2. Same with the catalogue K, to compare with Gaia's own nss_masses fluxratio.
3. Normal-star share from the Mamajek table at the resulting companion mass, for primary masses 1.33-1.74.
"""
import json, sys, pathlib
import numpy as np, pandas as pd

D = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "data")
HERE = pathlib.Path(__file__).resolve().parent
A = json.load(open(HERE / "results.json"))
o = pd.read_csv(D / "nss_two_body_orbit.csv").iloc[0]
gs = pd.read_csv(D / "gaia_source.csv").iloc[0]
ap = pd.read_csv(D / "ap_xp.csv").iloc[0]
AU_KM = 1.495978707e8
mam = np.array([(0.54, 8.44), (0.57, 8.16), (0.59, 8.03), (0.62, 7.74), (0.64, 7.57), (0.69, 7.02), (0.70, 6.83), (0.73, 6.53), (0.78, 6.20)])
out = {}
plx = o.parallax - gs.tentative_parallax_bias
a0 = o.semi_major_axis / plx
sa0 = a0 * np.hypot(o.semi_major_axis_error / o.semi_major_axis, o.parallax_error / plx)
si = np.sin(np.radians(o.inclination)); dsi = abs(np.cos(np.radians(o.inclination))) * np.radians(o.inclination_error)
fac = o.period * 86400 * np.sqrt(1 - o.eccentricity ** 2) / (2 * np.pi * si) / AU_KM
MG1 = gs.phot_g_mean_mag - ap.ag_gspphot + 5 * np.log10(plx / 100)
for lab, K, sK in [("own_rv_fit_K", A["rv_free_fit"]["K"], A["rv_free_fit"]["K_err"]),
                   ("catalogue_K", o.semi_amplitude_primary, o.semi_amplitude_primary_error)]:
    a1 = K * fac; sa1 = a1 * np.hypot(sK / K, dsi / si)
    r = a0 / a1; sr = r * np.hypot(sa0 / a0, sa1 / a1)
    res = {}
    for M1 in (1.33, 1.45, 1.53, 1.60, 1.74):
        f = a1 ** 3 / (o.period / 365.25) ** 2; M2 = 0.6
        for _ in range(60):
            M2 -= (M2 ** 3 / (M1 + M2) ** 2 - f) / ((3 * M2 ** 2 * (M1 + M2) - 2 * M2 ** 3) / (M1 + M2) ** 3)
        B = M2 / (M1 + M2); beta = B * (1 - r); sb = B * sr
        fr = 10 ** (-.4 * (np.interp(M2, mam[:, 0], mam[:, 1]) - MG1)); ms = fr / (1 + fr)
        res[f"{M1:.2f}"] = dict(M2=M2, beta=beta, beta_err=sb, beta_upper_1sig=beta + sb, beta_upper_2sig=beta + 2 * sb,
                                ms_share=ms, z_uncorrelated=(ms - beta) / sb)
    out[lab] = dict(K=K, K_err=sK, a0_AU=a0, a1_AU=a1, a0_over_a1=r, a0_over_a1_err=sr, by_M1=res)
out["primary_MG"] = MG1
json.dump(out, open(HERE / "check_results.json", "w"), indent=1, default=float)
for lab in ("own_rv_fit_K", "catalogue_K"):
    x = out[lab]; print(lab, f"K {x['K']:.2f}±{x['K_err']:.2f}  a0/a1 {x['a0_over_a1']:.3f}±{x['a0_over_a1_err']:.3f}")
    for M1, y in x["by_M1"].items():
        print(f"   M1 {M1}: M2 {y['M2']:.3f} share {100*y['beta']:+.2f}±{100*y['beta_err']:.2f}%  normal star {100*y['ms_share']:.2f}%  z(no corr) {y['z_uncorrelated']:.2f}")
