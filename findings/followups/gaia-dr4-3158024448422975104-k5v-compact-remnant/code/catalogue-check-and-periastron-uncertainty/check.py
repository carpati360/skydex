"""Second, simpler check by plain error propagation (no Monte Carlo). Run after audit.py with the same data folder.
Usage: python3 check.py DATA_DIR      Writes check_results.json next to this script.
1. Mass function and companion mass from catalogue values, errors propagated linearly.
2. Periastron date error: sigma^2 = sTp^2 + n^2 sP^2 + 2 n rho sTp sP (rho from the catalogue correlations).
3. 2 K1 and its error from a0, parallax, inclination, eccentricity and period.
"""
import json, sys, pathlib
import numpy as np, pandas as pd

D = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "data"); HERE = pathlib.Path(__file__).resolve().parent
o = pd.read_csv(D / "nss_two_body_orbit_supp.csv").iloc[0]; gs = pd.read_csv(D / "gaia_source.csv").iloc[0]
out = {}
plx = o.parallax - gs.tentative_parallax_bias; s_plx = o.parallax_error
a = o.semi_major_axis / plx; s_a = a * np.hypot(o.semi_major_axis_error / o.semi_major_axis, s_plx / plx)
Py = o.period / 365.25
f = a ** 3 / Py ** 2; s_f = f * np.hypot(3 * s_a / a, 2 * o.period_error / o.period)
M1, sM1 = 0.68, 0.03


def m2(f, M1):
    M2 = 1.0
    for _ in range(80): M2 -= (M2 ** 3 / (M1 + M2) ** 2 - f) / ((3 * M2 ** 2 * (M1 + M2) - 2 * M2 ** 3) / (M1 + M2) ** 3)
    return M2


M2 = m2(f, M1); dM2_df = (m2(f * 1.001, M1) - M2) / (f * 0.001); dM2_dM1 = (m2(f, M1 + 0.001) - M2) / 0.001
out["mass"] = dict(a_AU=a, a_err=s_a, fM=f, fM_err=s_f, M2=M2, M2_err=float(np.hypot(dM2_df * s_f, dM2_dM1 * sM1)))
# periastron date
names = ["ra", "dec", "parallax", "pmra", "pmdec", "period", "t_periastron", "eccentricity", "inclination", "arg_periastron", "pos_ascending_node", "semi_major_axis"]
corr = np.array([float(x) for x in str(o["correlations"]).strip("()[]").split(",")]); n = len(names); C = np.eye(n); k = 0
for j in range(n):
    for i in range(j): C[i, j] = C[j, i] = corr[k]; k += 1
rho = C[names.index("period"), names.index("t_periastron")]
J = 2457936.875; ncyc = round((2461454.5 - (J + o.t_periastron)) / o.period)
T = J + o.t_periastron + ncyc * o.period
sT = np.sqrt(o.t_periastron_error ** 2 + ncyc ** 2 * o.period_error ** 2 + 2 * ncyc * rho * o.t_periastron_error * o.period_error)
out["periastron"] = dict(cycles=int(ncyc), jd=T, sigma_days=float(sT), rho_P_Tp=float(rho))
# 2 K1
si = np.sin(np.radians(o.inclination)); s_si = np.cos(np.radians(o.inclination)) * np.radians(o.inclination_error)
K1 = 2 * np.pi * a * 1.495978707e8 * si / (o.period * 86400 * np.sqrt(1 - o.eccentricity ** 2))
s_K = K1 * np.sqrt((s_a / a) ** 2 + (s_si / si) ** 2 + (o.eccentricity * o.eccentricity_error / (1 - o.eccentricity ** 2)) ** 2)
out["twoK1"] = dict(value=2 * K1, err=2 * s_K, sin_i=si, sin_i_err=s_si)
json.dump(out, open(HERE / "check_results.json", "w"), indent=1, default=float)
print(json.dumps(out, indent=1, default=float))
