"""Recompute every number in the finding from the CSV files in this folder (no network).

python3 analysis.py      (numpy only; about 10 s)   -> prints a summary and writes results.json
"""
import csv, json, math, re
from datetime import datetime, timedelta
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
rng = np.random.default_rng(20261221)
N = 200_000
AU_KM, DAY_S, YR_D = 1.495978707e8, 86400.0, 365.25
J2017_5 = 2457936.875          # DR4 t_periastron is counted from J2017.5 (JD, TCB)
GAIA_T0 = 2455197.5            # Gaia epoch times are JD - 2455197.5


def read(name):
    with open(HERE / name) as f:
        return list(csv.DictReader(f))


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return np.nan


def pct(a, q):
    return [round(float(v), 4) for v in np.percentile(a, q)]


R = {}
star = read("star.csv")[0]
orb = read("orbit_dr4.csv")[0]
S = {k: num(v) for k, v in star.items()}
O = {k: num(v) for k, v in orb.items()}

# ---------------- 1. velocities: fit gamma and K with the astrometric orbit shape ----------------
P, e, w = O["period"], O["eccentricity"], math.radians(O["arg_periastron"])
Tp = J2017_5 - GAIA_T0 + O["t_periastron"]


def true_anomaly(t, P=P, e=e, Tp=Tp):
    M = 2 * np.pi * (np.asarray(t) - Tp) / P
    E = M.copy()
    for _ in range(80):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    return 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))


rv = read("rv_epochs.csv")
t = np.array([num(r["obs_time_rv"]) for r in rv]); v = np.array([num(r["radial_velocity"]) for r in rv])
s = np.array([num(r["radial_velocity_error"]) for r in rv])
f = np.cos(true_anomaly(t) + w) + e * np.cos(w)
A = np.vstack([np.ones_like(f), f]).T / s[:, None]
sol, *_ = np.linalg.lstsq(A, v / s, rcond=None)
cov = np.linalg.inv(A.T @ A)
chi2 = float(((A @ sol - v / s) ** 2).sum())
plx_c = S["parallax"] - S["tentative_parallax_bias"]
K_dark = 2 * np.pi * O["semi_major_axis"] / plx_c * AU_KM * abs(math.sin(math.radians(O["inclination"]))) / (P * DAY_S * math.sqrt(1 - e * e))
R["rv_fit"] = {"n": len(t), "gamma": round(sol[0], 2), "gamma_err": round(math.sqrt(cov[0, 0]), 2), "K": round(sol[1], 2),
               "K_err": round(math.sqrt(cov[1, 1]), 2), "chi2": round(chi2, 1), "dof": len(t) - 2,
               "K_expected_if_dark": round(K_dark, 2), "K_dr4": O["semi_amplitude_primary"], "K_dr4_err": O["semi_amplitude_primary_error"],
               "parallax_bias_corrected": round(plx_c, 4)}

# ---------------- 2. Monte Carlo over the 14 x 14 AstroSpectroSB1 covariance ----------------
names = ["ra", "dec", "parallax", "pmra", "pmdec", "period", "t_periastron", "eccentricity", "inclination",
         "arg_periastron", "pos_ascending_node", "semi_major_axis", "center_of_mass_velocity", "semi_amplitude_primary"]
mu = np.array([0.0, 0.0] + [O[n] for n in names[2:]])
sig = np.array([O[n + "_error"] for n in names])
cvec = [float(x) for x in re.findall(r"[-+0-9.eE]+", orb["correlations"])]
n = len(names); assert len(cvec) == n * (n - 1) // 2
C = np.eye(n); k = 0
for j in range(1, n):            # upper triangle, column by column
    for i in range(j):
        C[i, j] = C[j, i] = cvec[k]; k += 1
draw = rng.multivariate_normal(mu, C * np.outer(sig, sig), size=N)
d = dict(zip(names, draw.T))
plx = d["parallax"] - S["tentative_parallax_bias"]
Pd, ee, inc, a0, K = d["period"], d["eccentricity"], np.radians(d["inclination"]), d["semi_major_axis"], d["semi_amplitude_primary"]
a1 = K * Pd * DAY_S * np.sqrt(1 - ee ** 2) / (2 * np.pi * np.abs(np.sin(inc))) / AU_KM      # primary orbit from velocities
a0au = a0 / plx                                                                             # photocentre orbit from positions
fM = a1 ** 3 / (Pd / YR_D) ** 2                                                             # light-independent mass function (with i)

# primary mass: Mann et al. (2019) M_Ks relation, Table 6, n = 5, no [Fe/H] term; 2 % intrinsic scatter
MANN = [-0.642, -0.208, -8.43e-4, 7.87e-3, 1.42e-4, -2.13e-4]
Ks = rng.normal(S["ks_m"], S["ks_msigcom"], N)
MKs = Ks + 5 * np.log10(plx / 100)
x = MKs - 7.5
M1 = 10 ** sum(c * x ** i for i, c in enumerate(MANN)) * (1 + rng.normal(0, 0.02, N))


def solve_m2(fm, m1):
    m2 = np.full_like(fm, 1.0)
    for _ in range(60):
        g = m2 ** 3 / (m1 + m2) ** 2 - fm
        dg = (3 * m2 ** 2 * (m1 + m2) - 2 * m2 ** 3) / (m1 + m2) ** 3
        m2 = m2 - g / dg
    return m2


M2 = solve_m2(fM, M1)
M2_photo = solve_m2(a0au ** 3 / (Pd / YR_D) ** 2, M1)
B = M2 / (M1 + M2)
beta = B * (1 - a0au / a1)
plx_orbit = a0 / a1
R["mass"] = {"MKs": pct(MKs, [50]), "M1_mann": pct(M1, [16, 50, 84]), "mass_function_Msun": pct(fM, [16, 50, 84]),
             "M2_from_velocities": pct(M2, [2.275, 16, 50, 84, 97.725]), "P_M2_below_1": round(float((M2 < 1).mean()), 3),
             "M2_from_positions": pct(M2_photo, [16, 50, 84]),
             "light_share_G": pct(beta, [16, 50, 84, 97.725, 99.865]),
             "parallax_from_orbit_mas": pct(plx_orbit, [16, 50, 84]),
             "parallax_gaia_corrected": round(plx_c, 3)}
MG_obs = S["phot_g_mean_mag"] + 5 * math.log10(plx_c / 100)

# ---------------- 3. could the companion be ordinary stars? ----------------
# Mamajek dwarf table (version 2022.04.16): mass (Msun), M_G (mag), K0V ... M6V
MAMA = [(0.88, 5.553), (0.86, 5.65), (0.82, 5.83), (0.78, 6.20), (0.73, 6.53), (0.70, 6.83), (0.69, 7.02), (0.64, 7.57),
        (0.62, 7.74), (0.59, 8.03), (0.57, 8.16), (0.50, 8.82), (0.44, 9.29), (0.37, 10.05), (0.23, 11.21), (0.162, 12.45), (0.102, 14.26)]
mm = np.array([m for m, _ in MAMA])[::-1]; mg = np.array([g for _, g in MAMA])[::-1]
MG_of = lambda m: np.interp(np.log10(m), np.log10(mm), mg)          # flat (brightest K0V value) above 0.88 Msun: a lower bound on light
f1 = 1.0                                                             # flux of the whole system, scaled to M_G_obs
share = lambda fl: fl / f1                                          # share of the observed total, which includes the companion; above 1 = brighter than the whole system
fl_single = 10 ** (-0.4 * (MG_of(np.clip(M2, 0.102, 0.88)) - MG_obs))
fl_pair = 2 * 10 ** (-0.4 * (MG_of(np.clip(M2 / 2, 0.102, 0.88)) - MG_obs))
R["ordinary_companions"] = {"M_G_system": round(MG_obs, 3), "M2_min_drawn": round(float(M2.min()), 3),
                            "single_star_light_share": pct(share(fl_single), [0.135, 50]),
                            "equal_pair_light_share": pct(share(fl_pair), [0.135, 16, 50, 84]),
                            "fraction_of_draws_pair_allowed": float((share(fl_pair) <= beta).mean())}
# light share with the physical requirement beta >= 0 (uniform prior on [0, 1]): the draws with beta >= 0
beta_pos = beta[beta >= 0]
R["mass"]["light_share_physical_95"] = round(float(np.percentile(beta_pos, 95)), 4)
R["mass"]["fraction_draws_beta_nonnegative"] = round(float(len(beta_pos) / N), 4)
for lab, lim in (("2sigma", np.percentile(beta, 97.725)), ("3sigma", np.percentile(beta, 99.865)),
                 ("physical95", R["mass"]["light_share_physical_95"])):
    grid = np.linspace(0.102, 0.88, 5000)
    ok = grid[share(10 ** (-0.4 * (MG_of(grid) - MG_obs))) <= lim]
    R["ordinary_companions"][f"max_M_dwarf_{lab}"] = round(float(ok.max()), 3) if len(ok) else None
    R["ordinary_companions"][f"min_WD_mass_{lab}"] = round(float(np.percentile(M2, 50) - ok.max()), 3) if len(ok) else None

# ---------------- 4. colours at fixed infrared brightness ----------------
mk = read("mks_sample.csv")
mbprp = np.array([num(r["bp_rp"]) for r in mk]); g3 = np.array([num(r["phot_g_mean_mag"]) for r in mk])
ks3 = np.array([num(r["ks_m"]) for r in mk]); j3 = np.array([num(r["j_m"]) for r in mk]); p3 = np.array([num(r["parallax"]) for r in mk])
# the comparison stars use Gaia DR3 photometry, so the star's DR3 G and BP-RP are used here; its DR3 parallax (single-star
# solution, RUWE far above 1.4) is wrong by ~1 mas, so the DR4 orbit-solution parallax (bias-corrected) is used for distances
sv = {"bp_rp": S["dr3_bp_rp"], "G_Ks": S["dr3_g"] - S["ks_m"], "J_Ks": S["j_m"] - S["ks_m"], "M_G": S["dr3_g"] + 5 * math.log10(plx_c / 100)}
arrs = {"bp_rp": mbprp, "G_Ks": g3 - ks3, "J_Ks": j3 - ks3, "M_G": g3 + 5 * np.log10(p3 / 100)}
R["fixed_MKs"] = {"n": len(mk), "star_MKs": round(S["ks_m"] + 5 * math.log10(plx_c / 100), 3), "star_dr3_parallax_not_used": S["dr3_parallax"]}
for kk, a in arrs.items():
    a = a[np.isfinite(a)]
    R["fixed_MKs"][kk] = {"star": round(sv[kk], 3), "median": round(float(np.median(a)), 3),
                          "p16_p84": pct(a, [16, 84]), "percent_of_sample_below_star": round(100 * float((a < sv[kk]).mean()), 2)}

# ---------------- 5. ultraviolet ----------------
nb = read("neighbours.csv")
G_nb = np.array([num(r["phot_g_mean_mag"]) for r in nb]); sep = np.array([num(r["galex_sep"]) for r in nb])
nuv = np.array([num(r["nuv"]) for r in nb]); fuv = np.array([num(r["fuv"]) for r in nb])
art = np.array([num(r["nuv_artifact"]) for r in nb]); actv = np.array([num(r["activityindex_espcs"]) for r in nb])
use = (sep < 3) & np.isfinite(nuv) & (art == 0)
nuvG = (nuv - G_nb)[use]; fuvG = (fuv - G_nb)[use]; fuvG = fuvG[np.isfinite(fuvG)]
fnuv = (fuv - nuv)[use]; fnuv = fnuv[np.isfinite(fnuv)]
G = S["phot_g_mean_mag"]
MG_nb = G_nb + 5 * np.log10(np.array([num(r["parallax"]) for r in nb]) / 100)
dMG = MG_obs - float(np.median(MG_nb))
plx_needed = plx_c / 10 ** (dMG / 5)       # parallax at which the star would have the median brightness for its colour
R["same_colour"] = {"n": len(nb), "median_M_G": round(float(np.median(MG_nb)), 3), "star_M_G": round(MG_obs, 3),
                    "star_minus_median": round(dMG, 3), "percent_fainter_than_star": round(100 * float((MG_nb > MG_obs).mean()), 2),
                    "parallax_needed_for_median_brightness": round(plx_needed, 3),
                    "fraction_orbit_parallax_draws_below_that": float((plx_orbit <= plx_needed).mean()),
                    "sigma_of_that_gap": round(float((np.median(plx_orbit) - plx_needed) / np.std(plx_orbit)), 1)}
st = {"nuv": S["nuv"], "nuv_err": S["nuv_err"], "fuv": S["fuv"], "fuv_err": S["fuv_err"], "sep_arcsec": S["galex_sep"],
      "nuv_minus_G": round(S["nuv"] - G, 3), "fuv_minus_G": round(S["fuv"] - G, 3), "fuv_minus_nuv": round(S["fuv"] - S["nuv"], 3)}
ab = lambda m: 3631e6 * 10 ** (-0.4 * m)              # AB mag -> microJansky
abm = lambda fl: -2.5 * np.log10(fl / 3631e6)
med = float(np.median(nuvG)); rsd = float(1.4826 * np.median(np.abs(nuvG - med)))
nuv_dw = ab(G + med); nuv_dw_err = nuv_dw * rsd * math.log(10) / 2.5
nuv_ex = ab(S["nuv"]) - nuv_dw; nuv_ex_err = math.hypot(ab(S["nuv"]) * S["nuv_err"] * math.log(10) / 2.5, nuv_dw_err)
# the K dwarf's own FUV: bounded by the brightest FUV among neighbours with ordinary UV colours (FUV-NUV >= 2,
# i.e. no hot companion of their own); we take half of that bound, +/- half
fuvG_all = (fuv - G_nb)[use]; fmn_all = (fuv - nuv)[use]
ordinary = np.isfinite(fuvG_all) & (fmn_all >= 2)
fuv_cap = ab(G + fuvG_all[ordinary].min())
fuv_ex = ab(S["fuv"]) - fuv_cap / 2; fuv_ex_err = math.hypot(ab(S["fuv"]) * S["fuv_err"] * math.log(10) / 2.5, fuv_cap / 2)
dmod = 5 * math.log10(1000 / plx_c / 10)
MN, MF = abm(nuv_ex) - dmod, abm(fuv_ex) - dmod
sN = 2.5 / math.log(10) * nuv_ex_err / nuv_ex; sF = 2.5 / math.log(10) * fuv_ex_err / fuv_ex
R["uv"] = {"star": st, "neighbours_with_nuv": int(use.sum()), "neighbours_fuv_detected": int(len(fuvG)),
           "nuv_minus_G_median": round(med, 3), "nuv_minus_G_p2.5_p97.5": pct(nuvG, [2.5, 97.5]),
           "n_neighbours_as_bright_in_nuv": int((nuvG <= st["nuv_minus_G"]).sum()),
           "nuv_excess_factor": round(float(10 ** (-0.4 * (st["nuv_minus_G"] - med))), 1),
           "fuv_minus_G_min": round(float(fuvG.min()), 3), "fuv_minus_nuv_min": round(float(fnuv.min()), 3), "fuv_minus_nuv_median": round(float(np.median(fnuv)), 3),
           "n_neighbours_as_bright_in_fuv": int((fuvG_all[np.isfinite(fuvG_all)] <= st["fuv_minus_G"]).sum()),
           "neighbours_as_bright_in_fuv": [{"source_id": nb[i]["source_id"], "fuv_minus_G": round(float(fuv[i] - G_nb[i]), 2), "fuv_minus_nuv": round(float(fuv[i] - nuv[i]), 2)}
                                           for i in np.where(use & np.isfinite(fuv) & (fuv - G_nb <= st["fuv_minus_G"]))[0]],
           "n_neighbours_fuv_minus_nuv_below_2": int((fmn_all[np.isfinite(fmn_all)] < 2).sum()),
           "fuv_minus_G_brightest_ordinary": round(float(fuvG_all[ordinary].min()), 3),
           "excess_uJy": {"nuv": round(nuv_ex, 1), "nuv_err": round(nuv_ex_err, 1), "fuv": round(fuv_ex, 1), "fuv_err": round(fuv_ex_err, 1)},
           "distance_pc": round(1000 / plx_c, 2),
           "companion_abs_mag": {"NUV": round(MN, 3), "NUV_err": round(sN, 3), "FUV": round(MF, 3), "FUV_err": round(sF, 3), "FUV_minus_NUV": round(MF - MN, 3)}}


def models(kind):
    rows = read(f"montreal_{kind}.csv")
    out = {}
    for r in rows:
        out.setdefault(float(r["mass"]), []).append([num(r["teff"]), num(r["G3"]), num(r["NUV"]), num(r["FUV"]), num(r["age_yr"])])
    for m in out:
        a = np.array(out[m]); a = a[np.isfinite(a).all(1)]; out[m] = a[np.argsort(a[:, 0])]
    return out


TG = np.linspace(4000, 40000, 18001)


def on_grid(tab):
    return [np.interp(TG, tab[:, 0], tab[:, c]) for c in (1, 2, 3, 4)]   # G3, NUV, FUV, age


def fit_single(kind):
    res = []
    for m, tab in sorted(models(kind).items()):
        Gm, Nm, Fm, Am = on_grid(tab)
        chi = ((Nm - MN) / sN) ** 2 + ((Fm - MF) / sF) ** 2
        i = int(np.argmin(chi))
        gshare = 10 ** (-0.4 * (Gm[i] + dmod - G))
        res.append({"mass": m, "teff": int(round(TG[i], -1)), "chi2": round(float(chi[i]), 1), "FUV_minus_NUV_model": round(float(Fm[i] - Nm[i]), 2),
                    "G_share_percent": round(100 * gshare, 2), "cooling_age_Myr": round(float(Am[i]) / 1e6)})
    return res


R["single_DA"] = fit_single("da")
R["single_DB"] = fit_single("db")

# two DA white dwarfs whose masses add up to the orbit's median companion mass
# (mass and light share are correlated in the orbit, so joint_test.py, not this fixed mass, tests whether a pair is allowed)
DA = models("da"); dam = sorted(DA)
grids = {m: on_grid(DA[m]) for m in dam}


def at_mass(m):
    lo = max(x for x in dam if x <= m + 1e-9); hi = min(x for x in dam if x >= m - 1e-9)
    wgt = 0 if hi == lo else (m - lo) / (hi - lo)
    return [(1 - wgt) * a + wgt * b for a, b in zip(grids[lo], grids[hi])]


Mtot = float(np.median(M2)); fl = lambda mag: 10 ** (-0.4 * mag)
dbl = []
for ma in np.round(np.arange(0.30, Mtot / 2 + 1e-9, 0.02), 2):
    G1, N1, F1, _ = at_mass(ma); G2, N2, F2, _ = at_mass(Mtot - ma)
    best = None
    for j in range(0, len(TG), 10):
        Nt = -2.5 * np.log10(fl(N1[j]) + fl(N2)); Ft = -2.5 * np.log10(fl(F1[j]) + fl(F2))
        chi = ((Nt - MN) / sN) ** 2 + ((Ft - MF) / sF) ** 2; kx = int(np.argmin(chi))
        if best is None or chi[kx] < best[0]:
            gs = fl(-2.5 * np.log10(fl(G1[j]) + fl(G2[kx])) + dmod - G)
            best = (float(chi[kx]), TG[j], TG[kx], 100 * gs)
    dbl.append({"m1": float(ma), "m2": round(Mtot - ma, 2), "chi2": round(best[0], 2), "teff1": int(round(best[1], -1)),
                "teff2": int(round(best[2], -1)), "G_share_percent": round(best[3], 2)})
lowest = min(r["G_share_percent"] for r in dbl) / 100
R["double_DA"] = {"total_mass": round(Mtot, 3), "fits": dbl,
                  "fraction_of_light_share_draws_at_or_above_lowest_pair_share": round(float((beta >= lowest).mean()), 4),
                  "same_among_draws_with_beta_nonnegative": round(float((beta_pos >= lowest).mean()), 4)}

# heavy white dwarf + an unusually UV-bright K dwarf
heavy = []
for m in (1.0, 1.1):
    Gm, Nm, Fm, _ = grids[m]
    i = int(np.argmin(np.abs(Fm - MF)))
    need = ab(S["nuv"]) - ab(Nm[i] + dmod)
    heavy.append({"mass": m, "teff_from_FUV": int(round(TG[i], -1)), "K_dwarf_NUV_minus_G_needed": round(float(abm(need) - G), 2),
                  "neighbours_that_bright": int((nuvG <= abm(need) - G).sum())})
R["heavy_WD_plus_active_dwarf"] = heavy

# ---------------- 6. activity ----------------
a = actv[np.isfinite(actv)]
R["activity"] = {"star_index_nm": S["activityindex_espcs"], "star_err": S["activityindex_espcs_uncertainty"], "n_neighbours": int(len(a)),
                 "neighbour_median": round(float(np.median(a)), 4), "neighbour_p84": round(float(np.percentile(a, 84)), 4),
                 "percent_neighbours_higher": round(100 * float((a > S["activityindex_espcs"]).mean()), 1),
                 "halpha_ew_nm": S["ew_espels_halpha"], "halpha_ew_err": S["ew_espels_halpha_uncertainty"],
                 "gaia_variable_flag": star["phot_variable_flag"]}

# ---------------- 7. close approaches ----------------
iP, iT = names.index("period"), names.index("t_periastron")
rho = C[iP, iT]
jd2dt = lambda jd: datetime(2000, 1, 1, 12) + timedelta(days=jd - 2451545.0)
per = []
for nn in range(1, 4):
    jd = J2017_5 + O["t_periastron"] + nn * P
    err = math.sqrt(O["t_periastron_error"] ** 2 + (nn * O["period_error"]) ** 2 + 2 * nn * rho * O["t_periastron_error"] * O["period_error"])
    per.append({"n": nn, "jd_tcb": round(jd, 2), "date": jd2dt(jd).strftime("%Y-%m-%d"), "err_days": round(err, 1)})
R["periastron"] = per

# companion mass if the K dwarf had Gaia's FLAME masses instead of the M_Ks one
R["mass"]["M2_for_flame_M1"] = {str(round(S[k], 3)): pct(solve_m2(fM, np.full(N, S[k])), [16, 50, 84]) for k in ("mass_flame_spec", "mass_flame")}

# ---------------- 8. quoted Gaia astrophysical parameters ----------------
R["gaia_ap"] = {k: S[k] for k in ("teff_gspspec_calib", "logg_gspspec_calib", "mh_gspspec_calib", "alphafe_gspspec_calib",
                                  "teff_gspphot", "mh_gspphot", "radius_flame", "lum_flame", "radius_flame_spec", "lum_flame_spec", "mass_flame", "mass_flame_spec")}

with open(HERE / "results.json", "w") as fh:
    json.dump(R, fh, indent=1, default=float)

# ---------------- summary ----------------
m = R["mass"]; u = R["uv"]
print(f"velocity fit: K = {R['rv_fit']['K']} +/- {R['rv_fit']['K_err']} km/s (expected if dark: {R['rv_fit']['K_expected_if_dark']}), chi2 {R['rv_fit']['chi2']}/{R['rv_fit']['dof']}")
print(f"M1 (Mann) {m['M1_mann']}; M2 {m['M2_from_velocities']} (2.3/16/50/84/97.7 %); P(M2<1) {m['P_M2_below_1']}")
print(f"light share {m['light_share_G']} (16/50/84/97.7/99.87 %); orbit parallax {m['parallax_from_orbit_mas']} vs {m['parallax_gaia_corrected']}")
print("ordinary companions:", R["ordinary_companions"])
print("fixed M_Ks:", json.dumps(R["fixed_MKs"]))
print(f"UV: {u['neighbours_with_nuv']} neighbours, NUV-G median {u['nuv_minus_G_median']}, star {u['star']['nuv_minus_G']}, x{u['nuv_excess_factor']}; "
      f"FUV detected {u['neighbours_fuv_detected']}, min FUV-G {u['fuv_minus_G_min']}, min FUV-NUV {u['fuv_minus_nuv_min']}; companion {u['companion_abs_mag']}")
print("single DA:", [(r["mass"], r["teff"], r["chi2"]) for r in R["single_DA"]])
print("single DB:", [(r["mass"], r["teff"], r["chi2"]) for r in R["single_DB"]])
print("double DA:", [(r["m1"], r["m2"], r["chi2"], r["teff1"], r["teff2"], r["G_share_percent"]) for r in dbl])
print("heavy WD + active dwarf:", heavy)
print("activity:", R["activity"])
print("periastron:", per)
