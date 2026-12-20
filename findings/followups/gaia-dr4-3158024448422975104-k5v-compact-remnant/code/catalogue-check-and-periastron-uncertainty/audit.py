"""Follow-up audit of Gaia DR4 3158024448422975104 (TIC 374988349).

Usage: python3 audit.py DATA_DIR        Writes results.json next to this script.
Downloads public Gaia DR4 data into DATA_DIR (once), then:
 1. companion mass from the nss_two_body_orbit_supp Orbital solution, drawing 200,000 times from its
    full 12-parameter covariance, for three primary masses and three parallax zero points;
 2. date of the 2027 periastron and the size of the radial-velocity swing (2 K1), with uncertainties;
 3. radial-velocity curves for the two astrometric branches (omega and omega+180 deg) around the periastron;
 4. how common the solution's flag value is among main-table and supplementary Orbital solutions;
 5. Gaia's own scan-angle and periodogram diagnostics (spurious_signal table) and the combined RVS velocity.
Needs numpy, pandas, astropy.
"""
import io, json, re, sys, time, pathlib, urllib.error, urllib.parse, urllib.request
import numpy as np, pandas as pd

SID = 3158024448422975104
TAP = "https://gea.esac.esa.int/tap-server/tap"
D = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "data"); D.mkdir(parents=True, exist_ok=True)
OUT = pathlib.Path(__file__).resolve().parent / "results.json"
rng = np.random.default_rng(20261220); N = 200_000
J2017_5 = 2457936.875                      # DR4 t_periastron is counted from J2017.5 (BJD)


def tap(q, name, mode="sync"):
    p = D / name
    if not p.exists():
        body = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}
        if mode == "sync":
            for k in range(6):              # the archive sometimes answers 503: wait and retry
                try:
                    with urllib.request.urlopen(TAP + "/sync", data=urllib.parse.urlencode(body).encode(), timeout=300) as r:
                        p.write_bytes(r.read()); break
                except urllib.error.HTTPError as e:
                    if k == 5: raise
                    print("TAP retry", k, e); time.sleep(20)
        else:                               # async for the all-sky counts
            body["PHASE"] = "RUN"
            with urllib.request.urlopen(TAP + "/async", data=urllib.parse.urlencode(body).encode(), timeout=120) as r:
                loc = r.url
            for _ in range(300):
                with urllib.request.urlopen(loc + "/phase", timeout=60) as r:
                    ph = r.read().decode().strip()
                if ph in ("COMPLETED", "ERROR", "ABORTED"): break
                time.sleep(4)
            assert ph == "COMPLETED", ph
            with urllib.request.urlopen(loc + "/results/result", timeout=300) as r:
                p.write_bytes(r.read())
    return pd.read_csv(p)


def datalink(rt, name):
    p = D / name
    if not p.exists():
        u = "https://gea.esac.esa.int/data-server/data?" + urllib.parse.urlencode(
            {"ID": f"Gaia DR4 {SID}", "RETRIEVAL_TYPE": rt, "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": "votable", "RELEASE": "Gaia DR4"})
        with urllib.request.urlopen(u, timeout=300) as r: p.write_bytes(r.read())
    from astropy.io.votable import parse
    return next(parse(str(p)).iter_tables()).to_table().to_pandas()


gs = tap(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id={SID}", "gaia_source.csv").iloc[0]
o = tap(f"SELECT * FROM gaiadr4.nss_two_body_orbit_supp WHERE source_id={SID}", "nss_two_body_orbit_supp.csv").iloc[0]
nm = tap(f"SELECT * FROM gaiadr4.nss_masses_supp WHERE source_id={SID}", "nss_masses_supp.csv").iloc[0]
ap = tap(f"SELECT * FROM gaiadr4.ap_xp WHERE source_id={SID}", "ap_xp.csv").iloc[0]
ss = tap(f"SELECT * FROM gaiadr4.spurious_signal WHERE source_id={SID}", "spurious_signal.csv").iloc[0]
main_n = tap(f"SELECT COUNT(*) AS n FROM gaiadr4.nss_two_body_orbit WHERE source_id={SID}", "main_count.csv").iloc[0]["n"]
fl_supp = tap("SELECT solution_type, flags, COUNT(*) AS n FROM gaiadr4.nss_two_body_orbit_supp GROUP BY solution_type, flags",
              "flags_supp.csv", "async")
fl_main = tap("SELECT flags, COUNT(*) AS n FROM gaiadr4.nss_two_body_orbit WHERE solution_type='Orbital' GROUP BY flags",
              "flags_main_orbital.csv", "async")
rv = datalink("EPOCH_PARAMETERS_RVS_SINGLE", "epoch_rv.xml")
R = {}

# ---------------------------------------------------------------- catalogue values
R["solution"] = {k: (float(o[k]) if k != "solution_type" else str(o[k])) for k in
                 ["solution_type", "period", "period_error", "t_periastron", "t_periastron_error", "eccentricity", "eccentricity_error",
                  "inclination", "inclination_error", "arg_periastron", "arg_periastron_error", "semi_major_axis", "semi_major_axis_error",
                  "parallax", "parallax_error", "significance", "gof", "efficiency", "astrometric_n_good_obs_al"]}
R["solution"]["flags"] = int(o["flags"]); R["solution"]["flag_bits"] = [b for b in range(64) if int(o["flags"]) >> b & 1]
R["solution"]["in_main_table"] = int(main_n)
R["gaia_source"] = dict(astrometry_origin=str(gs.astrometry_origin), parallax_single_star=float(gs.parallax), ruwe=float(gs.ruwe),
                        tentative_parallax_bias=float(gs.tentative_parallax_bias), radial_velocity=float(gs.radial_velocity),
                        radial_velocity_error=float(gs.radial_velocity_error), rv_nb_transits=int(gs.rv_nb_transits), G=float(gs.phot_g_mean_mag))
R["nss_masses_supp"] = {k: float(nm[k]) for k in ["m1", "m1_lower", "m1_upper", "m2", "m2_lower", "m2_upper"]}
R["nss_masses_supp"]["m1_ref"] = str(nm.m1_ref)
R["ap_xp"] = {k: float(ap[k]) for k in ["teff_gspphot", "logg_gspphot", "mh_gspphot", "ag_gspphot", "absmag_g_gspphot", "mass_flame", "distance_gspphot"]}
R["spurious_signal"] = {k: float(ss[k]) for k in ["astro_circ_freq", "astro_circ_freq_fap", "astro_scanangle_ampl35_over_error",
                                                   "phot_g_freq", "phot_g_freq_fap", "phot_g_scanangle_ampl24_over_error"]}
R["spurious_signal"]["astro_circ_period_d"] = 1 / float(ss.astro_circ_freq)

# ---------------------------------------------------------------- flag value: how common?
f0 = int(o["flags"])
sup_orb = fl_supp[fl_supp.solution_type == "Orbital"]
R["flag_census"] = dict(
    main_orbital_total=int(fl_main["n"].sum()), main_orbital_same_flag=int(fl_main.loc[fl_main["flags"] == f0, "n"].sum()),
    main_orbital_same_bits_any=int(fl_main.loc[[(int(x) & f0) == f0 for x in fl_main["flags"]], "n"].sum()),
    supp_orbital_total=int(sup_orb["n"].sum()), supp_orbital_same_flag=int(sup_orb.loc[sup_orb["flags"] == f0, "n"].sum()))

# ---------------------------------------------------------------- covariance draws
names = ["ra", "dec", "parallax", "pmra", "pmdec", "period", "t_periastron", "eccentricity", "inclination",
         "arg_periastron", "pos_ascending_node", "semi_major_axis"]
corr = np.array([float(x) for x in str(o["correlations"]).strip("()[]").split(",")])
n = len(names); C = np.eye(n); k = 0
for j in range(n):              # upper triangle, column-major
    for i in range(j):
        C[i, j] = C[j, i] = corr[k]; k += 1
assert k == len(corr) and np.all(np.linalg.eigvalsh(C) > 0)
val = np.array([o[x] for x in names], float); err = np.array([o[x + "_error"] for x in names], float)
X = rng.multivariate_normal(val, C * np.outer(err, err), N)
P, Tp, e, inc, w, a0 = X[:, 5], X[:, 6], X[:, 7], np.radians(X[:, 8]), np.radians(X[:, 9]), X[:, 11]
pct = lambda x, q=(2.275, 15.87, 50, 84.13, 97.725): [float(np.percentile(x, qq)) for qq in q]
R["key_correlations"] = {f"{a}~{b}": float(C[names.index(a), names.index(b)]) for a, b in
                         [("eccentricity", "t_periastron"), ("period", "t_periastron"), ("parallax", "semi_major_axis")]}


def m2_of(f, M1):
    M2 = np.full_like(f, 1.0)
    for _ in range(60):
        M2 -= (M2 ** 3 / (M1 + M2) ** 2 - f) / ((3 * M2 ** 2 * (M1 + M2) - 2 * M2 ** 3) / (M1 + M2) ** 3)
    return M2


R["mass"] = {}
plx_cases = {"bias_corrected": X[:, 2] - gs.tentative_parallax_bias, "parent_2.457": X[:, 2] + (2.457 - o.parallax),
             "raw": X[:, 2]}
M1_cases = {"lamost_0.68": rng.normal(0.68, 0.03, N), "gaia_isoclum_0.68": rng.normal(nm.m1, (nm.m1_upper - nm.m1_lower) / 2, N),
            "flame_0.73": np.full(N, float(ap.mass_flame))}
for pl, plx in plx_cases.items():
    aAU = a0 / plx; f = aAU ** 3 / (P / 365.25) ** 2
    R["mass"][pl] = dict(parallax=float(np.median(plx)), a_AU=pct(aAU), fM=pct(f))
    for ml, M1 in M1_cases.items():
        M2 = m2_of(f, M1)
        R["mass"][pl][ml] = dict(M2=pct(M2), P_M2_below_1p0=float(np.mean(M2 < 1.0)))
        if pl == "bias_corrected" and ml == "lamost_0.68": M2_main = M2

# ---------------------------------------------------------------- periastron and RV swing
nper = np.round((2461454.5 - (J2017_5 + o.t_periastron)) / o.period)
Tnext = J2017_5 + Tp + nper * P
plx = plx_cases["bias_corrected"]; aAU = a0 / plx
K1 = 2 * np.pi * aAU * 1.495978707e8 * np.abs(np.sin(inc)) / (P * 86400 * np.sqrt(1 - e ** 2))
from astropy.time import Time
R["ephemeris"] = dict(cycles_since_solution=int(nper), periastron_jd=pct(Tnext), periastron_iso=[Time(x, format="jd").iso[:16] for x in pct(Tnext)],
                      periastron_sigma_days=float(np.std(Tnext)), K1=pct(K1), twoK1=pct(2 * K1),
                      sin_i=pct(np.abs(np.sin(inc))), parent_window_jd=[2461454.5, 2461455.1], parent_twoK1=[13.0, 13.7])


def vr(t, P, Tp, e, w, K):          # radial velocity about the systemic velocity
    M = 2 * np.pi * (t - Tp) / P; E = M.copy()
    for _ in range(80):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return K * (np.cos(nu + w) + e * np.cos(w))


tgrid = np.arange(Time("2026-11-01").jd, Time("2027-05-01").jd, 1.0)
sub = rng.choice(N, 4000, replace=False)
curves = {}
for br, dw in [("omega", 0.0), ("omega_plus_180", np.pi)]:
    V = np.array([vr(tgrid, P[s], J2017_5 + Tp[s], e[s], w[s] + dw, K1[s]) for s in sub])
    curves[br] = dict(p16=np.percentile(V, 15.87, axis=0).tolist(), p50=np.percentile(V, 50, axis=0).tolist(),
                      p84=np.percentile(V, 84.13, axis=0).tolist())
    # change between 30 days before and 30 days after the nominal periastron
    tb, ta = Time("2027-01-19").jd, Time("2027-03-20").jd
    dv = np.array([vr(np.array([ta]), P[s], J2017_5 + Tp[s], e[s], w[s] + dw, K1[s])[0] -
                   vr(np.array([tb]), P[s], J2017_5 + Tp[s], e[s], w[s] + dw, K1[s])[0] for s in sub])
    curves[br]["dv_jan19_to_mar20"] = pct(dv)
R["rv_curves"] = dict(jd=tgrid.tolist(), **curves)

# systemic velocity from Gaia's combined RVS value: orbital mean over the RVS transit times
t_rvs = rv.obs_time_rv.values + 2455197.5
for br, dw in [("omega", 0.0), ("omega_plus_180", np.pi)]:
    m = np.array([np.mean(vr(t_rvs, P[s], J2017_5 + Tp[s], e[s], w[s] + dw, K1[s])) for s in sub[:2000]])
    R.setdefault("gamma_from_gaia_rv", {})[br] = dict(orbit_mean_over_rvs_transits=pct(m), gamma=float(gs.radial_velocity - np.median(m)))
# share of the orbit spent within 1 km/s of the systemic velocity (why two away-from-periastron spectra look alike)
tt = np.linspace(0, o.period, 4000)
v1 = vr(tt, o.period, 0.0, o.eccentricity, np.radians(o.arg_periastron), float(np.median(K1)))
R["time_fraction_within_1kms_of_gamma"] = float(np.mean(np.abs(v1) < 1.0))
R["mass_hist"] = dict(edges=np.linspace(0.9, 1.4, 101).tolist(), counts=np.histogram(M2_main, np.linspace(0.9, 1.4, 101))[0].tolist())
json.dump(R, open(OUT, "w"), indent=1, default=float)
print(json.dumps({k: R[k] for k in ["solution", "flag_census", "spurious_signal", "ephemeris", "gamma_from_gaia_rv", "time_fraction_within_1kms_of_gamma"]}, indent=1, default=float))
for pl in R["mass"]:
    print(pl, {k: [round(x, 3) for x in v["M2"]] for k, v in R["mass"][pl].items() if isinstance(v, dict)}, "fM", [round(x, 3) for x in R["mass"][pl]["fM"]])
for br in ("omega", "omega_plus_180"): print(br, "dv Jan19->Mar20", [round(x, 2) for x in R["rv_curves"][br]["dv_jan19_to_mar20"]])
