"""Follow-up audit of TYC 6174-522-1 (Gaia DR4 6257647851398552960).

Usage: python3 audit.py DATA_DIR
Downloads public Gaia DR4 data into DATA_DIR (once), then
 1. fits the 52 Gaia epoch velocities and tests which reference epoch t_periastron uses;
 2. turns the AstroSpectroSB1 orbit (with its full 14x14 covariance) into the companion's
    share of the G-band light, from the photocentre orbit a0 against the primary's orbit a1;
 3. measures the primary's luminosity from its spectral energy distribution and its mass
    from SSE single-star tracks (Hurley et al. 2000, via COSMIC);
 4. compares the measured light share with that of a main-sequence companion
    (Mamajek dwarf table, version 2022.04.16) for several primary masses.
Writes results.json next to this script.  Needs numpy, scipy, pandas, astropy, cosmic-popsynth.
"""
import io, json, os, re, sys, time, pathlib, urllib.parse, urllib.request
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from scipy.stats import norm

SID = 6257647851398552960
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
DS = "https://gea.esac.esa.int/data-server/data"
D = pathlib.Path(sys.argv[1] if len(sys.argv) > 1 else "data"); D.mkdir(parents=True, exist_ok=True)
OUT = pathlib.Path(__file__).resolve().parent / "results.json"
rng = np.random.default_rng(20261220)
NMC = 200_000


def tap(q, name):
    p = D / name
    if not p.exists():
        body = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode()
        for k in range(4):
            try:
                with urllib.request.urlopen(TAP, data=body, timeout=300) as r:
                    p.write_bytes(r.read()); break
            except Exception as e:
                print("TAP retry", k, e); time.sleep(10)
    return pd.read_csv(p)


def datalink(rt, name):
    p = D / name
    if not p.exists():
        u = DS + "?" + urllib.parse.urlencode({"ID": f"Gaia DR4 {SID}", "RETRIEVAL_TYPE": rt,
                                               "DATA_STRUCTURE": "DATAMODEL_GAIA", "FORMAT": "votable", "RELEASE": "Gaia DR4"})
        with urllib.request.urlopen(u, timeout=300) as r:
            p.write_bytes(r.read())
    from astropy.io.votable import parse
    return next(parse(str(p)).iter_tables()).to_table().to_pandas()


# ---------------------------------------------------------------- data
gs = tap(f"SELECT * FROM gaiadr4.gaia_source WHERE source_id={SID}", "gaia_source.csv").iloc[0]
orb = tap(f"SELECT * FROM gaiadr4.nss_two_body_orbit WHERE source_id={SID}", "nss_two_body_orbit.csv").iloc[0]
nm = tap(f"SELECT * FROM gaiadr4.nss_masses WHERE source_id={SID}", "nss_masses.csv").iloc[0]
apx = tap(f"SELECT * FROM gaiadr4.ap_xp WHERE source_id={SID}", "ap_xp.csv").iloc[0]
aps = tap(f"SELECT * FROM gaiadr4.ap_rvs WHERE source_id={SID}", "ap_rvs.csv").iloc[0]
tm = tap(f"""SELECT t.designation,t.j_m,t.h_m,t.ks_m,t.ph_qual FROM gaiadr3.tmass_psc_xsc_best_neighbour x
 JOIN gaiadr1.tmass_original_valid t ON t.designation=x.original_ext_source_id WHERE x.source_id={SID}""", "tmass.csv").iloc[0]
wi = tap(f"""SELECT w.w1mpro,w.w2mpro,w.ph_qual FROM gaiadr3.allwise_best_neighbour x
 JOIN gaiadr1.allwise_original_valid w ON w.allwise_oid=x.allwise_oid WHERE x.source_id={SID}""", "allwise.csv").iloc[0]
rv = datalink("EPOCH_PARAMETERS_RVS_SINGLE", "epoch_rv.xml")
R = {}

# ---------------------------------------------------------------- 1. epoch velocities
rv = rv[np.isfinite(rv.radial_velocity)]
t, v, s = rv.obs_time_rv.values, rv.radial_velocity.values, rv.radial_velocity_error.values  # t: BJD - 2455197.5


def kep(t, P, Tp, e, w, K, g):
    M = 2 * np.pi * (t - Tp) / P; E = M.copy()
    for _ in range(60):
        E = E - (E - e * np.sin(E) - M) / (1 - e * np.cos(E))
    nu = 2 * np.arctan2(np.sqrt(1 + e) * np.sin(E / 2), np.sqrt(1 - e) * np.cos(E / 2))
    return g + K * (np.cos(nu + w) + e * np.cos(w))


J2017_5, J2016_0 = 2457936.875 - 2455197.5, 2457389.0 - 2455197.5
gaia_pars = lambda ref: [orb.period, ref + orb.t_periastron, orb.eccentricity, np.radians(orb.arg_periastron),
                         orb.semi_amplitude_primary, orb.center_of_mass_velocity]
for lab, ref in [("J2017.5", J2017_5), ("J2016.0", J2016_0)]:
    r_ = v - kep(t, *gaia_pars(ref))
    R[f"rv_chi2_gaia_orbit_{lab}"] = float(np.sum((r_ / s) ** 2)); R[f"rv_rms_gaia_orbit_{lab}"] = float(np.std(r_))
fit = least_squares(lambda p: (v - kep(t, *p)) / s, gaia_pars(J2017_5), x_scale=[1, 10, .01, .1, .3, .1])
chi2 = float(np.sum(fit.fun ** 2)); dof = len(v) - 6
cv = np.linalg.inv(fit.jac.T @ fit.jac) * chi2 / dof  # errors scaled to reduced chi2
er = np.sqrt(np.diag(cv))
R["rv_free_fit"] = dict(n=int(len(v)), chi2=chi2, dof=dof, P=fit.x[0], P_err=er[0], Tp_minus_J2017_5=fit.x[1] - J2017_5,
                        Tp_err=er[1], e=fit.x[2], e_err=er[2], omega_deg=np.degrees(fit.x[3]) % 360,
                        omega_err=np.degrees(er[3]), K=fit.x[4], K_err=er[4], gamma=fit.x[5], gamma_err=er[5],
                        gaia_t_periastron=float(orb.t_periastron))
R["rv_curve"] = dict(t=t.tolist(), v=v.tolist(), s=s.tolist())
R["orbit"] = dict(P=float(orb.period), Tp=float(orb.t_periastron), e=float(orb.eccentricity), w=float(orb.arg_periastron),
                  K=float(orb.semi_amplitude_primary), g=float(orb.center_of_mass_velocity), i=float(orb.inclination),
                  a0_mas=float(orb.semi_major_axis), parallax=float(orb.parallax), parallax_bias=float(gs.tentative_parallax_bias))

# ---------------------------------------------------------------- 2. light share from a0 vs a1
names = ["ra", "dec", "parallax", "pmra", "pmdec", "period", "t_periastron", "eccentricity", "inclination",
         "arg_periastron", "pos_ascending_node", "semi_major_axis", "center_of_mass_velocity", "semi_amplitude_primary"]
val = np.array([orb[n] for n in names], float)
err = np.array([orb[n + "_error"] for n in names], float); err[:2] /= 3.6e6  # mas -> deg (unused below)
corr = np.array([float(x) for x in str(orb.correlations).strip("()[]").split(",")])
n = len(names); C = np.eye(n); k = 0
for j in range(n):           # upper triangle, column-major
    for i in range(j):
        C[i, j] = C[j, i] = corr[k]; k += 1
assert k == len(corr) and np.all(np.linalg.eigvalsh(C) > 0)
X = rng.multivariate_normal(val, C * np.outer(err, err), NMC)
bias = float(gs.tentative_parallax_bias)
AG = float(apx.ag_gspphot); G = float(gs.phot_g_mean_mag)


def solve(X, M1, use_bias=True):
    plx = X[:, 2] - (bias if use_bias else 0.0)
    a0 = X[:, 11] / plx                                         # AU, photocentre
    e, inc, K, Pd = X[:, 7], np.radians(X[:, 8]), X[:, 13], X[:, 5]
    a1 = K * Pd * 86400 * np.sqrt(1 - e ** 2) / (2 * np.pi * np.abs(np.sin(inc))) / 1.495978707e8  # AU, primary
    f = a1 ** 3 / (Pd / 365.25) ** 2
    M2 = np.full_like(f, 0.6)
    for _ in range(60):                                          # a1^3/P^2 = M2^3/(M1+M2)^2
        g = M2 ** 3 / (M1 + M2) ** 2 - f
        M2 -= g / ((3 * M2 ** 2 * (M1 + M2) - 2 * M2 ** 3) / (M1 + M2) ** 3)
    B = M2 / (M1 + M2)
    beta = B * (1 - a0 / a1)                                     # companion share of G light
    MG1 = G - AG + 5 * np.log10(plx / 100)
    return a0, a1, M2, beta, MG1


pct = lambda x, q=(2.275, 15.87, 50, 84.13, 97.725, 99.865): [float(np.percentile(x, qq)) for qq in q]
M1_gaia = rng.normal(nm.m1, (nm.m1_upper - nm.m1_lower) / 2, NMC)
for ub in (True, False):
    a0, a1, M2, beta, MG1 = solve(X, M1_gaia, ub)
    R[f"light_share_{'biascorr' if ub else 'rawplx'}"] = dict(a0_AU=float(np.median(a0)), a1_AU=float(np.median(a1)),
        a0_over_a1=pct(a0 / a1), M2=pct(M2), beta_pct_2_16_50_84_98_99_87=pct(beta), MG1=pct(MG1, (16, 50, 84)))
R["gaia_nss_masses"] = {k: float(nm[k]) for k in ["m1", "m1_lower", "m1_upper", "m2", "m2_lower", "m2_upper",
                                                   "fluxratio", "fluxratio_lower", "fluxratio_upper"]}
R["gaia_nss_masses"]["m1_ref"] = str(nm.m1_ref)

# ---------------------------------------------------------------- 3. primary luminosity and mass
h, c, kB = 6.62607015e-34, 2.99792458e8, 1.380649e-23
A0 = float(apx.azero_gspphot); Teff = float(aps.teff_gspspec_calib)
jy = lambda F, lum: F * 1e-26 * c / (lum * 1e-6) ** 2 * 1e-6        # Jy -> W m-2 um-1
bands = [("BP", .5110, gs.phot_bp_mean_mag, jy(3552.01, .5110), 1.08), ("G", .6230, gs.phot_g_mean_mag, jy(3228.75, .6230), .83),
         ("RP", .7769, gs.phot_rp_mean_mag, jy(2554.95, .7769), .63), ("J", 1.235, tm.j_m, 3.129e-9, .282),
         ("H", 1.662, tm.h_m, 1.133e-9, .175), ("Ks", 2.159, tm.ks_m, 4.283e-10, .112),
         ("W1", 3.353, wi.w1mpro, jy(309.54, 3.353), .065), ("W2", 4.603, wi.w2mpro, jy(171.79, 4.603), .052)]
lam = np.array([b[1] for b in bands]); Fl = np.array([b[3] * 10 ** (-.4 * (b[2] - A0 * b[4])) for b in bands])
planck = lambda l, T: 2 * h * c ** 2 / (l * 1e-6) ** 5 / (np.exp(h * c / (l * 1e-6 * kB * T)) - 1) * 1e-6
ll = np.linspace(0.09, lam[0], 4000); sc = Fl[0] / planck(lam[0], Teff)
Fblue = np.trapezoid(planck(ll, Teff) * sc, ll); Fmid = np.trapezoid(Fl, lam); Fred = Fl[-1] * lam[-1] / 3
Fbol = Fblue + Fmid + Fred
Lsed = {}
for lab, plx in [("biascorr", gs.parallax - bias), ("rawplx", gs.parallax)]:
    d = 1000 / plx * 3.0857e16
    Lsed[lab] = float(4 * np.pi * d ** 2 * Fbol / 3.828e26)
# Blue tail is a blackbody (no line blanketing), so it is an upper bound; a 30% smaller tail gives the low end.
L_lo = Lsed["biascorr"] * (1 - 0.3 * Fblue / Fbol); L_hi = Lsed["rawplx"]
R["luminosity"] = dict(Fbol_W_m2=float(Fbol), blue_tail_fraction=float(Fblue / Fbol), L_sed=Lsed, L_range=[float(L_lo), float(L_hi)],
                       Teff_used=Teff, A0_used=A0, gaia_lum_flame=float(apx.lum_flame), gaia_lum_flame_spec=float(aps.lum_flame_spec),
                       gaia_absmag_g_gspphot=float(apx.absmag_g_gspphot), gaia_distance_gspphot=float(apx.distance_gspphot))

from cosmic.sample.initialbinarytable import InitialBinaryTable
from cosmic.evolve import Evolve
from cosmic.utils import get_default_BSE_settings
BSE = get_default_BSE_settings()


def L_at_teff(m, Z, T0):
    ib = InitialBinaryTable.InitialBinaries(m1=[m], m2=[0.08], porb=[1e9], ecc=[0.0], tphysf=[13700.], kstar1=[1], kstar2=[0], metallicity=[Z])
    bcm = Evolve.evolve(initialbinarytable=ib, BSEDict=BSE, dtp=0.5)[1]
    sg = bcm[(bcm.kstar_1 >= 2) & (bcm.kstar_1 <= 3)]
    T, L = sg.teff_1.values, sg.lum_1.values
    i = np.where((T[:-1] >= T0) & (T[1:] < T0))[0]
    if not len(i): return np.nan
    i = i[0]; return L[i] + (T0 - T[i]) / (T[i + 1] - T[i]) * (L[i + 1] - L[i])


masses = np.round(np.arange(1.0, 2.001, 0.025), 3)
grid = {}
for mh in (-0.25, -0.15, -0.05):        # Z = 0.02 * 10^[M/H] (SSE is calibrated to Z_sun = 0.02)
    for T0 in (Teff - 100, Teff, Teff + 100):
        grid[(mh, T0)] = np.array([L_at_teff(m, 0.02 * 10 ** mh, T0) for m in masses])
R["sse_L_at_teff"] = {f"mh{mh:+.2f}_T{T0:.0f}": dict(zip(map(float, masses), map(float, Ls))) for (mh, T0), Ls in grid.items()}
M1_sse = []
for Ls in grid.values():
    for L in (L_lo, L_hi):
        ok = np.isfinite(Ls); M1_sse.append(float(np.interp(L, Ls[ok], masses[ok])))
R["primary_mass_sse"] = dict(min=min(M1_sse), max=max(M1_sse), all=M1_sse)

# ---------------------------------------------------------------- 4. main-sequence companion test
mam = np.array([(0.50, 8.82), (0.54, 8.44), (0.57, 8.16), (0.59, 8.03), (0.62, 7.74), (0.64, 7.57), (0.69, 7.02),
                (0.70, 6.83), (0.73, 6.53), (0.78, 6.20)])  # Mamajek 2022.04.16: M1V..K3V (Msun, M_G)
MG_ms = lambda m: np.interp(m, mam[:, 0], mam[:, 1], left=np.nan, right=np.nan)


def ms_test(M1, use_bias=True, keep_corr=True):
    a0, a1, M2, beta, MG1 = solve(X, M1, use_bias)
    fr = 10 ** (-.4 * (MG_ms(M2) - MG1)); bms = fr / (1 + fr)
    if not keep_corr: beta = rng.permutation(beta)
    ok = np.isfinite(bms); p = float(np.mean(beta[ok] >= bms[ok]))
    return dict(M2=pct(M2, (16, 50, 84)), ms_share=pct(bms[ok], (16, 50, 84)), beta=pct(beta, (16, 50, 84)),
                p=p, z=float(norm.isf(max(p, 1 / ok.sum()))), frac_M2_in_table=float(ok.mean()))


m1lo, m1hi = R["primary_mass_sse"]["min"], R["primary_mass_sse"]["max"]
cases = {"gaia_nss_m1": M1_gaia,
         "flame_rvs": rng.normal(aps.mass_flame_spec, (aps.mass_flame_spec_upper - aps.mass_flame_spec_lower) / 2, NMC),
         "flame_xp": rng.normal(apx.mass_flame, (apx.mass_flame_upper - apx.mass_flame_lower) / 2, NMC),
         "sse_this_work": rng.uniform(m1lo, m1hi, NMC)}
R["ms_test"] = {}
for lab, M1 in cases.items():
    for ub in (True, False):
        for kc in (True, False):
            R["ms_test"][f"{lab}|{'biascorr' if ub else 'rawplx'}|{'corr' if kc else 'nocorr'}"] = ms_test(M1, ub, kc)
# systematics: dwarf-table masses shifted by +-0.03 Msun, primary M_G by +-0.1 mag (dust, zero points)
mam0 = mam.copy(); sys_ = {}
for dm in (-0.03, 0.0, 0.03):
    for dMG in (-0.1, 0.0, 0.1):
        mam = mam0 + np.array([dm, 0.0])
        _solve = solve
        def solve(X, M1, use_bias=True, _s=_solve, _d=dMG):
            a0, a1, M2, beta, MG1 = _s(X, M1, use_bias); return a0, a1, M2, beta, MG1 + _d
        x = ms_test(cases["sse_this_work"]); x13 = ms_test(cases["gaia_nss_m1"])
        sys_[f"dm{dm:+.2f}_dMG{dMG:+.1f}"] = dict(z_sse=x["z"], z_gaia_m1=x13["z"], ms_share_sse=x["ms_share"][1])
        solve = _solve
mam = mam0
R["ms_test_systematics"] = sys_
R["ms_test_vs_m1"] = {f"{m:.2f}": ms_test(np.full(NMC, m))["z"] for m in np.arange(1.20, 1.81, 0.05)}

json.dump(R, open(OUT, "w"), indent=1, default=float)
print(json.dumps({k: R[k] for k in ["rv_free_fit", "light_share_biascorr", "luminosity", "primary_mass_sse"]}, indent=1, default=float))
for k, x in R["ms_test"].items(): print(f"{k:40s} M2 {x['M2'][1]:.3f} ms {x['ms_share'][1]:.4f} beta {x['beta'][1]:+.4f} z {x['z']:.2f}")
print(R["ms_test_vs_m1"])
for k, x in R["ms_test_systematics"].items(): print("sys", k, {kk: round(vv, 3) for kk, vv in x.items()})
