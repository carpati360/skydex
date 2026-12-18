#!/usr/bin/env python3
"""Independent checks of ASAS J091029-4855.5 (Gaia DR4 5326021891021427840).

Usage:  python3 audit.py DATA_DIR      (downloads public data into DATA_DIR, then writes results.json here)
Needs:  numpy, scipy, pandas, astropy, requests.  About 10 minutes, mostly downloads.

Steps
 1. Orbit from the 42 valid Gaia DR4 epoch velocities alone (period search, circular fit with extra scatter, bootstrap).
 2. Is the star metal-poor?  Co-moving M dwarf on the field main sequence, SkyMapper v-g and u-g against field stars,
    space velocity.
 3. Size and mass of the visible star: radius from luminosity and temperature; mass from a (nearly) Roche-lobe-filling
    star at this period (fill 0.90-1.00, the range of the parent's light-curve fits); companion mass from f(M).
 4. Ultraviolet limit on a white dwarf from SkyMapper u (blackbody approximation).
 5. Line broadening in the Gaia RVS epoch spectra (attempt): templates, slow stars, Gaia 'fast rotators', injections.
 6. Width of the lines near conjunction and near quadrature, with simulated two-star spectra.
"""
import sys, os, io, json, time
import numpy as np, pandas as pd, requests
from scipy.optimize import least_squares, minimize_scalar, brentq
from astropy.io.votable import parse
from astropy.coordinates import SkyCoord
import astropy.units as u

D = sys.argv[1] if len(sys.argv) > 1 else 'data'
os.makedirs(D, exist_ok=True)
HERE = os.path.dirname(os.path.abspath(__file__))
ID = 5326021891021427840; WIDE = 5326018901724190592
# slow-rotating dwarfs, Teff 5000-5250 K, Gaia DR4 vbroad 8-11 km/s, within 12 deg (query in README)
TEMPL = [5429703157462462592, 5305492119169838080, 5323611211792390400, 5621072052464182400, 5329136635683456896, 5526315006513829376]
MPT = [5366762812622460416, 5467976706247885696, 5564393503661640832]          # metal-poor dwarfs, Gaia [M/H] -0.75 to -1.28
CTRL = {5348350154694000000: 44.2, 5242190004920798592: 42.6, 5293469573671058944: 58.1,
        5318272670517874560: 73.4, 5439037736303013888: 52.2}                    # Gaia DR4 vbroad 42-73 km/s
OUT = {}

# ---------------------------------------------------------------- downloads
def dl(sid, t):
    f = f'{D}/{sid}_{t}.vot'
    if os.path.exists(f) and os.path.getsize(f) > 1000: return f
    pr = dict(ID=f'Gaia DR4 {sid}', RELEASE='Gaia DR4', RETRIEVAL_TYPE=t, DATA_STRUCTURE='DATAMODEL_GAIA', FORMAT='votable')
    for k in range(4):
        try:
            r = requests.get('https://gea.esac.esa.int/data-server/data', params=pr, timeout=180)
            if r.ok and len(r.content) > 1000: open(f, 'wb').write(r.content); return f
        except Exception as ex: print(ex)
        time.sleep(5)
    raise RuntimeError(f'download failed {sid} {t}')

def tap(q, name):
    f = f'{D}/{name}.csv'
    if os.path.exists(f): return pd.read_csv(f)
    base = 'https://gea.esac.esa.int/tap-server/tap/async'
    r = requests.post(base, data=dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', PHASE='RUN', QUERY=q), timeout=60, allow_redirects=False)
    loc = r.headers['Location']
    for _ in range(300):
        ph = requests.get(loc + '/phase', timeout=30).text.strip()
        if ph in ('COMPLETED', 'ERROR', 'ABORTED'): break
        time.sleep(3)
    if ph != 'COMPLETED': raise RuntimeError(f'query {name}: {ph}')
    txt = requests.get(loc + '/results/result', timeout=120).text
    open(f, 'w').write(txt); return pd.read_csv(io.StringIO(txt))

def rd(f): return parse(f).get_first_table().to_table().to_pandas()

# ---------------------------------------------------------------- 1. orbit
rv = rd(dl(ID, 'EPOCH_PARAMETERS_RVS_SINGLE'))
d = rv[rv.rv_validity_flag].copy(); d['bjd'] = d.obs_time_rv + 2455197.5
t, y, e = d.bjd.values, d.radial_velocity.values, d.radial_velocity_error.values
def circ(p, t): P, T, K, g = p; return g - K * np.sin(2 * np.pi * (t - T) / P)   # phase 0: visible star behind
p = least_squares(lambda q: (y - circ(q, t)) / e, [0.3383382, 2457849.40384523, 216, -25]).x
r = y - circ(p, t)
jit = minimize_scalar(lambda j: 0.5 * np.sum(r**2 / (e**2 + j**2) + np.log(e**2 + j**2)), bounds=(0, 100), method='bounded').x
s = least_squares(lambda q: (y - circ(q, t)) / np.sqrt(e**2 + jit**2), p); p = s.x
pe = np.sqrt(np.diag(np.linalg.inv(s.jac.T @ s.jac)))
w8 = 1 / (e**2 + jit**2); fr = np.linspace(0.2, 6, 200000); ch = []
for f in fr:
    A = np.column_stack([np.ones_like(t), np.cos(2*np.pi*f*t), np.sin(2*np.pi*f*t)])
    c, *_ = np.linalg.lstsq(A * np.sqrt(w8)[:, None], y * np.sqrt(w8), rcond=None); ch.append(np.sum(w8 * (y - A @ c)**2))
ch = np.array(ch); ib = np.argmin(ch); far = np.abs(fr - fr[ib]) > 0.02
rng = np.random.default_rng(11); Kb = []
for _ in range(2000):
    k = rng.integers(0, len(t), len(t))
    Kb.append(least_squares(lambda q: (y[k] - circ(q, t[k])) / np.sqrt(e[k]**2 + jit**2), p).x[2])
OUT['orbit'] = dict(n_rv=int(len(t)), period_d=p[0], period_err=pe[0], T0_bjd=p[1], K1_kms=p[2], K1_err=pe[2],
                    K1_bootstrap_16_84=list(np.percentile(np.abs(Kb), [16, 84])), gamma_kms=p[3], gamma_err=pe[3],
                    extra_scatter_kms=jit, median_formal_err_kms=float(np.median(e)),
                    best_rv_only_period_d=1 / fr[ib], next_alias_delta_chi2=float(ch[far].min() - ch[ib]),
                    mass_function=1.0361e-7 * p[2]**3 * p[0])
print('orbit', OUT['orbit'])

# ---------------------------------------------------------------- 2. metallicity
gs = tap(f"select source_id,ra,dec,parallax,pmra,pmdec,phot_g_mean_mag,bp_rp,radial_velocity,teff,logg,mh,ag from gaiadr4.gaia_source where source_id in ({ID},{WIDE})", 'pair')
fld = tap("select bp_rp, phot_g_mean_mag+5*log10(parallax/100) as mg from gaiadr4.gaia_source where parallax>10 and parallax_over_error>50 and ruwe<1.2 "
          "and bp_rp between 0.85 and 1.95 and 1=contains(point('ICRS',ra,dec),circle('ICRS',137.6,-48.9,25))", 'field_cmd')
met = {}
for sid, nm in ((ID, 'target'), (WIDE, 'wide_companion')):
    rr = gs[gs.source_id == sid].iloc[0]; mg = rr.phot_g_mean_mag + 5 * np.log10(rr.parallax / 100)
    ss = fld[np.abs(fld.bp_rp - rr.bp_rp) < 0.03]
    met[nm] = dict(bp_rp=rr.bp_rp, MG=mg, field_median_MG=ss.mg.median(), offset_mag=mg - ss.mg.median(), n_field=int(len(ss)),
                   gaia_mh=rr.mh, gaia_ag=rr.ag, gaia_teff=rr.teff)
rr = gs[gs.source_id == ID].iloc[0]
c = SkyCoord(ra=rr.ra*u.deg, dec=rr.dec*u.deg, distance=(1000/rr.parallax)*u.pc, pm_ra_cosdec=rr.pmra*u.mas/u.yr,
             pm_dec=rr.pmdec*u.mas/u.yr, radial_velocity=p[3]*u.km/u.s).galactic.velocity
UVW = np.array([c.d_x.value, c.d_y.value, c.d_z.value]) + np.array([11.1, 12.24, 7.25])
met['space_velocity_lsr_kms'] = float(np.linalg.norm(UVW)); met['UVW_lsr'] = list(UVW)
sm = tap("select g.source_id, g.bp_rp, g.ruwe, s.u_psf, s.e_u_psf, s.v_psf, s.e_v_psf, s.g_psf, s.u_ngood, s.flags "
         "from gaiadr3.gaia_source as g join external.skymapperdr2_master as s on s.gaia_dr2_id1 = g.source_id "
         "where 1=contains(point('ICRS',g.ra,g.dec),circle('ICRS',137.6,-48.9,15)) and g.parallax > 4 and g.bp_rp between 0.80 and 1.10 "
         "and g.phot_g_mean_mag < 14.5 and s.u_psf is not null and s.v_psf is not null", 'skymapper_field')
sm['ug'] = sm.u_psf - sm.g_psf; sm['vg'] = sm.v_psf - sm.g_psf
tg = sm[sm.source_id == ID].iloc[0]
ff = sm[(sm.source_id != ID) & (sm.ruwe < 1.3) & (sm['flags'] < 4) & (sm.u_ngood >= 1) & (sm.e_u_psf < 0.15)].dropna(subset=['bp_rp', 'ug', 'vg'])
for col in ('ug', 'vg'):
    x = ff.bp_rp.values; yy = ff[col].values; k = np.ones(len(x), bool)
    for it in range(6):
        A = np.polyfit(x[k], yy[k], 2); res = yy - np.polyval(A, x); mad = 1.4826 * np.median(np.abs(res[k] - np.median(res[k])))
        k = np.abs(res - np.median(res[k])) < 3.5 * mad
    met[f'skymapper_{col}'] = dict(target=tg[col], offset=tg[col] - np.polyval(A, tg.bp_rp), field_scatter=mad, n_field=int(k.sum()),
                                   target_err=float(np.hypot(tg.e_u_psf if col == 'ug' else tg.e_v_psf, 0.0629)))
OUT['metallicity'] = met; print('metallicity', met)

# ---------------------------------------------------------------- 3. size and mass
def BCG(T):  # Andrae et al. 2018, A&A 616, A8
    dd = T - 5772.; return sum(cc * dd**i for i, cc in enumerate([6.000e-02, 6.731e-05, -6.647e-08, 2.859e-11, -7.197e-15]))
def rL(q): return 0.49 * q**(2/3) / (0.6 * q**(2/3) + np.log(1 + q**(1/3)))   # Eggleton 1983, q = M1/M2
G, Ms, Rs = 6.674e-8, 1.989e33, 6.957e10
rng = np.random.default_rng(4); N = 20000
MGt = met['target']['MG']
Teff = rng.uniform(5000, 5350, N); AG = rng.uniform(0, 0.10, N)
L = 10**(-0.4 * (MGt + rng.normal(0, 0.03, N) - AG + BCG(Teff) - 4.74)); R = np.sqrt(L) / (Teff / 5772)**2
fill = rng.uniform(0.9, 1.0, N); Kd = rng.normal(p[2], pe[2], N); fM = 1.0361e-7 * Kd**3 * p[0]
inc = np.degrees(np.arccos(rng.uniform(0, np.cos(np.radians(65)), N)))
M1 = np.full(N, np.nan); M2 = np.full(N, np.nan)
for j in range(N):
    si = np.sin(np.radians(inc[j]))
    m2of = lambda m1: brentq(lambda m2: m2**3 * si**3 / (m1 + m2)**2 - fM[j], 0.01, 20)
    def g(m1):
        m2 = m2of(m1); a = (G * (m1 + m2) * Ms * (p[0] * 86400)**2 / (4 * np.pi**2))**(1/3) / Rs
        return fill[j] * rL(m1 / m2) * a - R[j]
    try: m1 = brentq(g, 0.01, 3); M1[j] = m1; M2[j] = m2of(m1)
    except ValueError: pass
pc = lambda v: list(np.nanpercentile(v, [2.5, 16, 50, 84, 97.5]))
np.save(f'{D}/mass_draws.npy', np.vstack([R, M1, M2, inc, fill]))   # used by figure.py
vexp = 2 * np.pi * R * Rs * np.sin(np.radians(inc)) / (p[0] * 86400) / 1e5
OUT['size_mass'] = dict(assumptions='Teff 5000-5350 K, A_G 0-0.10, fill 0.90-1.00, i 65-90 deg (isotropic), synchronous',
                        R1_rsun=pc(R), M1_msun=pc(M1), M2_msun=pc(M2), expected_vsini_kms=pc(vexp))
print('size/mass', OUT['size_mass'])

# ---------------------------------------------------------------- 4. ultraviolet limit on a white dwarf
h, cl, kb, pcm = 6.626e-27, 2.998e10, 1.381e-16, 3.086e18
dist = 1000 / rr.parallax * pcm; nu = cl / 349e-7
def mAB(T, Rwd):
    B = 2 * h * nu**3 / cl**2 / (np.exp(h * nu / (kb * T)) - 1); return -2.5 * np.log10(np.pi * B * (Rwd * Rs / dist)**2) - 48.6
sig = np.hypot(met['skymapper_ug']['target_err'], met['skymapper_ug']['field_scatter'])
uv = {}
for ns in (1, 2):
    frac = 1 - 10**(-0.4 * (ns * sig - max(met['skymapper_ug']['offset'], 0)))
    lim = {}
    for M, Rwd in ((0.6, 0.0125), (0.8, 0.0102), (1.0, 0.0080)):
        Ts = np.arange(4000, 60001, 100); fr_ = 10**(-0.4 * (np.array([mAB(T, Rwd) for T in Ts]) - tg.u_psf))
        lim[f'{M}_msun'] = float(Ts[np.argmax(fr_ > frac)])
    uv[f'{ns}sigma'] = dict(max_u_light_fraction=frac, max_wd_teff_K=lim)
OUT['uv_limit'] = uv; print('uv', uv)

# ---------------------------------------------------------------- 5. line broadening (attempt)
CK = 299792.458; lam = np.linspace(846, 870, 961); lnl = np.arange(np.log(846.5), np.log(869.5), 2.0 / CK); wl = np.exp(lnl)
def load(sid):
    S = rd(dl(sid, 'EPOCH_SPECTRUM_RVS')); Pq = rd(dl(sid, 'EPOCH_PARAMETERS_RVS_SINGLE'))
    m = S.merge(Pq[['transit_id', 'radial_velocity', 'rv_validity_flag']], on='transit_id'); out = []
    for _, q in m.iterrows():
        if q.is_contaminated or len(q.flux) != 961: continue
        f = np.ma.filled(q.flux, np.nan).astype(float); er = np.ma.filled(q.flux_error, np.nan).astype(float)
        ok = np.isfinite(f) & np.isfinite(er) & (er > 0)
        if ok.mean() < 0.9: continue
        out.append(dict(t=q.obs_time_rv + 2455197.5, f=np.interp(lnl, np.log(lam[ok]), f[ok]),
                        e=np.interp(lnl, np.log(lam[ok]), er[ok]) * np.sqrt(4.4), rv=q.radial_velocity, ok=bool(q.rv_validity_flag)))
    return out
shift = lambda yy, v: np.interp(lnl, lnl + v / CK, yy); unshift = lambda yy, v: np.interp(lnl, lnl - v / CK, yy)
def stack(ep):
    n = np.zeros_like(lnl); dd = np.zeros_like(lnl)
    for s_ in ep:
        if not s_['ok'] or not np.isfinite(s_['rv']): continue
        w = 1 / s_['e']**2; n += unshift(s_['f'] * w, s_['rv']); dd += unshift(w, s_['rv'])
    return n / dd
def rotk(vs, eps=0.6):
    if vs < 1: return np.array([1.0])
    n = int(np.ceil(vs / 2.0)); x = np.clip(np.arange(-n, n + 1) * 2.0 / vs, -1, 1)
    k = 2 * (1 - eps) * np.sqrt(1 - x**2) + np.pi * eps / 2 * (1 - x**2); return k / k.sum()
def broaden(tm, vs):
    k = rotk(vs); return np.convolve(np.pad(tm, len(k) // 2, mode='edge'), k, mode='valid')
xx = (lnl - lnl.mean()) / (lnl.max() - lnl.min()); EDGE = (wl > 847.2) & (wl < 868.8)
CaL = np.array([850.035, 854.444, 866.452]); noCa = np.all(np.abs(wl[:, None] - CaL[None, :]) > 1.2, axis=1)
def fit_epoch(s_, tm, vg0, msk, vr=90, st=2):
    best = (np.inf, None, None); w = msk / s_['e']**2
    for v in np.arange(vg0 - vr, vg0 + vr + 0.1, st):
        A = np.column_stack([np.ones_like(lnl), xx, shift(tm, v) - 1])
        cc, *_ = np.linalg.lstsq(A * np.sqrt(w)[:, None], s_['f'] * np.sqrt(w), rcond=None); chi = np.sum(w * (s_['f'] - A @ cc)**2)
        if chi < best[0]: best = (chi, v, cc[2])
    return best
def best_vs(ep, tm, vgs, grid, mask=None):
    msk = EDGE if mask is None else EDGE & mask; chs = []; deps = []
    for vs in grid:
        tb = broaden(tm, vs); rr_ = [fit_epoch(s_, tb, v, msk) for s_, v in zip(ep, vgs)]
        chs.append(sum(q[0] for q in rr_)); deps.append(np.median([q[2] for q in rr_]))
    chs = np.array(chs); i = int(np.argmin(chs)); j = slice(max(i - 2, 0), min(i + 3, len(grid)))
    cc = np.polyfit(grid[j], chs[j], 2)
    return float(-cc[1] / (2 * cc[0])), float(1 / np.sqrt(cc[0]) if cc[0] > 0 else np.nan), float(deps[i])
T = {sid: load(sid) for sid in TEMPL + MPT}; TS = {sid: stack(ep) for sid, ep in T.items()}
tgt = load(ID); vpred = [circ(p, np.array([s_['t']]))[0] for s_ in tgt]
br = {'target_solar_templates': {}, 'target_metal_poor_templates': {}, 'slow_stars': {}, 'gaia_fast_rotators': {}, 'injections': {}}
for sid in TEMPL + MPT:
    key = 'target_solar_templates' if sid in TEMPL else 'target_metal_poor_templates'
    br[key][str(sid)] = dict(all_lines=best_vs(tgt, TS[sid], vpred, np.arange(40, 181, 10)),
                             ca_masked=best_vs(tgt, TS[sid], vpred, np.arange(20, 181, 10), noCa))
for sid in TEMPL[1:4]:
    ep = [s_ for s_ in T[sid] if s_['ok'] and np.isfinite(s_['rv'])]; vg = [s_['rv'] for s_ in ep]
    br['slow_stars'][str(sid)] = dict(all_lines=best_vs(ep, TS[TEMPL[0]], vg, np.arange(0, 81, 10)),
                                      ca_masked=best_vs(ep, TS[TEMPL[0]], vg, np.arange(0, 81, 10), noCa))
for sid, vb in CTRL.items():
    ep = [s_ for s_ in load(sid) if s_['ok'] and np.isfinite(s_['rv'])]; vg = [s_['rv'] for s_ in ep]
    br['gaia_fast_rotators'][str(sid)] = dict(gaia_vbroad=vb, all_lines=best_vs(ep, TS[TEMPL[0]], vg, np.arange(10, 161, 10)),
                                              ca_masked=best_vs(ep, TS[TEMPL[0]], vg, np.arange(10, 161, 10), noCa))
rng = np.random.default_rng(42)
def fake(tm, vs, K2=0, lb=0, depth=0.74):
    tb = broaden(tm, vs); out = []
    for s_, v in zip(tgt, vpred):
        vb2 = p[3] - (v - p[3]) * K2 / p[2]
        m = 1 - depth * ((1 - lb) * (1 - shift(tb, v)) + lb * (1 - shift(tb, vb2)))
        out.append(dict(t=s_['t'], f=m + rng.normal(size=len(lnl)) * s_['e'] / np.sqrt(4.4), e=s_['e']))
    return out
for vin in (60, 90, 120):
    rr_ = []
    for a_, b_ in ((TEMPL[1], TEMPL[0]), (TEMPL[3], TEMPL[2]), (TEMPL[5], TEMPL[4])):
        F = fake(TS[a_], vin)
        rr_.append(dict(all_lines=best_vs(F, TS[b_], vpred, np.arange(max(vin - 40, 0), vin + 41, 10))[0],
                        ca_masked=best_vs(F, TS[b_], vpred, np.arange(max(vin - 50, 0), vin + 51, 10), noCa)[0]))
    br['injections'][str(vin)] = rr_
OUT['broadening'] = br; print('broadening', json.dumps(br)[:1500])

# ---------------------------------------------------------------- 6. conjunction vs quadrature
ph = np.array([((s_['t'] - p[1]) / p[0]) % 1 for s_ in tgt]); sq = np.abs(np.sin(2 * np.pi * ph))
def split(ep):
    o = []
    for sel in (sq < 0.6, sq > 0.8):
        e_ = [s_ for s_, k in zip(ep, sel) if k]; vg = [v for v, k in zip(vpred, sel) if k]
        o.append(best_vs(e_, TS[TEMPL[1]], vg, np.arange(60, 241, 15))[0])
    return o
pq = {'real': split(tgt), 'n_conj': int((sq < 0.6).sum()), 'n_quad': int((sq > 0.8).sum())}
for K2, lb in ((0, 0), (100, 0.15), (100, 0.3), (80, 0.45), (150, 0.3)):
    pq[f'sim_K2_{K2}_light_{lb}'] = split(fake(TS[TEMPL[2]], 110, K2, lb))
OUT['phase_split'] = pq; print('phase split', pq)

json.dump(OUT, open(os.path.join(HERE, 'results.json'), 'w'), indent=1, default=float)
print('wrote results.json')
