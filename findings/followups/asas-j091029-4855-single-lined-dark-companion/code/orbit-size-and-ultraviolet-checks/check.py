#!/usr/bin/env python3
"""Second, separate check of the main numbers with simpler methods. Run after audit.py, with the same DATA_DIR.

Usage: python3 check.py DATA_DIR   -> writes check_results.json here.  Needs numpy, scipy, pandas, astropy.
 a. Velocity amplitude by linear least squares at the TESS-confirmed period, with a robust (Huber) loss.
 b. Mass of the visible star from the period-density relation of a Roche-lobe-filling star,
    P[h] ~ 8.75 (R^3/M)^(1/2) in solar units (Eggleton 1983 lobe; e.g. Warner 1995), without solving with f(M).
 c. Main-sequence offsets with a polynomial ridge instead of a colour bin; SkyMapper offsets from the
    nearest 50 field stars in colour instead of a polynomial locus.
 d. White-dwarf limit with the Planck function averaged over a 320-380 nm top hat instead of one wavelength.
"""
import sys, os, json
import numpy as np, pandas as pd
from scipy.optimize import least_squares
from astropy.io.votable import parse

D = sys.argv[1] if len(sys.argv) > 1 else 'data'; HERE = os.path.dirname(os.path.abspath(__file__))
ID = 5326021891021427840; WIDE = 5326018901724190592; OUT = {}
rd = lambda f: parse(f).get_first_table().to_table().to_pandas()
rv = rd(f'{D}/{ID}_EPOCH_PARAMETERS_RVS_SINGLE.vot'); d = rv[rv.rv_validity_flag]
t = d.obs_time_rv.values + 2455197.5; y = d.radial_velocity.values
P = 0.3383382  # parent's photometric period (TESS + Gaia photometry)
A = np.column_stack([np.ones_like(t), np.cos(2*np.pi*t/P), np.sin(2*np.pi*t/P)])
s = least_squares(lambda c: y - A @ c, [0, 0, 0], loss='huber', f_scale=25)
c = s.x; K = np.hypot(c[1], c[2]); res = y - A @ c
rng = np.random.default_rng(5); Kb = []
for _ in range(2000):
    k = rng.integers(0, len(t), len(t)); cc = least_squares(lambda q: y[k] - A[k] @ q, c, loss='huber', f_scale=25).x; Kb.append(np.hypot(cc[1], cc[2]))
OUT['a_K1_kms'] = dict(K1=K, bootstrap_16_84=list(np.percentile(Kb, [16, 84])), gamma=c[0], robust_rms=1.4826*np.median(np.abs(res)),
                       mass_function=1.0361e-7*K**3*P)

g = pd.read_csv(f'{D}/pair.csv'); fld = pd.read_csv(f'{D}/field_cmd.csv')
x, m = fld.bp_rp.values, fld.mg.values; k = (m < 10)  # drop white dwarfs
for it in range(6):
    cf = np.polyfit(x[k], m[k], 3); r = m - np.polyval(cf, x); sd = 1.4826*np.median(np.abs(r[k])); k = (np.abs(r) < 3*sd) & (m < 10)
for sid, nm in ((ID, 'target'), (WIDE, 'wide_companion')):
    q = g[g.source_id == sid].iloc[0]; mg = q.phot_g_mean_mag + 5*np.log10(q.parallax/100)
    OUT[f'c_{nm}_offset_from_ridge_mag'] = mg - np.polyval(cf, q.bp_rp)
OUT['c_ridge_scatter_mag'] = sd

R = np.array([0.472, 0.517, 0.567])            # 2.5/50/97.5% radius from audit.py
for f in (1.0, 0.9):
    OUT[f'b_M1_fill_{f}'] = list(R**3 * (8.75 / (P*24))**2 / f**3)

sm = pd.read_csv(f'{D}/skymapper_field.csv'); sm['ug'] = sm.u_psf - sm.g_psf; sm['vg'] = sm.v_psf - sm.g_psf
tg = sm[sm.source_id == ID].iloc[0]
ff = sm[(sm.source_id != ID) & (sm.ruwe < 1.3) & (sm['flags'] < 4) & (sm.e_u_psf < 0.15)].dropna(subset=['bp_rp', 'ug', 'vg'])
nn = ff.iloc[np.argsort(np.abs(ff.bp_rp - tg.bp_rp))[:50]]
for col in ('ug', 'vg'):
    OUT[f'c_skymapper_{col}_offset_nn50'] = dict(offset=tg[col] - nn[col].median(), nn_scatter=1.4826*np.median(np.abs(nn[col]-nn[col].median())))

h, cl, kb, pcm, Rs = 6.626e-27, 2.998e10, 1.381e-16, 3.086e18, 6.957e10
dist = 1000/g[g.source_id == ID].parallax.iloc[0]*pcm; lam = np.linspace(320e-7, 380e-7, 61); nu = cl/lam
def mAB(T, Rwd):
    B = 2*h*nu**3/cl**2/(np.exp(h*nu/(kb*T))-1); return -2.5*np.log10(np.mean(np.pi*B*(Rwd*Rs/dist)**2)) - 48.6
lim = {}
for M, Rwd in ((0.6, 0.0125), (0.8, 0.0102), (1.0, 0.0080)):
    Ts = np.arange(4000, 60001, 100); fr = 10**(-0.4*(np.array([mAB(T, Rwd) for T in Ts]) - tg.u_psf))
    lim[f'{M}_msun'] = float(Ts[np.argmax(fr > 0.25)])
OUT['d_wd_teff_limit_K_at_25pct_of_u_light'] = lim
json.dump(OUT, open(os.path.join(HERE, 'check_results.json'), 'w'), indent=1, default=float)
print(json.dumps(OUT, indent=1, default=float))
