#!/usr/bin/env python3
"""TIC 299941037: test for a third star with 2018-2025 TESS eclipse times and Gaia DR4 epoch astrometry.
  python3 audit.py            target: eclipse times, curvature tests, Gaia checks, figure
  python3 audit.py --control  same clock test on three hot Jupiters in the same TESS field
Needs numpy scipy astropy requests matplotlib pillow. Files go to the current directory."""
import csv, io, json, os, sys, warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np, requests
from astropy.io import fits
from scipy.optimize import least_squares
warnings.filterwarnings("ignore")
P, T0 = 2.63666764, 2334.966938           # parent's published ephemeris (BTJD)
GID, RA, DE = 5280952256562534656, 106.364804, -67.155548
CTL = {"WASP-62 b": ("149603524", 4.4119374, 1326.07905), "WASP-100 b": ("38846515", 2.8493823, 1329.59444), "WASP-126 b": ("25155310", 3.2887869, 1327.52066)}

def fetch(tic):
    """all QLP and TESS-SPOC full-frame-image light curves of one star"""
    os.makedirs("lc", exist_ok=True)
    rq = {"service":"Mast.Caom.Filtered","format":"json","pagesize":2000,"page":1,"params":{"columns":"obs_id,provenance_name,sequence_number,dataURL",
          "filters":[{"paramName":"target_name","values":[tic]},{"paramName":"dataproduct_type","values":["timeseries"]}]}}
    d = requests.post("https://mast.stsci.edu/api/v0/invoke", data={"request":json.dumps(rq)}, timeout=180).json()["data"]
    J = [(f"lc/{tic}_{x['provenance_name']}_{x['sequence_number']:03d}.fits", x["dataURL"]) for x in d if x["provenance_name"] in ("QLP","TESS-SPOC") and "dvt" not in x["dataURL"]]
    def g(j):
        if not os.path.exists(j[0]):
            c = requests.get("https://mast.stsci.edu/api/v0.1/Download/file", params={"uri":j[1]}, timeout=300).content
            if c[:6] == b"SIMPLE": open(j[0], "wb").write(c)
            else: print("not downloaded:", j[0])
    with ThreadPoolExecutor(4) as ex: list(ex.map(g, J))
    return sorted(j[0] for j in J if os.path.exists(j[0]))

def load(fn):
    d = fits.open(fn)[1].data; spoc = "TESS-SPOC" in fn
    t = np.asarray(d["TIME"], float)-(0 if spoc else 2/86400)      # QLP stamps run a constant 2.0 s later than TESS-SPOC in every epoch
    x = np.asarray(d["PDCSAP_FLUX"] if spoc else d["SAP_FLUX"], float); k = np.isfinite(t)&np.isfinite(x)&(d["QUALITY"] == 0)
    return ("TESS-SPOC" if spoc else "QLP"), int(fn[-8:-5]), t[k], x[k]/np.median(x[k])

def events(t, x, p, t0, off, half, wing):
    n = np.round((t-t0)/p-off); dt = t-t0-(n+off)*p; ex = np.median(np.diff(t)); out = []
    for e in np.unique(n):
        k = (n == e)&(abs(dt) < half)
        if (dt[k] < -wing).sum() < 3 or (dt[k] > wing).sum() < 3 or (abs(dt[k]) < wing).sum() < max(2, .8*2*wing/ex): continue
        out.append((e+off, dt[k], x[k]))
    return out, ex
def shape(dt, w, g): return 1-(1-np.exp(1-np.cosh(np.clip(dt/w, -30, 30))))**g
def resid(q, ev, ex, w, g):
    o = np.linspace(-.5,.5,5)*ex*.8 if ex > .001 else [0.]; r = []
    for _, dt, x in ev:
        m = 1-q[1]*np.mean([shape(dt+z-q[0], w, g) for z in o], 0); B = np.vstack([m, m*dt/.1, m*(dt/.1)**2]).T; k = abs(x-np.median(x)) < .2
        r.append(x-B@np.linalg.lstsq(B[k], x[k], rcond=None)[0])
    return np.concatenate(r)/.003
KW = dict(loss="soft_l1", f_scale=2, diff_step=1e-4)
def offsets(files, p, t0, offs, half, wing, start, tmpl):
    """one eclipse shape from the 200 s sectors, then one time offset per sector, pipeline and eclipse type; jackknife errors"""
    L = [load(f) for f in files]; R = []
    for off in offs:
        ev = [(pn, s)+events(t, x, p, t0, off, half, wing) for pn, s, t, x in L]
        W = [least_squares(lambda q: resid(q[:2], e, ex, q[2], q[3]), [0]+start, bounds=([-.02,.001,.004,.3],[.02,.3,.2,30]), x_scale=[1e-4,.01,.002,.2], **KW).x[1:] for pn, s, e, ex in ev if pn == "TESS-SPOC" and s in tmpl and len(e) > 1]
        d, w, g = np.median(W, 0)
        for pn, s, e, ex in ev:
            if len(e) < 2: continue
            f = lambda E: least_squares(resid, [0, d], args=(E, ex, w, g), x_scale=[1e-4,.01], **KW).x
            a = f(e); J = np.array([f(e[:i]+e[i+1:])[0] for i in range(len(e))]); n = len(e)
            R.append(dict(pipe=pn, sec=s, off=off, E=float(np.mean([z[0] for z in e])), oc=a[0]*86400, err=float(np.sqrt((n-1)/n*((J-J.mean())**2).sum())*86400), depth=a[1], n=n))
    return R
def poly(x, y, e, d):
    A = np.vander(x, d+1, increasing=True); N = A/e[:,None]; C = np.linalg.inv(N.T@N); c = C@(N.T@(y/e)); r = y-A@c; chi = ((r/e)**2).sum()
    return c, np.sqrt(np.diag(C)*max(1, chi/(len(y)-d-1))), chi, r

def tap(q):
    r = requests.post("https://gea.esac.esa.int/tap-server/tap/sync", data={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"csv","QUERY":q}, timeout=300); r.raise_for_status(); return list(csv.DictReader(io.StringIO(r.text)))
def gaia():
    from astropy.io.votable import parse
    for rel in ("gaiadr3","gaiadr4"):
        g = tap(f"SELECT phot_g_mean_mag, bp_rp, parallax, pmra, pmdec, ruwe, ipd_gof_harmonic_amplitude, ipd_frac_high_gof FROM {rel}.gaia_source WHERE source_id={GID}" if rel == "gaiadr4" else
                f"SELECT phot_g_mean_mag, bp_rp, parallax, pmra, pmdec, ruwe, ipd_gof_harmonic_amplitude FROM {rel}.gaia_source WHERE source_id={GID}")[0]; print(rel, {a: b[:8] for a, b in g.items()})
        if rel == "gaiadr3": G = {a: float(b) for a, b in g.items()}
    c = G["bp_rp"]; mg = G["phot_g_mean_mag"]+5*np.log10(G["parallax"]/100)
    N = tap(f"SELECT phot_g_mean_mag+5*log10(parallax/100) AS mg FROM gaiadr3.gaia_source WHERE parallax>20 AND parallax_over_error>50 AND ruwe<1.2 AND bp_rp BETWEEN {c-.04} AND {c+.04} AND phot_bp_rp_excess_factor<2")
    m = np.array([float(r["mg"]) for r in N]); m = m[(m > 7.5)&(m < 12.5)]; lo, md, hi = np.percentile(m, [16,50,84]); d = md-mg
    print(f"M_G={mg:.2f}; {len(m)} red dwarfs within 50 pc of the same colour: median {md:.2f} (16-84% {lo:.2f}-{hi:.2f}); brighter by {d:.2f} mag = {10**(.4*d):.2f}x; share of them this bright: {(m <= mg).mean():.4f}")
    b = requests.get("https://gea.esac.esa.int/data-server/data", params={"ID":f"Gaia DR4 {GID}","RELEASE":"Gaia DR4","RETRIEVAL_TYPE":"EPOCH_ASTROMETRY","DATA_STRUCTURE":"DATAMODEL_GAIA","FORMAT":"votable"}, timeout=300).content
    fl = lambda v: np.ma.filled(np.ma.asarray(v, float), np.nan); Z = []
    for r in parse(io.BytesIO(b)).get_first_table().to_table():
        x, e = fl(r["centroid_pos_al"]), fl(r["centroid_pos_error_al"]); k = np.array(r["used_by_agis_al"], bool)&np.isfinite(x)&np.isfinite(e); k[0] = False
        if k.sum() < 4: continue
        md_ = np.median(x[k]); Z.append((fl(r["obs_time_tcb"])[k].mean()/86400e9+float(r["obs_time_bary_corr"])/86400e9-1802.5, md_, max(1.4826*np.median(abs(x[k]-md_)), .05)/np.sqrt(k.sum())*1.25, np.radians(fl(r["scan_pos_angle"])[k].mean()), float(r["parallax_factor_al"])))
    t, x, s, psi, pf = np.array(Z).T; y = (t-936.875)/365.25; S, C = np.sin(psi), np.cos(psi); A = np.vstack([S,C,S*y,C*y,pf]).T; pa = np.degrees(psi)%180; ew = (pa > 35)&(pa < 145)
    u = ~ew|(t < 600); w = 1/np.hypot(s, .1); c5 = np.linalg.lstsq((A*w[:,None])[u], (x*w)[u], rcond=None)[0]; r = x-A@c5; out = {}
    for nm, k in (("north-south scans, before BTJD 900", ~ew&(t < 900)), ("north-south, after", ~ew&(t >= 900)), ("east-west, before", ew&(t < 900)), ("east-west, after", ew&(t >= 900))):
        out[nm] = [int(k.sum()), float(np.sqrt((r[k]**2).mean())), float(abs(r[k]).max())]; print(f"  {nm}: {k.sum()} transits, rms {out[nm][1]:.2f} mas, max {out[nm][2]:.1f} mas")
    return t, r, ew, out

def main():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    R = offsets(fetch("299941037"), P, T0, (0,.5), .13, .035, [.085,.012,1.], (61,62,64,65,66,67)); rows = []
    for s in sorted({r["sec"] for r in R}):
        a, b = [[r for r in R if r["sec"] == s and r["off"] == o] for o in (0,.5)]
        if a and b:
            m = lambda q, k: float(np.mean([z[k] for z in q])); rows.append((s, (m(a,"E")+m(b,"E"))/2, (m(a,"oc")+m(b,"oc"))/2, np.hypot(m(a,"err"),m(b,"err"))/2, m(b,"oc")-m(a,"oc"), np.hypot(m(a,"err"),m(b,"err"))))
    rows = np.array(rows); t = T0+P*rows[:,1]; y = rows[:,2]; e = np.hypot(rows[:,3], 4); x = (t-2700)/1000; res = {"sectors": len(rows)}
    for d in (1,2,3):
        c, s, chi, r = poly(x, y, e, d); res[f"poly{d}"] = dict(coef_s=c.tolist(), err_s=s.tolist(), chi2=chi, dof=len(y)-d-1); print(f"degree {d}: chi2 {chi:.1f} / {len(y)-d-1}, rms {r.std():.1f} s, coef {np.round(c,1)} +- {np.round(s,1)}")
        if d == 2: q, sq, c2 = c[2], s[2], c
        if d == 3: c3 = c
    frac = 2*q/(1000*86400)**2; yr = 365.25*86400; res["dP_ms_per_yr"] = [frac*P*86400*yr*1000, abs(frac*sq/q)*P*86400*yr*1000]; res["los_accel_m_s2"] = frac*2.998e8; print("period change (ms/yr)", res["dP_ms_per_yr"], "line-of-sight acceleration", res["los_accel_m_s2"])
    for m3 in (.2,.37): print(f"  a companion of {m3} Msun can cause this only within {np.sqrt(m3*5.93e-3/abs(frac*2.998e8)):.0f} au")
    for nm, f in (("primary only", lambda r: r["off"] == 0), ("secondary only", lambda r: r["off"] == .5), ("QLP only", lambda r: r["pipe"] == "QLP"), ("TESS-SPOC only", lambda r: r["pipe"] != "QLP"), ("without 30-min data", lambda r: r["sec"] > 13)):
        Q = [r for r in R if f(r)]; a = [np.array(v) for v in zip(*[((T0+P*r["E"]-2700)/1000, r["oc"], np.hypot(r["err"],6)) for r in Q])]; l, c = poly(*a, 1), poly(*a, 2); res[nm] = [len(Q), l[2], c[2], c[0][2], c[1][2]]; print(f"  {nm}: n={len(Q)} chi2 line {l[2]:.0f} -> curve {c[2]:.0f}, quadratic {c[0][2]:+.1f} +- {c[1][2]:.1f}")
    res["circular_orbit_chi2"] = {}
    for p3 in (2000,2500,3000,4000,6000,10000):
        A = np.vstack([np.ones_like(t), x, np.sin(2*np.pi*t/p3), np.cos(2*np.pi*t/p3)]).T/e[:,None]; k = np.linalg.lstsq(A, y/e, rcond=None)[0]; res["circular_orbit_chi2"][p3] = [float(((y/e-A@k)**2).sum()), float(np.hypot(k[2],k[3]))]
    print("circular outer orbit, period: [chi2, amplitude s]", {a: np.round(b,0).tolist() for a, b in res["circular_orbit_chi2"].items()})
    w = 1/rows[:,5]**2; so = (rows[:,4]*w).sum()/w.sum(); res["secondary_minus_half_s"] = [so, rows[:,4].std()/np.sqrt(len(rows))]
    k = [r for r in R if 27 <= r["sec"] <= 39]; pk = np.mean([r["oc"] for r in k if r["off"] == 0]); res["parent_T0_error_s"] = float(np.mean([r["oc"] for r in R if r["off"] == 0 and r["sec"] in (37,38)])); print("secondary minus phase 0.5 (s)", res["secondary_minus_half_s"], "; primary minimum near the parent's T0 is later by (s)", res["parent_T0_error_s"])
    gt, gr, ew, res["gaia_residuals"] = gaia()
    with open("eclipse_offsets.csv","w",newline="") as f: v = csv.writer(f); v.writerow("sector pipeline eclipse mean_cycle btjd offset_s err_s depth n_eclipses".split()); [v.writerow([r["sec"], r["pipe"], "secondary" if r["off"] else "primary", f"{r['E']:.1f}", f"{T0+P*r['E']:.1f}", f"{r['oc']:.1f}", f"{r['err']:.1f}", f"{r['depth']:.4f}", r["n"]]) for r in sorted(R, key=lambda r: (r["sec"], r["pipe"], r["off"]))]
    json.dump(res, open("results.json","w"), indent=1, default=float)
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 4.6)); g = np.linspace(t.min()-60, t.max()+60, 300); L, _, _, _ = poly(x, y, e, 1); z = (g-2700)/1000
    for o, col, lab in ((0,"#b91c1c","primary"),(.5,"#1d4ed8","secondary")):
        a = [(T0+P*np.mean([r["E"] for r in R if r["sec"] == s and r["off"] == o]), np.mean([r["oc"] for r in R if r["sec"] == s and r["off"] == o]), np.mean([r["err"] for r in R if r["sec"] == s and r["off"] == o])) for s in rows[:,0] if any(r["sec"] == s and r["off"] == o for r in R)]; a = np.array(a).T
        ax[0].errorbar(a[0], a[1]-np.polyval(L[::-1], (a[0]-2700)/1000), a[2], fmt="o", ms=4, lw=1, c=col, label=lab+" eclipses")
    ax[0].plot(g, np.polyval(c3[::-1], z)-np.polyval(L[::-1], z), c="0.35", label="smooth curve (cubic)"); ax[0].axhline(0, c="0.75", lw=.8, zorder=0); ax[0].set_xlabel("BTJD (2018 to 2025)"); ax[0].set_ylabel("eclipse time minus constant period (s)"); ax[0].legend(fontsize=8); ax[0].set_title("TESS: the eclipses do not keep a constant period", fontsize=10)
    ax[1].plot(gt[~ew], gr[~ew], "o", ms=5, c="#0f766e", label="scans within 35 deg of north-south"); ax[1].plot(gt[ew], gr[ew], "s", ms=5, mfc="none", c="#c2410c", label="scans nearer east-west"); ax[1].axhline(0, c="0.75", lw=.8, zorder=0); ax[1].set_xlabel("BTJD (2014 to 2019)"); ax[1].set_ylabel("position residual along scan (mas)"); ax[1].legend(fontsize=8, loc="lower left"); ax[1].set_title("Gaia DR4: single-star model fails along one axis", fontsize=10)
    plt.tight_layout(); plt.savefig("figure.png", dpi=110); from PIL import Image; Image.open("figure.png").convert("RGB").save("figure.webp", quality=84)

def control():
    for n, (tic, p, t0) in CTL.items():
        R = [r for r in offsets(fetch(tic), p, t0, (0,), .16, .08, [.01,.05,2.], (61,62,64)) if abs(r["oc"]) < 350]; E = np.array([r["E"] for r in R]); y = np.array([r["oc"] for r in R]); e = np.hypot([r["err"] for r in R], 4); s = np.array([r["sec"] for r in R]); x = (E-E.mean())*p/1000; _, _, l, z = poly(x, y, e, 1); c, sc, q, _ = poly(x, y, e, 2)
        print(f"{n}: chi2 line {l:.0f} -> curve {q:.0f} (n={len(R)}), quadratic {c[2]:+.1f} +- {sc[2]:.1f} s;", "  ".join(f"S{a}-{b} {np.average(z[k], weights=1/e[k]**2):+.1f}+-{z[k].std()/np.sqrt(k.sum()):.1f}" for a, b in ((1,13),(27,39),(61,69),(87,98)) for k in [(s >= a)&(s <= b)] if k.any()), flush=True)
if __name__ == "__main__": control() if "--control" in sys.argv else main()
