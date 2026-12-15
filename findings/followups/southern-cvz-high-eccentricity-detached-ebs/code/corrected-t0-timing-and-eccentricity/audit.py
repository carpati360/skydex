#!/usr/bin/env python3
"""Independent audit of southern-cvz-high-eccentricity-detached-ebs (TIC 369711521, TIC 349268681).
Downloads public TESS light curves (QLP, TGLC) from MAST, times every eclipse, fits separate primary and
secondary ephemerides, solves the exact eclipse-spacing geometry and fits a two-sphere eclipse model.
Needs: numpy scipy astropy requests matplotlib. Writes eclipse_times.csv, results.json, figure.webp to the current directory."""
import csv, json, os, re, warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np, requests
from astropy.io import fits
from scipy.optimize import brentq, least_squares
warnings.filterwarnings("ignore")
MAST = "https://mast.stsci.edu/api/v0"
# start values for the eclipse search; parent = values published in the parent's targets_summary.csv
T = {"369711521": dict(T0=1599.60, P=30.35024, ph=.2047, parent=(1338.15, 30.35024, .2047), src=[("QLP", s) for s in (11,12,13,27,38,65,66,67,93,94)],
                       lcsec=(27,38,65,66,93), e0=(-.45,.35)),
     "349268681": dict(T0=1327.60354, P=18.28556, ph=.7738, parent=(1327.60354, 18.28556, .7738), src=[("TGLC", s) for s in (1,3,4,5,6,7,8,9,10,11)]+[("QLP",13),("QLP",32)],
                       lcsec=(1,4,6,8,9,11), e0=(.42,.34))}

def download():
    os.makedirs("lc", exist_ok=True); jobs = []
    for tic in T:
        rq = {"service":"Mast.Caom.Filtered","format":"json","pagesize":2000,"page":1,"params":{"columns":"provenance_name,sequence_number,dataURL",
              "filters":[{"paramName":"target_name","values":[tic]},{"paramName":"dataproduct_type","values":["timeseries"]}]}}
        for x in requests.post(MAST+"/invoke", data={"request":json.dumps(rq)}, timeout=180).json()["data"]:
            if (x["provenance_name"], x["sequence_number"]) in T[tic]["src"]: jobs.append((tic, x["provenance_name"], x["sequence_number"], x["dataURL"]))
    def get(j):
        fn = "lc/%s_%s_%03d.fits" % j[:3]
        if not os.path.exists(fn):
            c = requests.get("https://mast.stsci.edu/api/v0.1/Download/file", params={"uri":j[3]}, timeout=300).content
            assert c[:6] == b"SIMPLE", fn
            open(fn, "wb").write(c)
    with ThreadPoolExecutor(4) as ex: list(ex.map(get, jobs))
    print("light curves:", len(jobs))

def load(tic, pipe, sec):
    d = fits.open(f"lc/{tic}_{pipe}_{sec:03d}.fits")[1].data
    if pipe == "QLP": t, x, q = d["TIME"], d["SAP_FLUX"], d["QUALITY"]
    else: t, x, q = d["time"], d["aperture_flux"], d["TESS_flags"].astype(int) | d["TGLC_flags"].astype(int)
    t, x, q = [np.asarray(a, float) for a in (t, x, q)]; k = np.isfinite(t) & np.isfinite(x)
    return t[k], x[k]/np.median(x[k]), q[k]

# ---- symmetric eclipse profile on a quadratic baseline, smeared over the exposure
def prof(t, t0, d, w, g, ex):
    s = sum(1-(1-np.exp(1-np.cosh(np.clip((t+o-t0)/w, -30, 30))))**g for o in np.linspace(-.5,.5,7)*ex*6/7)
    return 1-d*s/7
def fit(t, x, tp, w0):
    k = abs(t-tp) < .9; t, x = t[k], x[k]
    if len(t) < 12: return None
    ex = np.median(np.diff(t)); best = None
    f = lambda p: (p[4]+p[5]*(t-tp)+p[6]*(t-tp)**2)*prof(t, tp+p[0], p[1], p[2], p[3], ex)-x
    for w in (w0*.5, w0, w0*2):
        for dt in (-.08, 0, .08):
            r = least_squares(f, [dt,.35,w,1.,np.percentile(x,80),0,0], bounds=([-.5,0,.01,.3,.2,-1,-1],[.5,.95,.6,8,3,1,1]), loss="soft_l1", f_scale=.01)
            if best is None or r.cost < best.cost: best = r
    r, p = best, best.x; s = max(1.4826*np.median(abs(r.fun)), 1e-4); C = np.linalg.pinv(r.jac.T@r.jac)*s*s
    g = np.linspace(0,.8,4000); half = 2*g[np.argmax(1-prof(g,0,1,p[2],p[3],1e-6) < .5)]
    n = lambda a, b: int(((t > tp+p[0]+a*.75*half) & (t < tp+p[0]+b*.75*half)).sum())
    return dict(t=tp+p[0], et=C[0,0]**.5, d=p[1], fw=half*24, rms=s, n=(n(-1,0), n(0,1)), ex=ex, T=t, X=x, p=p)

def eclipses(tic):
    c = T[tic]; out = []
    for pipe, sec in c["src"]:
        t, x, q = load(tic, pipe, sec); g = q == 0
        for typ, tt, h, w0 in (("P", c["T0"], .1, .04), ("S", c["T0"]+c["ph"]*c["P"], .2, .09)):
            for E in range(int((t[0]-tt)/c["P"])-1, int((t[-1]-tt)/c["P"])+2):
                tp = tt+E*c["P"]
                if tp < t[0]-.2 or tp > t[-1]+.2: continue
                near = abs(t-tp) < h; fl = near.sum() > 0 and g[near].mean() < .75   # eclipse sits in quality-flagged data
                r = fit(t if fl else t[g], x if fl else x[g], tp, w0)
                if r is None: continue
                a, b = r["n"]; ok = min(a, b) >= 3 and min(a, b) > .6*max(a, b) and r["et"]*1440 < 5
                use = "clean" if ok and not fl else "flagged" if ok else "partial"
                out.append(dict(r, tic=tic, pipe=pipe, sec=sec, typ=typ, E=E, use=use))
    return out

def linear(R):
    E = np.array([r["E"] for r in R], float); t = np.array([r["t"] for r in R]); e = np.hypot([r["et"] for r in R], .15/1440)
    A = np.vstack([np.ones_like(E), E]).T; N = A/e[:,None]; C = np.linalg.inv(N.T@N); b = C@(N.T@(t/e)); o = t-A@b
    chi = (o**2/e**2).sum()/(len(R)-2); C *= max(1, chi); return b, np.sqrt(np.diag(C)), o*1440, chi

def exact_spacing(ph):
    """exact (i = 90 deg) relation psi - sin(psi) = 2 pi phase; e cos w = sqrt(1-e^2) tan((psi-pi)/2)"""
    psi = brentq(lambda y: y-np.sin(y)-2*np.pi*ph, 0, 2*np.pi); X = np.tan((psi-np.pi)/2)
    return X, abs(X)/np.sqrt(1+X*X)      # e cos w / sqrt(1-e^2), and the minimum e (reached at sin w = 0)

# ---- two limb-darkened spheres on a Kepler orbit
gx, gw = np.polynomial.legendre.leggauss(24); TH = (gx+1)/2*np.pi; WT = gw/2*np.pi
def occ(z, p, u1, u2):
    """Share of a unit limb-darkened disc hidden by a disc of radius p at separation z. Rings fully covered are
    integrated analytically, partly covered rings (|p-z| < r < min(1, p+z)) by quadrature."""
    out = np.zeros_like(z); k = z < 1+p
    if k.any():
        z = np.maximum(z[k], 1e-9); lo = np.minimum(abs(p-z), 1); hi = np.minimum(1, p+z); h = (hi-lo)/2
        r = np.maximum(((lo+hi)/2)[:,None]-h[:,None]*np.cos(TH), 1e-12); zz = z[:,None]; m = np.sqrt(np.maximum(1-r*r, 0))
        a = np.arccos(np.clip((r*r+zz*zz-p*p)/(2*r*zz), -1, 1)); ring = ((1-u1*(1-m)-u2*(1-m)**2)*2*r*a*np.sin(TH)*WT).sum(1)*h
        m0 = np.where(p > z, np.sqrt(np.maximum(1-lo*lo, 0)), 1.)
        full = np.pi*((1-u1-u2)*(1-m0**2)+(u1+2*u2)*2/3*(1-m0**3)-u2/2*(1-m0**4))
        out[k] = (ring+full)/(np.pi*(1-u1/3-u2/6))
    return out
def blocked(ph, ec, es, rs, k, b, J, u):
    e, w = np.hypot(ec,es), np.arctan2(es,ec); q = np.sqrt((1-e)/(1+e)); E0 = 2*np.arctan(q*np.tan((np.pi/2-w)/2))
    M = 2*np.pi*ph+E0-e*np.sin(E0); M = (M+np.pi)%(2*np.pi)-np.pi; E = M+e*np.sin(M)
    for _ in range(30): E = E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    f = 2*np.arctan2(np.sin(E/2), q*np.cos(E/2)); s = np.sin(f+w)
    z = (1-e*e)/(1+e*np.cos(f))*np.sqrt(np.maximum(1-(1-(b*rs)**2)*s*s, 0)); r1 = rs/(1+k); r2 = rs-r1; L2 = J*k*k; o = np.zeros_like(ph)
    a = s > 0; o[a] = occ(z[a]/r1, r2/r1, *u)/(1+L2); a = ~a; o[a] = occ(z[a]/r2, r1/r2, *u)*L2/(1+L2); return o
def segs(R, T0, P):
    S = []
    for r in R:
        tp = r["t"]-r["p"][0]; k = abs(r["T"]-r["t"]) < (.35 if r["typ"] == "P" else .55); t = r["T"][k]
        X = r["X"][k]/np.polyval(r["p"][[6,5,4]], t-tp); n = 1 if r["ex"] < .004 else 7; off = (np.arange(n)-(n-1)/2)/n*r["ex"]/P
        S.append((((t-T0)/P)[:,None]+off, X, r["rms"], r["sec"]))
    return S
def residuals(p, S, u, secs):
    m = blocked(np.concatenate([s[0].ravel() for s in S])-p[6], *p[:6], u); i = 0; out = []
    A = dict(zip(secs, p[7:]))
    for ph, X, s, sec in S:
        o = m[i:i+ph.size].reshape(ph.shape).mean(1); i += ph.size; out.append((X-1+A[sec]*o)/s)
    return np.concatenate(out+[(p[7:]-1)/.05])            # 5 per cent prior on each sector's depth scale (third light, pipeline dilution)
def solve(S, u, x0, secs, starts=((.9,.15),(1.1,.15),(1.,.35))):
    best = None
    for k, b in starts:
        r = least_squares(residuals, [*x0, .055, k, b, .9, 0]+[1.]*len(secs), args=(S,u,secs), bounds=([-.9,-.9,.005,.5,0,.05,-.003]+[.7]*len(secs), [.9,.9,.3,2,1.5,3,.003]+[1.3]*len(secs)),
                          x_scale=[.01,.01,.002,.05,.05,.05,1e-4]+[.02]*len(secs), loss="soft_l1", f_scale=3, max_nfev=60)
        if best is None or r.cost < best.cost: best = r
    return best

def main():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    download(); rows = []; res = {}; rng = np.random.default_rng(1); fig, ax = plt.subplots(2, 3, figsize=(13, 6.4))
    for j, tic in enumerate(T):
        c = T[tic]; R = eclipses(tic); good = [r for r in R if r["use"] == "clean"]; print("\n== TIC", tic); L = {}
        for typ in "PS":
            g = [r for r in good if r["typ"] == typ]; b, s, o, chi = linear(g); L[typ] = (b, s)
            print(f"{typ}: N={len(g)} T0={b[0]:.5f}+-{s[0]:.5f} P={b[1]:.6f}+-{s[1]:.6f} rms={o.std():.2f} min chi2r={chi:.2f}")
            ax[j,2].errorbar([r["E"] for r in g], o, [r["et"]*1440 for r in g], fmt="o", ms=4, c="#b91c1c" if typ=="P" else "#1d4ed8", label={"P":"primary","S":"secondary"}[typ])
            for r in R:
                if r["typ"] == typ: rows.append([tic, r["pipe"], r["sec"], typ, r["E"], f"{r['t']:.5f}", f"{r['et']*1440:.2f}", f"{(r['t']-b[0]-b[1]*r['E'])*1440:.2f}", f"{r['d']:.3f}", f"{r['fw']:.2f}", r["use"]])
        (bp, sp), (bs, ss) = L["P"], L["S"]; dP, edP = (bs[1]-bp[1])*86400, np.hypot(sp[1], ss[1])*86400; ph = (bs[0]-bp[0])/bp[1] % 1; X, emin = exact_spacing(ph)
        # does the parent's ephemeris hit the eclipses?
        a, b, p_ = c["parent"]; miss = [((r["t"]-a-(p_*b if r["typ"]=="S" else 0))/b+.5)%1-.5 for r in good]
        print(f"P_sec-P_pri={dP:.2f}+-{edP:.2f} s; phase_sec={ph:.6f}; first-order |e cos w|={abs(np.pi/2*(ph-.5)):.4f}; e_min={emin:.4f}")
        print(f"parent ephemeris: median offset {np.median(miss):+.4f} cycles = {np.median(miss)*b:+.3f} d")
        LC = [r for r in good if r["sec"] in c["lcsec"]]; S = segs(LC, bp[0], bp[1]); u = (.32,.24); sec = list(c["lcsec"]); r0 = solve(S, u, c["e0"], sec); B = []
        n = sum(len(s[1]) for s in S); w = residuals(r0.x, S, u, sec)[:n]
        while len(B) < 60:                                  # resample eclipses, draw limb darkening
            pick = [S[i] for i in rng.integers(0, len(S), len(S))]; kinds = {round(float(s[0].mean())%1, 1) for s in pick}
            if len(kinds) < 2: continue
            uu = tuple(np.clip(rng.normal(u, .08), .05, .6)); q = solve(pick, uu, r0.x[:2], sec, ((r0.x[3], r0.x[4]),)).x; B.append([*q[:7], np.hypot(q[0],q[1]), np.degrees(np.arctan2(q[1],q[0]))%360])
        B = np.array(B); p = r0.x; v = [*p[:7], np.hypot(p[0],p[1]), np.degrees(np.arctan2(p[1],p[0]))%360]; names = ["ecosw","esinw","r1+r2","k","b","J","dphi","e","omega_deg"]
        sd = (np.percentile(B,84,0)-np.percentile(B,16,0))/2; res[tic] = dict(zip(names, [[float(x), float(y)] for x, y in zip(v, sd)]))
        res[tic].update(T0_pri=[bp[0],sp[0]], P_pri=[bp[1],sp[1]], T0_sec=[bs[0],ss[0]], P_sec=[bs[1],ss[1]], Psec_minus_Ppri_s=[dP,edP], phase_sec=ph, e_min_exact=emin, chi2r_lc=float((w**2).mean()), n_lc=n)
        print("model:", " ".join(f"{a}={x:.5f}+-{y:.5f}" for a, x, y in zip(names, v, sd)), f"chi2r={np.mean(w**2):.2f} n={n} scales={np.round(p[7:],3)}")
        E = np.arange(0, 400); t = bp[0]+E*bp[1]; print("next primaries BJD_TDB:", [f"{2457000+x:.4f}" for x in t[t > 4380][:3]], "secondaries:", [f"{2457000+x:.4f}" for x in (bs[0]+E*bs[1])[(bs[0]+E*bs[1]) > 4380][:3]])
        for m, (typ, h, t0) in enumerate((("P",.22,0.),("S",.42,ph))):
            for q, s in zip(LC, S):
                if q["typ"] == typ: ax[j,m].plot((((s[0].mean(1)-t0+.5)%1)-.5)*bp[1]*24, 1+(s[1]-1)/p[7+sec.index(s[3])], ".", c="0.6", ms=2.5 if q["ex"] < .004 else 5)
            g = np.linspace(-h, h, 600); ax[j,m].plot(g*24, 1-blocked(g/bp[1]+t0-p[6], *p[:6], u), c="#b91c1c" if typ=="P" else "#1d4ed8", lw=1.3)
            ax[j,m].set_title(f"TIC {tic}: {'primary' if typ=='P' else f'secondary (phase {ph:.4f})'}", fontsize=10); ax[j,m].set_xlabel("hours from mid-eclipse" if typ=="P" else "hours from mid-secondary"); ax[j,m].set_ylim(.4,1.04)
        ax[j,0].set_ylabel("relative flux"); ax[j,2].axhline(0, c="0.7", lw=.8); ax[j,2].set_title(f"timing residuals, P = {bp[1]:.6f} d", fontsize=10); ax[j,2].set_ylabel("O-C (min)"); ax[j,2].set_xlabel("orbit number"); ax[j,2].legend(fontsize=8)
    plt.tight_layout(); plt.savefig("figure.png", dpi=110)
    from PIL import Image; Image.open("figure.png").convert("RGB").save("figure.webp", quality=82)
    with open("eclipse_times.csv","w",newline="") as f: w = csv.writer(f); w.writerow("tic pipeline sector type orbit t_btjd err_min oc_min depth fwhm_h use".split()); w.writerows(rows)
    json.dump(res, open("results.json","w"), indent=1)
if __name__ == "__main__": main()
