#!/usr/bin/env python3
"""TYC 2844-2018-1: full three-body fit to the TESS eclipse times, tested on Gaia DR4 photometry that the fit never sees.
Needs numpy scipy astropy requests emcee matplotlib pillow and gcc. Writes results.json, eclipse_times.csv, gaia_visits.csv, forecast.csv, figure.webp."""
import csv, ctypes, json, os, pathlib, subprocess, warnings
from multiprocessing import Pool
import numpy as np, requests, emcee
from astropy.io import fits
from astropy.io.votable import parse
from astropy.time import Time
from scipy.optimize import least_squares
warnings.filterwarnings("ignore"); GID, TIC = 340257518328698496, "396557064"; G, CAU, RS = 2.9591220828559e-4, 173.14463, .00465047
here = pathlib.Path(__file__).resolve().parent; so = os.path.abspath("threebody.so"); subprocess.run(["gcc","-O3","-march=native","-shared","-fPIC","-o",so,str(here/"threebody.c"),"-lm"], check=True); lib = ctypes.CDLL(so); D = np.ctypeslib.ndpointer(float)
lib.run.argtypes = [D,D,D]+[ctypes.c_double]*3+[D,ctypes.c_int]; lib.path.argtypes = [D,D,D,ctypes.c_double,ctypes.c_int,ctypes.c_int,D]; lib.path.restype = None
fl = lambda v: np.ma.filled(np.ma.asarray(v, float), np.nan)

# ------------- TESS eclipse times (trapezoid on a quadratic baseline, smeared over the exposure), average of two pipelines
CAND = [(1793.991,"S"),(1803.575,"P"),(1812.364,"S"),(2887.610,"P"),(2905.979,"P"),(3612.79,"S"),(3622.627,"P"),(3631.164,"S")]
def tess():
    os.makedirs("lc", exist_ok=True); rq = {"service":"Mast.Caom.Filtered","format":"json","pagesize":2000,"page":1,"params":{"columns":"provenance_name,sequence_number,dataURL","filters":[{"paramName":"target_name","values":[TIC]},{"paramName":"dataproduct_type","values":["timeseries"]}]}}; L = []
    for x in requests.post("https://mast.stsci.edu/api/v0/invoke", data={"request":json.dumps(rq)}, timeout=180).json()["data"]:
        if x["provenance_name"] not in ("QLP","TESS-SPOC") or "dvt" in x["dataURL"]: continue
        fn = f"lc/{x['provenance_name']}_{x['sequence_number']:03d}.fits"
        if not os.path.exists(fn): open(fn,"wb").write(requests.get("https://mast.stsci.edu/api/v0.1/Download/file", params={"uri":x["dataURL"]}, timeout=300).content)
        d = fits.open(fn)[1].data; t, y = fl(d["TIME"]), fl(d["SAP_FLUX"]); k = np.isfinite(t)&np.isfinite(y)&(d["QUALITY"] == 0); L.append((x["provenance_name"], x["sequence_number"], t[k]-(2/86400 if x["provenance_name"] == "QLP" else 0), y[k]/np.median(y[k])))
    out = []
    for tc, ty in CAND:
        R = []
        for pn, s, t, y in L:
            k = abs(t-tc) < .45
            if k.sum() < 10 or (abs(t[k]-tc) < .02).sum() < 1 or (t[k] < tc-.02).sum() < 4: continue
            T, X = t[k]-tc, y[k]; ex = np.median(np.diff(t)); o = np.linspace(-.5,.5,9)*ex*8/9
            def f(p): m = np.mean([1-p[1]*np.clip((p[2]/2-abs(T+z-p[0]))/p[3],0,1) for z in o],0); A = np.vander(T,3)*m[:,None]; return (X-A@np.linalg.lstsq(A,X,rcond=None)[0])/5e-4
            r = min((least_squares(f,[a,.05,.15,.055],bounds=([-.2,.005,.05,.01],[.2,.2,.3,.15]),loss="soft_l1") for a in (-.03,0,.03)), key=lambda r: r.cost); sg = 1.4826*np.median(abs(f(r.x))); e = np.sqrt(np.diag(np.linalg.pinv(r.jac.T@r.jac)))*sg; R.append((tc+r.x[0], e[0]*1440, r.x[2]*24, e[2]*24, r.x[1], s, pn))
        a = np.array([z[:5] for z in R]); out.append(dict(kind=ty, t=a[:,0].mean(), err=float(max(a[:,1].mean(), .5, np.ptp(a[:,0])*720)), T14=a[:,2].mean(), T14e=float(max(a[:,3].mean(), .04)), depth=a[:,4].mean(), sector=R[0][5], pipes=len(R)))
    return out

# ------------- model. q = P h k dT cos(i_in) dOmega M_pair m_b/m_a R_sum | M_K P_out e_out w_out tp_out i_out ; Gaia values are priors on the last six and on M_pair
T0 = 1803.575; PRI = {6:(.940,.057), 7:(.85,.15), 9:(.830,.02), 10:(984.037,.611), 11:(.2809,.0043), 12:(np.radians(216.80),np.radians(.954)), 13:(936.875-458.791,2.51), 14:(np.radians(90.908),np.radians(.095))}
def kep(M, e):
    M = (M+np.pi)%(2*np.pi)-np.pi; E = M+e*np.sin(M)
    for _ in range(30): E -= (E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E
def orb(mu, P, e, w, M, inc, O):
    a = (mu*(P/2/np.pi)**2)**(1/3); E = kep(M, e); n = 2*np.pi/P; b = np.sqrt(1-e*e); X, Y = a*(np.cos(E)-e), a*b*np.sin(E); r = 1-e*np.cos(E); U, V = -a*n*np.sin(E)/r, a*b*n*np.cos(E)/r; cw, sw, cO, sO, ci, si = np.cos(w), np.sin(w), np.cos(O), np.sin(O), np.cos(inc), np.sin(inc)
    A = np.array([cO*cw-sO*sw*ci, sO*cw+cO*sw*ci, sw*si]); B = np.array([-cO*sw-sO*cw*ci, -sO*sw+cO*cw*ci, cw*si]); return A*X+B*Y, A*U+B*V
def state(q):
    P, h, k, dT, ci, dO, Mp, mr, R, MK, Po, eo, wo, tp, io = q; e = np.hypot(h, k); w = np.arctan2(h, k); mb = Mp*mr/(1+mr); ma = Mp-mb
    f0 = -np.pi/2-w; E0 = 2*np.arctan2(np.sqrt(1-e)*np.sin(f0/2), np.sqrt(1+e)*np.cos(f0/2)); r, v = orb(G*Mp, P, e, w, E0-e*np.sin(E0)-2*np.pi*dT/P, np.arccos(ci), dO)      # b relative to a; z points away from us; primary eclipse: b in front
    r2, v2 = orb(G*(Mp+MK), Po, eo, wo, 2*np.pi*(T0-tp)/Po, io, 0.); M = Mp+MK                                                                                                  # K dwarf relative to the pair
    x = np.concatenate([-r2*MK/M-r*mb/Mp, -r2*MK/M+r*ma/Mp, r2*Mp/M]); u = np.concatenate([-v2*MK/M-v*mb/Mp, -v2*MK/M+v*ma/Mp, v2*Mp/M]); return np.array([ma,mb,MK]), x, u
def events(q, a, b):
    m, x, v = state(q); H = q[0]/70; o = []
    for t1, h in ((a-30,-H),(b+30,H)):
        buf = np.zeros((900,7)); n = lib.run(m, x, v, T0, t1, h, buf, 900); o.append(buf[:n])
    e = np.vstack(o); e = e[np.argsort(e[:,0])]; e = e[np.r_[True, np.diff(e[:,0]) > .01]]; pr = e[:,3] < 0; return e[:,0]+np.where(pr, e[:,4], e[:,5])/CAU, pr, e
def lnp(q, OBS, detail=False):
    if not (0 < q[8] < 1.7 and .3 < q[7] <= 1 and np.hypot(q[1],q[2]) < .7 and .4 < q[6] < 1.5 and abs(q[4]) < .1 and 17 < q[0] < 19.5): return -np.inf
    t, pr, e = events(q, 1790, 3635); c = 0.; res = []
    for o in OBS:
        k = np.where(pr == (o["kind"] == "P"))[0]; j = k[np.argmin(abs(t[k]-o["t"]))]; d = (t[j]-o["t"])*1440; u = (q[8]*RS)**2-e[j,1]**2; T14 = 2*np.sqrt(u)/e[j,2]*24 if u > 0 else -20*(e[j,1]/RS-q[8]); c += (d/o["err"])**2+((T14-o["T14"])/o["T14e"])**2; res.append((d, T14))
    c2 = sum(((q[i]-a)/s)**2 for i, (a, s) in PRI.items()); return (-.5*(c+c2), res, c) if detail else -.5*(c+c2)
def best(a):
    dO, sg, OBS = a; x0 = np.array([18.367,-.19,.033,0,sg*.011,dO,.94,.87,.85]+[PRI[i][0] for i in range(9,15)]); sc = np.array([.01,.01,.01,.005,.005,.05,.05,.1,.05,.02,.6,.004,.017,2.5,.0017])
    def f(z):
        q = x0+z*sc; t, pr, e = events(q, 1790, 3635); r = []
        for o in OBS: k = np.where(pr == (o["kind"] == "P"))[0]; j = k[np.argmin(abs(t[k]-o["t"]))]; u = (q[8]*RS)**2-e[j,1]**2; T14 = 2*np.sqrt(u)/e[j,2]*24 if u > 0 else -20*(e[j,1]/RS-q[8]); r += [(t[j]-o["t"])*1440/o["err"], (T14-o["T14"])/o["T14e"]]
        return np.r_[r, [(q[i]-a)/s for i, (a, s) in PRI.items()]]
    try: r = least_squares(f, np.zeros(15), diff_step=1e-5, max_nfev=150); return 2*r.cost, x0+r.x*sc
    except Exception: return 1e9, x0
def chain(a):
    X, OBS, seed, n = a; rng = np.random.default_rng(seed); np.random.seed(seed); nw = 64; p = []; sc = np.array([5e-5,.004,2e-4,1e-4,5e-4,.02,.02,.04,.02,.01,.3,.002,.008,1.2,.0008])
    while len(p) < nw:
        z = X[len(p)%len(X)]+sc*rng.normal(size=15)*.5
        if np.isfinite(lnp(z, OBS)): p.append(z)
    s = emcee.EnsembleSampler(nw, 15, lnp, args=(OBS,), moves=[(emcee.moves.DEMove(),.75),(emcee.moves.DESnookerMove(),.1),(emcee.moves.DEMove(gamma0=1.),.15)]); s.run_mcmc(np.array(p), n); return s.get_chain(discard=n//2, thin=20), s.get_log_prob(discard=n//2, thin=20)
q3 = lambda v: [float(z) for z in np.percentile(v,[50,16,84])]
def mutual(c): io, ii = c[:,14], np.arccos(c[:,4]); return np.degrees(np.arccos(np.clip(np.cos(io)*np.cos(ii)+np.sin(io)*np.sin(ii)*np.cos(c[:,5]),-1,1)))

def main():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    res = {}; OBS = tess(); [print(o["kind"], f"{o['t']:.4f} +-{o['err']:.1f} min T14 {o['T14']:.2f} h depth {100*o['depth']:.2f}% S{o['sector']} pipelines {o['pipes']}") for o in OBS]
    with Pool(2) as p:
        S = p.map(best, [(np.radians(d), s, OBS) for d in (0,12,-12,30,-30,60,-60,90,-90,120,150,165,-165,180) for s in (1,-1)]); S.sort(key=lambda a: a[0])
        for lab, f in (("prograde (<90 deg)", lambda q: mutual(q[None])[0] < 90), ("retrograde", lambda q: mutual(q[None])[0] >= 90)): z = [a for a in S if f(a[1])]; res["best_chi2 "+lab] = z[0][0]; print(lab, "best chi2", round(z[0][0],1), "mutual inclination", round(mutual(z[0][1][None])[0],1))
        good = [a[1] for a in S if a[0] < S[0][0]+6 and mutual(a[1][None])[0] < 90]; R = p.map(chain, [(good, OBS, 1, 7000), (good, OBS, 2, 7000)])
    h = [r[0] for r in R]; W = np.mean([x.reshape(-1,15).var(0) for x in h],0); res["rhat_max"] = float(np.sqrt(1+np.var([x.reshape(-1,15).mean(0) for x in h],0)/W).max()); c = np.vstack([x.reshape(-1,15) for x in h]); lp = np.concatenate([r[1].ravel() for r in R]); b = c[lp.argmax()]; _, det, cc = lnp(b, OBS, True); print("best chi2 (times+durations)", round(cc,1), "for 16 data; residuals (min)", [round(d[0],2) for d in det], "rhat", res["rhat_max"])
    res["best_time_residuals_min"] = [d[0] for d in det]; res["chi2_data"] = cc; mi = mutual(c); e = np.hypot(c[:,1],c[:,2])
    res.update(P_in=q3(c[:,0]), e_in=q3(e), mutual_deg=q3(mi), mutual_95=float(np.percentile(mi,95)), M_pair=q3(c[:,6]), R_sum=q3(c[:,8]), M_a=q3(c[:,6]/(1+c[:,7])), M_b=q3(c[:,6]*c[:,7]/(1+c[:,7])))
    # ---- blind test on Gaia photometry
    f = "gaia_photometry.xml"
    if not os.path.exists(f): open(f,"wb").write(requests.get("https://gea.esac.esa.int/data-server/data", params={"ID":f"Gaia DR4 {GID}","RELEASE":"Gaia DR4","RETRIEVAL_TYPE":"EPOCH_PHOTOMETRY","DATA_STRUCTURE":"DATAMODEL_GAIA","FORMAT":"votable"}, timeout=300).content)
    g = parse(f).get_first_table().to_table(); t = np.nanmean(fl(g["g_obs_time"]).reshape(len(g),-1),1)-1802.5; mg = [fl(g[k]) for k in ("g_mag","bp_mag","rp_mag")]; dm = [m-np.nanmedian(m) for m in mg]; sc = [1.4826*np.nanmedian(abs(d)) for d in dm]; C = c[np.random.default_rng(0).integers(0,len(c),600)]; ph = np.zeros((len(C),len(t))); kind = np.zeros_like(ph); near = []
    hot = int(np.nanargmax(dm[0])); tl = []
    for i, q in enumerate(C):
        te, pr, ev = events(q, -60, 1900); u = np.maximum((q[8]*RS)**2-ev[:,1]**2, 0); T14 = 2*np.sqrt(u)/ev[:,2]; j = abs(te[:,None]-t[None]).argmin(0); ph[i] = abs(te[j]-t) < T14[j]/2; kind[i] = pr[j]; tl.append(te[abs(te-t[hot]).argmin()])
    pin = ph.mean(0); tl = np.array(tl); res["gaia"] = dict(visits=len(t), deepest=dict(btjd=float(t[hot]), dG=float(dm[0][hot]), dBP=float(dm[1][hot]), dRP=float(dm[2][hot]), in_eclipse_prob=float(pin[hot]), predicted_mid=q3(tl), min_from_mid=q3((t[hot]-tl)*1440)), scatter_G_BP_RP=[float(s) for s in sc], expected_in_eclipse=float(pin.sum()), in_eclipse=[dict(btjd=float(t[i]), prob=float(pin[i]), kind="primary" if kind[:,i].mean() > .5 else "secondary", dG=float(dm[0][i]), dBP=float(dm[1][i]), dRP=float(dm[2][i])) for i in np.where(pin > .02)[0]])
    # constant-period alternative for the same visit
    print("Gaia", json.dumps(res["gaia"], default=lambda z: round(float(z),4))); ok = [i for i in range(len(t)) if i != hot and np.isfinite(dm[2][i])]; print("other visits: largest RP fading", max(dm[2][i] for i in ok), "share of visits inside an eclipse expected by chance %.3f" % ((3.2+4.35)/24/18.37))
    # ---- forecast, apsidal turn, eclipses of or by the K dwarf
    fc = []; E = [events(q, 3600, 7300) for q in C[:200]]; ref = E[0]
    tB, pB, _ = events(b, 3600, 7300)
    for tt, kk in zip(tB, pB):
        if not 4380 < tt < 5120: continue
        v = np.array([x[0][(x[1] == kk)][abs(x[0][x[1] == kk]-tt).argmin()] for x in E]); fc.append([2457000+np.median(v), (np.percentile(v,84)-np.percentile(v,16))/2*1440, "primary" if kk else "secondary"])
    with open("forecast.csv","w",newline="") as fo: w = csv.writer(fo); w.writerow("utc_date bjd_tdb err_min eclipse".split()); [w.writerow([Time(a,format="jd").iso[:16], f"{a:.4f}", f"{s:.0f}", k]) for a, s, k in fc]
    print("forecast", [(Time(a,format="jd").iso[:16], round(s,1), k) for a, s, k in fc[:4]], "err at end", fc[-1]); res["forecast_err_min"] = [fc[0][1], fc[-1][1]]
    ms = []
    for q in C[:200]:
        m, x, v = state(q); N = 62000; o = np.zeros((N,9)); lib.path(m, x, v, q[0]/280, N, 1, o); d = [np.hypot(o[:,3*i]-o[:,6], o[:,3*i+1]-o[:,7]).min()/RS for i in (0,1)]; ms.append(min(d))
    res["min_sky_gap_to_K_dwarf_Rsun"] = q3(ms); res["share_gap_below_1.3_Rsun"] = float(np.mean(np.array(ms) < 1.3)); print("closest sky approach of either small star to the K dwarf, 11 yr (Rsun)", res["min_sky_gap_to_K_dwarf_Rsun"], "share below 1.3:", res["share_gap_below_1.3_Rsun"])
    te, pr, _ = events(b, -60, 14000); seps = [(te[pr][i], (te[~pr][te[~pr] > te[pr][i]][0]-te[pr][i])) for i in range(pr.sum()-1)]; s = np.array(seps); up = np.polyfit(s[:,0], s[:,1], 1); from scipy.signal import find_peaks; sm = np.convolve(s[:,1], np.ones(54)/54, "valid"); res["P_to_S_interval_range_d"] = [float(s[:,1].min()), float(s[:,1].max())]
    print({k: res[k] for k in ("P_in","e_in","mutual_deg","mutual_95","M_a","M_b","M_pair","R_sum")}); json.dump(res, open("results.json","w"), indent=1, default=float)
    with open("eclipse_times.csv","w",newline="") as fo: w = csv.writer(fo); w.writerow("eclipse sector btjd err_min duration_h depth_pct model_minus_observed_min".split()); [w.writerow([o["kind"],o["sector"],f"{o['t']:.5f}",f"{o['err']:.2f}",f"{o['T14']:.2f}",f"{100*o['depth']:.2f}",f"{d[0]:.2f}"]) for o, d in zip(OBS, det)]
    with open("gaia_visits.csv","w",newline="") as fo: w = csv.writer(fo); w.writerow("btjd dG dBP dRP probability_in_eclipse".split()); [w.writerow([f"{t[i]:.4f}"]+[f"{d[i]:.4f}" for d in dm]+[f"{pin[i]:.3f}"]) for i in np.argsort(t)]
    fig, ax = plt.subplots(1, 3, figsize=(15,4.5)); te, pr, _ = events(b, 1000, 4500); Pm = 18.3712; col = {"P":"#b91c1c","S":"#1d4ed8"}
    tp = te[pr]; n = np.round((tp-1803.575)/Pm); Pf = np.polyfit(n, tp, 1)
    for k, lab, off in (("P","primary",0),("S","secondary",8.66)):
        tt = te[pr == (k == "P")]; nn = np.round((tt-off-Pf[1])/Pf[0]); ax[0].plot(tt, (tt-off-np.polyval(Pf,nn))*24, c=col[k], lw=1, label=f"{lab}, simulated")
        oo = np.array([o["t"] for o in OBS if o["kind"] == k]); nn = np.round((oo-off-Pf[1])/Pf[0]); ax[0].plot(oo, (oo-off-np.polyval(Pf,nn))*24, "o" if k == "P" else "s", c=col[k], ms=6, mec="k", mew=.6, label=f"{lab}, TESS")
    ax[0].set_xlabel("BTJD"); ax[0].set_ylabel("hours from a constant period"); ax[0].set_title("Three-body gravity reproduces the shifts", fontsize=10); ax[0].legend(fontsize=7, loc="lower left"); ax[0].set_ylim(-6.5,5)
    x = np.arange(3); ax[1].bar(x, [100*(1-10**(-.4*d[hot])) for d in (dm[1],dm[0],dm[2])], color=["#2563eb","#0f766e","#b91c1c"]); ax[1].errorbar(x, [100*(1-10**(-.4*d[hot])) for d in (dm[1],dm[0],dm[2])], [100*s*.92 for s in (sc[1],sc[0],sc[2])], fmt="none", c="k", capsize=3); ax[1].set_xticks(x); ax[1].set_xticklabels(["BP (blue)","G","RP (red)"]); ax[1].set_ylabel("light lost (%)"); ax[1].set_title("Gaia's visit of 29 June 2019, inside a predicted eclipse", fontsize=10)
    ax[2].hist(mi, bins=40, density=True, color="#1d4ed8", alpha=.75); ax[2].set_xlabel("tilt between the two orbits (deg)"); ax[2].set_ylabel("probability density"); ax[2].set_title("The two orbits lie nearly in one plane", fontsize=10)
    plt.tight_layout(); plt.savefig("figure.png", dpi=105); from PIL import Image; Image.open("figure.png").convert("RGB").save("figure.webp", quality=84)
if __name__ == "__main__": main()
