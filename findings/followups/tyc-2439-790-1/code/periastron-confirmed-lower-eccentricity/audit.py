#!/usr/bin/env python3
"""TYC 2439-790-1: is the +49 km/s velocity real, and how eccentric is the orbit?
Independent fit of raw Gaia DR4 epoch positions and velocities. Both share one orbit: the velocity amplitude follows from the
size of the position orbit divided by kappa (kappa = 1 if the companion adds no light, below 1 if it does).
Runs: (A) positions only; (B) positions + velocities, kappa = 1; (C) the same without the +49 km/s point; (D) kappa free.
Needs numpy scipy astropy requests emcee matplotlib pillow. Writes results.json, velocities.csv, figure.webp."""
import csv, io, json, os, warnings
from multiprocessing import Pool
import numpy as np, requests, emcee
from astropy.io.votable import parse
from astropy.time import Time
from scipy.optimize import least_squares
warnings.filterwarnings("ignore"); os.environ["OMP_NUM_THREADS"] = "1"
GID, PLX, T0, M1 = 938460494596462336, 2.71, 2457936.875, (1.30, 1.56)      # parallax (mas) and star mass range from the parent; times are days from J2017.5
fl = lambda v: np.ma.filled(np.ma.asarray(v, float), np.nan)
def table(k):
    f = k+".xml"
    if not os.path.exists(f): open(f, "wb").write(requests.get("https://gea.esac.esa.int/data-server/data", params={"ID":f"Gaia DR4 {GID}","RELEASE":"Gaia DR4","RETRIEVAL_TYPE":k,"DATA_STRUCTURE":"DATAMODEL_GAIA","FORMAT":"votable"}, timeout=300).content)
    return parse(f).get_first_table().to_table()
def load():
    Z = []
    for r in table("EPOCH_ASTROMETRY"):
        if bool(r["multipeak"]) or bool(r["blended"]): continue
        x, e = fl(r["centroid_pos_al"]), fl(r["centroid_pos_error_al"]); k = np.array(r["used_by_agis_al"], bool)&np.isfinite(x)&np.isfinite(e)
        if k.sum() < 4: continue
        v = 1/e[k]**2; emp = 1.2533*1.4826*np.median(abs(x[k]-np.median(x[k])))/np.sqrt(k.sum())
        Z.append((fl(r["obs_time_tcb"])[k].mean()/86400e9+float(r["obs_time_bary_corr"])/86400e9-2739.375, (v*x[k]).sum()/v.sum(), max(v.sum()**-.5, emp), np.radians(fl(r["scan_pos_angle"])[k].mean()), float(r["parallax_factor_al"])))
    t = table("EPOCH_PARAMETERS_RVS_SINGLE"); return np.array(Z), np.array([fl(t["obs_time_rv"])-2739.375, fl(t["radial_velocity"]), fl(t["radial_velocity_error"]), fl(t["vbroad"]), fl(t["vbroad_error"])])
Z, (T, V, EV, VB, EB) = load(); HOT = int(np.argmax(V)); S, C = np.sin(Z[:,3]), np.cos(Z[:,3]); y = Z[:,0]/365.25; LIN = np.vstack([S,C,S*y,C*y,Z[:,4]]).T
def ecc(M, e):
    M = (M+np.pi)%(2*np.pi)-np.pi; lo, hi = np.full(M.shape,-np.pi), np.full(M.shape,np.pi); E = M.copy()
    for _ in range(40):
        f = E-e*np.sin(E)-M; hi = np.where(f > 0, E, hi); lo = np.where(f <= 0, E, lo); n = E-f/(1-e*np.cos(E)); E = np.where((n > lo)&(n < hi), n, (lo+hi)/2)
    return E
def shape(P, tp, e): E = ecc(2*np.pi*(Z[:,0]-tp)/P, e); X, Y = np.cos(E)-e, np.sqrt(1-e*e)*np.sin(E); return np.vstack([X*S,X*C,Y*S,Y*C]).T
def ti(a, i, w, O): cw, sw, cO, sO, ci = np.cos(w), np.sin(w), np.cos(O), np.sin(O), np.cos(i); return a*np.array([cw*sO+sw*cO*ci, cw*cO-sw*sO*ci, -sw*sO+cw*cO*ci, -sw*cO-cw*sO*ci])
def tis(c): B, A, G, H = c; u = (A*A+B*B+H*H+G*G)/2; v = A*G-B*H; a = np.sqrt(u+np.sqrt(max(u*u-v*v,0))); p, q = np.arctan2(B-H, A+G), np.arctan2(-B-H, A-G); return a, np.arccos(np.clip(v/a**2,-1,1)), (p+q)/2, (p-q)/2
def vel(t, P, tp, e, a, i, w, k, g): K = 2*np.pi*a/PLX/k*np.sin(i)*1.495978707e8/(P*86400)/np.sqrt(1-e*e); E = ecc(2*np.pi*(np.atleast_1d(t)-tp)/P, e); f = 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2)); return g+K*(np.cos(f+w)+e*np.cos(w)), K
def lin(A, j): w = 1/np.hypot(Z[:,2], j); n = A*w[:,None]; c = np.linalg.lstsq(n, Z[:,1]*w, rcond=None)[0]; r = Z[:,1]*w-n@c; return c, r, w
def lp_pos(q):                                                       # positions only: P, tp, e, ln jitter
    P, tp, e, lj = q
    if not (255 < P < 285 and -5 < tp < 265 and 0 <= e < .99 and -6 < lj < -1): return -np.inf
    _, r, w = lin(np.hstack([LIN, shape(P, tp, e)]), np.exp(lj)); return -.5*(r@r)+np.log(w).sum()
def lp_all(q, keep, dark):                                           # P tp e a i w O g ln(jit pos) ln(jit vel) [kappa]
    P, tp, e, a, i, w, O, g, lj, lv = q[:10]; k = 1. if dark else q[10]
    if not (255 < P < 285 and 60 < tp < 210 and 0 <= e < .985 and 0 < a < 5 and 0 < i < np.pi and abs(w) < 7 and abs(O) < 7 and -6 < lj < -1 and -5 < lv < 1.5 and .05 < k <= 1): return -np.inf
    o = shape(P, tp, e)@ti(a, i, w, O); W = 1/np.hypot(Z[:,2], np.exp(lj)); n = LIN*W[:,None]; r = (Z[:,1]-o)*W; r = r-n@np.linalg.lstsq(n, r, rcond=None)[0]
    s = np.hypot(EV, np.exp(lv))[keep]; d = (V[keep]-vel(T[keep], P, tp, e, a, i, w, k, g)[0])/s
    return -.5*(r@r+d@d)+np.log(W).sum()-np.log(s).sum()+np.log(np.sin(i))
def start(keep, dark):
    best = None
    for e in (.5,.7,.85,.9,.94):
        for tp in (124,130,134,138):
            a, i, w, O = tis(lin(np.hstack([LIN, shape(270,tp,e)]), .03)[0][5:])
            for dw in (0, np.pi):
                x = np.array([270,tp,e,a,np.clip(i,.2,2.9),w+dw,O+dw,20,-3.5,-1.]+([] if dark else [.7])); x[5:7] = (x[5:7]+np.pi)%(2*np.pi)-np.pi; f = lambda z: np.sqrt(np.maximum(0, 2*(400-lp_all(z, keep, dark)))) if np.isfinite(lp_all(z, keep, dark)) else 1e3
                from scipy.optimize import minimize
                r = minimize(lambda z: -lp_all(z, keep, dark) if np.isfinite(lp_all(z, keep, dark)) else 1e6, x, method="Nelder-Mead", options=dict(maxiter=2500, xatol=1e-4, fatol=1e-3, adaptive=True))
                if best is None or r.fun < best.fun: best = r
    return best.x, -best.fun
def sample(x, fn, args, n, sc, seed):
    rng = np.random.default_rng(seed); nw = 40; p = []
    while len(p) < nw:
        z = x+np.array(sc)*rng.normal(size=len(x))
        if np.isfinite(fn(z, *args)): p.append(z)
    np.random.seed(seed); s = emcee.EnsembleSampler(nw, len(x), fn, args=args, moves=[(emcee.moves.DEMove(), .7), (emcee.moves.DESnookerMove(), .1), (emcee.moves.StretchMove(), .2)]); s.run_mcmc(np.array(p), n)
    ch = s.get_chain(discard=n//3, thin=10, flat=True); h = s.get_chain(discard=n//3); m = h.mean(0).mean(0); W = h.var(0).mean(0); R = np.sqrt(1+h.mean(0).var(0)/W); return ch, float(R.max())
def job(nm):
    sc = [.3,1,.01,.01,.05,.05,.05,.2,.1,.2]
    if nm == "A": return nm, sample(np.array([270,134,.8,-3.5]), lp_pos, (), 9000, [.3,1,.05,.2], 1), None
    keep = np.ones(len(T), bool); dark = nm != "D"; keep[HOT] = nm != "C"; x, l = start(keep, dark); return nm, sample(x, lp_all, (keep, dark), 12000, sc+([] if dark else [.03]), 2), l
q3 = lambda v: [float(z) for z in np.percentile(v, [50, 16, 84])]
def main():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    with Pool(2) as p: R = {a: (c, r, l) for a, (c, r), l in p.imap_unordered(job, "BCDA")}
    res = {}; _, r, _ = lin(LIN, 0); _, r2, _ = lin(np.hstack([LIN, shape(270.2,133.,.9)]), 0); print(f"{len(Z)} transits, {len(T)} velocities; positions chi2: no orbit {r@r:.0f}, with orbit {r2@r2:.0f}")
    A = R["A"][0]; res["positions_only"] = dict(P=q3(A[:,0]), tp=q3(A[:,1]), e=q3(A[:,2]), e_95=[float(z) for z in np.percentile(A[:,2],[2.5,97.5])], tp_95=[float(z) for z in np.percentile(A[:,1],[2.5,97.5])]); print("A positions only", res["positions_only"], "key velocity taken at", round(T[HOT],2))
    for nm, lab in (("B","joint, dark companion"),("C","joint, without +49"),("D","joint, kappa free")):
        c, rh, l = R[nm]; k = c[:,10] if nm == "D" else np.ones(len(c)); a = c[:,3]/PLX; m = []; rng = np.random.default_rng(4)
        for ai, P in zip((a/1)[::5], c[::5,0]):
            M = rng.uniform(*M1); x = .4
            for _ in range(60): x = (ai**3/(P/365.25)**2*(M+x)**2)**(1/3)
            m.append(x)
        KK = [vel(T[HOT], *z[:6], kk, z[7]) for z, kk in zip(c[::5], k[::5])]; pv = np.array([v[0][0] for v in KK]); K = np.array([v[1] for v in KK]); s = np.exp(c[::5,9]); pr = pv+np.random.default_rng(6).normal(size=len(pv))*np.hypot(s, EV[HOT])
        res[lab] = dict(P=q3(c[:,0]), tp=q3(c[:,1]), e=q3(c[:,2]), e_95=[float(z) for z in np.percentile(c[:,2],[2.5,97.5])], a0_mas=q3(c[:,3]), i_deg=q3(np.degrees(np.minimum(c[:,4], np.pi-c[:,4]))), K=q3(abs(K)), kappa=q3(k), m2_if_dark=q3(m), velocity_at_key_epoch=q3(pr), v_95=[float(z) for z in np.percentile(pr,[2.5,97.5])], frac_above_49=float((pr >= V[HOT]).mean()), frac_above_25=float((pr > 25).mean()), vel_jitter=q3(np.exp(c[:,9])), max_lnpost=l, rhat=rh); print(nm, lab, json.dumps(res[lab], default=lambda z: round(float(z),3)))
    B = R["B"][0]; nx = [];
    for n in range(12, 17): u = T0+B[:,1]+n*B[:,0]; nx.append([Time(np.median(u), format="jd").iso[:10], float(np.median(u)), float(u.std())])
    res["periastron_dates"] = nx; print("closest approaches", nx); o = np.arange(len(T)) != HOT; w = 1/EB[o]**2; g = np.isfinite(VB[o]); print(f"line broadening at key epoch {VB[HOT]:.1f}+-{EB[HOT]:.1f}; others median {np.nanmedian(VB[o]):.1f}, max {np.nanmax(VB[o]):.1f}")
    json.dump(res, open("results.json","w"), indent=1, default=float)
    with open("velocities.csv","w",newline="") as f: v = csv.writer(f); v.writerow("days_from_J2017.5 velocity_kms error_kms line_broadening_kms".split()); [v.writerow([f"{a:.3f}",f"{b:.2f}",f"{c:.2f}",f"{d:.1f}"]) for a,b,c,d in zip(T,V,EV,VB)]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5)); ax[0].hist(A[:,1], bins=np.arange(90,180,1.5), density=True, color="#1d4ed8", alpha=.75, label="closest approach, from positions only"); ax[0].axvline(T[HOT], c="#b91c1c", lw=2, label="date of the +49 km/s reading"); ax[0].set_xlabel("days from J2017.5 (orbit repeats every 270 d)"); ax[0].set_ylabel("probability per day"); ax[0].set_title("Positions alone pick the same date", fontsize=10); ax[0].legend(fontsize=8)
    CC = R["C"][0]; g = np.linspace(-60, 60, 900); rng = np.random.default_rng(8); M = np.array([vel(z[1]+g, *z[:6], 1., z[7])[0] for z in CC[rng.integers(0,len(CC),400)]]); zb = np.median(CC[:,1]); G2 = np.array([np.interp(g, g+z[1]-zb, vel(z[1]+g, *z[:6], 1., z[7])[0]) for z in CC[rng.integers(0,len(CC),400)]]); lo, md, hi = np.percentile(G2, [16,50,84], axis=0); ax[1].fill_between(g, lo, hi, color="#1d4ed8", alpha=.25, lw=0, label="predicted without that reading (68%)"); ax[1].plot(g, md, c="#1d4ed8", lw=1.2)
    Pm = np.median(CC[:,0]); ph = (T-zb+Pm/2)%Pm-Pm/2; ax[1].errorbar(ph[o], V[o], EV[o], fmt="o", ms=4, c="0.3", label="velocities used"); ax[1].errorbar(ph[HOT], V[HOT], EV[HOT], fmt="D", ms=6, c="#b91c1c", label="the +49 km/s reading, left out"); ax[1].set_xlim(-60,60); ax[1].set_ylim(10,60); ax[1].set_xlabel("days from closest approach"); ax[1].set_ylabel("velocity (km/s)"); ax[1].set_title("The spike is predicted by the other data", fontsize=10); ax[1].legend(fontsize=8)
    b = np.linspace(.3,1,71)
    for nm, col, lab in (("A","0.6","positions only"),("B","#1d4ed8","with velocities, dark companion"),("D","#c2410c","with velocities, light share free")): ax[2].hist(R[nm][0][:,2], bins=b, density=True, histtype="step", lw=1.6, color=col, label=lab)
    ax[2].axvline(.9394, c="k", ls="--", lw=1, label="parent, 0.939"); ax[2].set_xlabel("eccentricity"); ax[2].set_ylabel("probability density"); ax[2].set_title("How stretched is the orbit?", fontsize=10); ax[2].legend(fontsize=8, loc="upper left")
    plt.tight_layout(); plt.savefig("figure.png", dpi=105); from PIL import Image; Image.open("figure.png").convert("RGB").save("figure.webp", quality=84)
if __name__ == "__main__": main()
