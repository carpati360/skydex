#!/usr/bin/env python3
"""TYC 9155-1507-1: raw Gaia DR4 positions (no velocities) tested for the outer orbit and for the giant's 37.7 d wobble,
plus a check of how well TESS can time the eclipses. Needs numpy scipy astropy requests matplotlib pillow.
Writes results.json, eclipse_times.csv, figure.webp to the current directory."""
import csv, io, json, os, warnings
from concurrent.futures import ThreadPoolExecutor
import numpy as np, requests
from astropy.io import fits
from astropy.io.votable import parse
from scipy.optimize import least_squares
warnings.filterwarnings("ignore")
GID, TIC = 4642836492808530432, "31963492"; AU, C = 1.495978707e8, 299792.458
rng = np.random.default_rng(5); fl = lambda v: np.ma.filled(np.ma.asarray(v, float), np.nan)

# ---------------- TESS
def lightcurves():
    os.makedirs("lc", exist_ok=True)
    rq = {"service":"Mast.Caom.Filtered","format":"json","pagesize":2000,"page":1,"params":{"columns":"provenance_name,sequence_number,dataURL","filters":[{"paramName":"target_name","values":[TIC]},{"paramName":"dataproduct_type","values":["timeseries"]}]}}
    d = requests.post("https://mast.stsci.edu/api/v0/invoke", data={"request":json.dumps(rq)}, timeout=180).json()["data"]
    J = [(f"lc/{x['sequence_number']:03d}.fits", x["dataURL"]) for x in d if x["provenance_name"] == "QLP"]
    def g(j):
        if not os.path.exists(j[0]): open(j[0], "wb").write(requests.get("https://mast.stsci.edu/api/v0.1/Download/file", params={"uri":j[1]}, timeout=300).content)
    with ThreadPoolExecutor(4) as ex: list(ex.map(g, J))
    out = []
    for fn, _ in sorted(J):
        d = fits.open(fn)[1].data; t, x = fl(d["TIME"]), fl(d["SAP_FLUX"]); k = (d["QUALITY"] == 0)&np.isfinite(t)&np.isfinite(x); t, x = t[k]-2/86400, x[k]/np.median(x[k])
        n = max(1, int(round(.0208/np.median(np.diff(t))))); m = len(t)//n*n; out.append((int(fn[3:6]), t[:m].reshape(-1,n).mean(1), np.median(x[:m].reshape(-1,n), 1)))
    return out
def eclipse_times(L, P=37.712):
    sh = lambda d, w, g: 1-(1-np.exp(1-np.cosh(np.clip(d/w, -30, 30))))**g; R = []
    for typ, p0 in (("primary", .463), ("secondary", .96)):
        for s, t, x in L:
            for E in range(30, 110):
                tc = (E+p0)*P; k = abs(t-tc) < 2
                if (t[k] < tc-1.2).sum() < 8 or (t[k] > tc+1.2).sum() < 8 or (abs(t[k]-tc) < 1.1).sum() < .75*2.2/.0208: continue
                T, X = t[k]-tc, x[k]; B = np.vander(T, 4, increasing=True)
                def f(q): A = B*(1-q[1]*sh(T-q[0], q[2], q[3]))[:,None]; return (X-A@np.linalg.lstsq(A, X, rcond=None)[0])/.001
                b = min((least_squares(f, [d,.1,w,1.5], bounds=([-.8,.01,.08,.3],[.8,.5,1.5,20]), loss="soft_l1", f_scale=2) for d in (-.15,0,.15) for w in (.22,.38)), key=lambda r: r.cost); sg = 1.4826*np.median(abs(b.fun))
                if sg < 3: R.append([typ, s, E, tc+b.x[0], float(np.sqrt(np.linalg.pinv(b.jac.T@b.jac)[0,0])*sg*1440), b.x[1]])
    return R

# ---------------- Gaia
def epoch(kind):
    b = requests.get("https://gea.esac.esa.int/data-server/data", params={"ID":f"Gaia DR4 {GID}","RELEASE":"Gaia DR4","RETRIEVAL_TYPE":kind,"DATA_STRUCTURE":"DATAMODEL_GAIA","FORMAT":"votable"}, timeout=300).content
    return parse(io.BytesIO(b)).get_first_table().to_table()
def transits():
    Z = []
    for r in epoch("EPOCH_ASTROMETRY"):
        x, e = fl(r["centroid_pos_al"]), fl(r["centroid_pos_error_al"]); k = np.array(r["used_by_agis_al"], bool)&np.isfinite(x)&np.isfinite(e); k[0] = False
        if k.sum() < 4: continue
        m = np.median(x[k]); Z.append((fl(r["obs_time_tcb"])[k].mean()/86400e9+float(r["obs_time_bary_corr"])/86400e9-1802.5, m, max(1.4826*np.median(abs(x[k]-m)), np.median(e[k]), .03)/np.sqrt(k.sum())*1.25, np.radians(fl(r["scan_pos_angle"])[k].mean()), float(r["parallax_factor_al"])))
    return np.array(Z)
def kep(M, e):
    E = M+e*np.sin(M)
    for _ in range(30): E = E-(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    return E, 2*np.arctan2(np.sqrt(1+e)*np.sin(E/2), np.sqrt(1-e)*np.cos(E/2))
def base(Z): t, _, _, p, pf = Z.T; y = (t-936.875)/365.25; S, K = np.sin(p), np.cos(p); return np.vstack([S,K,S*y,K*y,pf]).T
def outer(Z, P, e, tp): t, p = Z[:,0], Z[:,3]; S, K = np.sin(p), np.cos(p); E, _ = kep(2*np.pi*(t-tp)/P, e); X, Y = np.cos(E)-e, np.sqrt(1-e*e)*np.sin(E); return np.vstack([X*S,X*K,Y*S,Y*K]).T
def inner(Z, P, Te): t, p = Z[:,0], Z[:,3]; S, K = np.sin(p), np.cos(p); th = 2*np.pi*(t-Te)/P; return np.vstack([np.sin(th)*S,np.sin(th)*K,np.cos(th)*S,np.cos(th)*K]).T
def lsq(A, Z, j): w = 1/np.hypot(Z[:,2], j); n = A*w[:,None]; c = np.linalg.lstsq(n, Z[:,1]*w, rcond=None)[0]; r = Z[:,1]*w-n@c; return c, float(r@r), r
def fit(Z, j, extra=None, q0=None):
    H = lambda q: np.hstack([base(Z), outer(Z, *q)]+([extra] if extra is not None else []))
    if q0 is None: q0 = min(((lsq(H((P,e,tp)), Z, j)[1], P, e, tp) for P in range(900,2100,50) for e in (.001,.1,.2) for tp in np.linspace(300,300+P,13)[:-1]), key=lambda a: a[0])[1:]
    r = least_squares(lambda q: lsq(H(q), Z, j)[2], q0, x_scale=[50,.05,50], bounds=([800,0,-3000],[3000,.6,4000])); c, ch, _ = lsq(H(r.x), Z, j); return r.x, c, ch
def campbell(A, B, F, G):
    u, v = (A*A+B*B+F*F+G*G)/2, A*G-B*F; a = np.sqrt(u+np.sqrt(max(u*u-v*v, 0))); s, d = np.arctan2(B-F, A+G), np.arctan2(-B-F, A-G); return a, np.degrees(np.arccos(v/a**2)), np.degrees((s-d)/2)%180

def velocities(P1, Pout):
    # outer period held near the value measured from positions; everything else free
    v = epoch("EPOCH_PARAMETERS_RVS_SINGLE"); t, y, e = fl(v["obs_time_rv"])-1802.5, fl(v["radial_velocity"]), fl(v["radial_velocity_error"]); k = np.isfinite(y)&np.isfinite(e)&np.array(v["rv_validity_flag"], bool); t, y, e = t[k], y[k], np.hypot(e[k], .7)
    def m(q): P, K1, t1, P2, K2, e2, w2, t2, g = q; _, f = kep(2*np.pi*(t-t2)/P2, e2); return g+K1*np.sin(2*np.pi*(t-t1)/P)+K2*(np.cos(f+w2)+e2*np.cos(w2))
    best = min((least_squares(lambda q: (y-m(q))/e, [P1,70,t1,Pout,6,.08,w,tp,1], x_scale=[.01,1,.3,50,.5,.05,1,100,.5], bounds=([37.5,40,-60,Pout-16,1,0,-10,-4000,-50],[37.9,100,60,Pout+16,20,.6,10,4000,50]), loss="soft_l1") for t1 in (-10,0,10,20) for w in (0,2,4) for tp in (0,700)), key=lambda r: r.cost); return best.x, m, t, y, e

def main():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    res = {}; R = eclipse_times(lightcurves()); E = np.array([r[2] for r in R]); tt = np.array([r[3] for r in R]); pr = np.array([r[0] == "primary" for r in R])
    A = np.vstack([E, pr, ~pr]).T.astype(float); c = np.linalg.lstsq(A, tt, rcond=None)[0]; oc = (tt-A@c)*1440; P1, Te = c[0], c[1]
    perr = np.sqrt(np.linalg.inv(A.T@A)[0,0])*oc.std()/1440; print(f"TESS: {len(R)} eclipses, P={P1:.4f}+-{perr:.4f} d, primary T0={Te+50*P1:.3f} (E=50), scatter {oc.std():.0f} min, median formal error {np.median([r[4] for r in R]):.1f} min")
    Z = transits(); Pout = fit(Z, 0, inner(Z, P1, Te))[0][0]; rv, m, vt, vy, ve = velocities(P1, Pout); P_,K1,t1,P2,K2,e2,w2,t2,g = rv; amp = K2*P2*86400*np.sqrt(1-e2**2)/2/np.pi/C; print("velocities: P1 %.3f K1 %.2f | P2 %.0f K2 %.2f e2 %.2f ; rms %.2f km/s"%(P_,K1,P2,K2,e2,(vy-m(rv)).std()), "light-travel semi-amplitude %.1f min"%(amp/60))
    def ltt(t): _, f = kep(2*np.pi*(t-t2)/P2, e2); return K2*P2*86400*np.sqrt(1-e2**2)/2/np.pi*(1-e2**2)/(1+e2*np.cos(f))*np.sin(f+w2)/C/60
    D = np.hstack([A, ltt(tt)[:,None]]); cc = np.linalg.lstsq(D, tt*1440, rcond=None)[0]; s = cc[-1]; es = np.sqrt(np.linalg.inv(D.T@D)[-1,-1])*(tt*1440-D@cc).std(); print(f"  scale of the predicted light-travel curve in the eclipse times: {s:.1f}+-{es:.1f} (1 expected)")
    res["tess"] = dict(n=len(R), P=[P1,perr], T0_E50=Te+50*P1, scatter_min=oc.std(), ltt_semi_min=amp/60, ltt_scale=[s,es])
    N = len(Z); I = inner(Z, P1, Te); c5, ch5, _ = lsq(base(Z), Z, 0); q, co, cho = fit(Z, 0); q2, ci, chi = fit(Z, 0, I, q); print(f"Gaia positions, {N} transits: single star chi2 {ch5:.0f}; + outer orbit {cho:.1f}; + 37.71 d wobble {chi:.1f} ({N-16} dof)")
    # blind search for the wobble: best chi2 at each trial period, outer orbit refitted linearly
    f0 = np.arange(1/400, 1/8, 2e-5); H = np.hstack([base(Z), outer(Z, *q)]); pg = np.array([lsq(np.hstack([H, inner(Z, 1/f, Te)]), Z, 0)[1] for f in f0]); d = cho-pg; b = np.argmax(d); near = abs(1/f0-P1) < .8; dd = d[near].max(); print(f"  blind period search 8-400 d: best {1/f0[b]:.2f} d (drop {d[b]:.0f}); best near the eclipse period {1/f0[near][d[near].argmax()]:.2f} d (drop {dd:.0f}); fraction of trial periods with a larger drop {(d > dd).mean():.4f}")
    ctrl = [cho-lsq(np.hstack([H, inner(Z, p, rng.uniform(0, p))]), Z, 0)[1] for p in rng.uniform(25, 60, 3000)]; print(f"  3000 random periods 25-60 d: drop median {np.median(ctrl):.0f}, 99% {np.percentile(ctrl,99):.0f}, max {max(ctrl):.0f}; at the eclipse period {cho-lsq(np.hstack([H,I]), Z, 0)[1]:.0f}")
    def derive(Z, j=0, q0=q2):
        qq, c, _ = fit(Z, j, inner(Z, P1, Te), q0); a, i, O = campbell(c[6], c[5], c[8], c[7]); sE, sN, kE, kN = c[9:13]; ai, ii, Oi = campbell(kN, kE, sN, sE)
        # angular momenta in the frame (E, N, away): giant nearest to us at primary eclipse; outer distance phase from the velocities
        zi = ai*np.sin(np.radians(ii)); Lin = np.cross([kE,kN,-zi], [sE,sN,0.]); tq = np.linspace(Z[:,0].min(), Z[:,0].min()+qq[0], 60); fake = np.zeros((60,5)); fake[:,0] = tq
        xy = []
        for ang in (np.pi/2, 0.): fake[:,3] = ang; xy.append(outer(fake, *qq)@c[5:9])
        z = ltt(tq); z = (z-z.mean()); r = np.vstack([xy[0]-xy[0].mean(), xy[1]-xy[1].mean(), z/np.ptp(z)*2*a*np.sin(np.radians(i))]).T; Lo = sum(np.cross(r[n], r[n+1]) for n in range(59)); mut = np.degrees(np.arccos(Lin@Lo/np.linalg.norm(Lin)/np.linalg.norm(Lo)))
        a1 = K1*P1*86400/2/np.pi/AU/np.sin(np.radians(ii))*c[4]; return [*qq, c[4], a, i, O, ai, ii, Oi, ai/a1, mut]
    nm = ["P_out","e_out","tp_out","parallax","a_phot_out_mas","i_out","Omega_out","a_phot_in_mas","i_in","Omega_in","wobble_over_dark","mutual_incl"]
    v = derive(Z); B = []
    while len(B) < 300:
        try: B.append(derive(Z[rng.integers(0, N, N)]))
        except Exception: pass
    B = np.array(B)
    for k in (6, 9): B[:,k] = (B[:,k]-v[k]+90)%180-90+v[k]
    lo, hi = np.percentile(B, [16,84], axis=0); sd = (hi-lo)/2
    for a, x, l, h in zip(nm, v, lo, hi): print(f"   {a} = {x:.3f}  (68%: {l:.3f} to {h:.3f})"); res[a] = [x, l, h]
    r_ = B[:,10]; print(f"  bootstrap share with wobble >= the dark-partner size: {(r_ >= 1).mean():.3f}")
    for tag, k in (("without scans 35-145 deg", abs(np.degrees(Z[:,3])%180-90) > 55), ("first half", Z[:,0] < 936), ("second half", Z[:,0] >= 936)):
        Y = Z[k]; HH = np.hstack([base(Y), outer(Y, *q2)]) if k.sum() > 20 else None; w = [Y[:,0], ]; c, ch, _ = lsq(np.hstack([inner(Y, P1, Te)]), np.column_stack([Y[:,0], Y[:,1]-np.hstack([base(Y), outer(Y, *q2)])@ci[:9], Y[:,2:]]), .03); print(f"   {tag}: n={k.sum()} sin (E,N) {np.round(c[:2],3)} cos {np.round(c[2:],3)}")
    for M1, M2 in ((.2,1.8),(1.2,2.8)): Bf = M2/(M1+M2); print(f"  masses {M1}+{M2}: partner share of G light {Bf*(1-v[10]):.2f} ({Bf*(1-hi[10]):.2f}-{Bf*(1-lo[10]):.2f})")
    a1o = K2*P2*86400*np.sqrt(1-e2**2)/2/np.pi/AU/np.sin(np.radians(v[5])); print(f"  outer orbit size: positions {v[4]/v[3]:.3f} au, velocities {a1o:.3f} au"); res["outer_size_au"] = dict(positions=v[4]/v[3], velocities=a1o)
    for M in (2.0, 4.0):
        m3 = .5
        for _ in range(100): m3 = ((a1o**3/(v[0]/365.25)**2)*(M+m3)**2)**(1/3)
        print(f"  inner pair {M} Msun -> third star {m3:.2f} Msun")
    res.update(chi2=dict(single=ch5, outer=cho, outer_inner=chi, dof=N-16), K1=K1, K2=K2, P2_rv=P2, blind_best_d=float(1/f0[b]))
    json.dump(res, open("results.json","w"), indent=1, default=float)
    with open("eclipse_times.csv","w",newline="") as f: w = csv.writer(f); w.writerow("eclipse sector orbit btjd formal_err_min depth residual_min".split()); [w.writerow([r[0],r[1],r[2],f"{r[3]:.4f}",f"{r[4]:.1f}",f"{r[5]:.3f}",f"{o:.1f}"]) for r, o in zip(R, oc)]
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.5)); g = np.linspace(0, 1, 200); t = Z[:,0]
    ax[0].plot(1/f0, d, c="#1d4ed8", lw=.7); ax[0].axvline(P1, c="#b91c1c", ls="--", lw=1, label="eclipse period, 37.71 d"); ax[0].set_xlim(8,120); ax[0].set_xlabel("trial period (d)"); ax[0].set_ylabel("chi2 drop"); ax[0].set_title("Gaia positions: search for a second, short orbit", fontsize=10); ax[0].legend(fontsize=8)
    u = np.array(ci[9:11]); u = u/np.linalg.norm(u); u = u*np.sign(u[0]); pr_ = np.sin(Z[:,3])*u[0]+np.cos(Z[:,3])*u[1]; rs = Z[:,1]-np.hstack([base(Z), outer(Z, *q2)])@ci[:9]; k = abs(pr_) > .4; ph = ((t-Te)/P1)%1
    perp = (inner(Z, P1, Te)[:,2:]@ci[11:13]); ax[1].errorbar(ph[k], ((rs-perp)/pr_)[k], (np.hypot(Z[:,2], .03)/abs(pr_))[k], fmt="o", ms=4, lw=.8, c="0.35"); am = ci[9:11]@u; ax[1].plot(g, am*np.sin(2*np.pi*g), c="#b91c1c", label="fit"); dk = np.sign(am)*K1*P1*86400/2/np.pi/AU*v[3]; ax[1].plot(g, dk*np.sin(2*np.pi*g), c="#1d4ed8", ls="--", label="if the partner gave no light"); ax[1].set_ylim(-.5,.5); ax[1].set_xlabel("phase from primary eclipse"); ax[1].set_ylabel("east-west shift (mas)"); ax[1].set_title("The giant's 37.7 d wobble", fontsize=10); ax[1].legend(fontsize=8)
    ax[2].plot(tt[pr], oc[pr], "o", ms=5, c="#b91c1c", label="primary"); ax[2].plot(tt[~pr], oc[~pr], "s", ms=5, mfc="none", c="#1d4ed8", label="secondary"); gg = np.linspace(1300, 4000, 400); ax[2].plot(gg, ltt(gg), c="0.3", label="light-travel curve expected"); ax[2].set_xlabel("BTJD"); ax[2].set_ylabel("eclipse time residual (min)"); ax[2].set_title("TESS eclipse times are too noisy for this test", fontsize=10); ax[2].set_ylim(-70, 100); ax[2].legend(fontsize=8, loc="upper left")
    plt.tight_layout(); plt.savefig("figure.png", dpi=105); from PIL import Image; Image.open("figure.png").convert("RGB").save("figure.webp", quality=84)
if __name__ == "__main__": main()
