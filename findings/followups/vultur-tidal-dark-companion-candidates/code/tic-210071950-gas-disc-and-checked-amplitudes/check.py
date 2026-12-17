#!/usr/bin/env python3
"""Second, separate check. Shares no code with audit.py and uses simpler methods; it borrows only one real-star template and the phase of the orbit. Run audit.py first (it downloads the data), then:
    python3 check.py data
1 tidal signals from medians in phase bins   2 speeds of the visible stars, visit by visit, against real stars; gas and second stars from plain averages of the spectra at the two ends of the orbit   3 wobble from one median position per visit   4 masses from textbook formulas"""
import sys,csv,json,pathlib,numpy as np,warnings
from astropy.table import Table
warnings.filterwarnings("ignore")
HERE=pathlib.Path(__file__).resolve().parent;DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");LED=HERE.parents[4]/"findings/code/vultur-tidal-dark-companion-candidates/ledger.csv";L=list(csv.DictReader(open(LED if LED.exists() else DATA/"ledger.csv")));TOP,HID="5867731646316305536","5833927367482437120";c=299792.458;OUT={}
fl=lambda x:np.ma.filled(np.ma.asarray(x,dtype=float),np.nan);lam=846+.025*np.arange(961);rng=np.random.default_rng(7)
# 1 ---- fold on half the period, median in 8 bins, fit one cosine to the medians
out=[]
for r in L:
    H=Table.read(DATA/f"{r['source_id']}_EPOCH_PHOTOMETRY.vot",format="votable");x,m=fl(H["g_obs_time"]),fl(H["g_mag"]);k=np.isfinite(x*m);x,f=x[k],10**(-.4*(m[k]-np.median(m[k])));ph=(x/(float(r["P_d"])/2))%1;b=[(np.mean(ph[j]),np.median(f[j])) for a in range(8) for j in[(ph>=a/8)&(ph<(a+1)/8)] if j.sum()>2]
    if len(b)<5: continue
    b=np.array(b);q=np.linalg.lstsq(np.column_stack([np.ones(len(b)),np.cos(2*np.pi*b[:,0]),np.sin(2*np.pi*b[:,0])]),b[:,1],rcond=None)[0];out.append((r["source_id"],float(r["a2_sap_ppm"])/1e3,1e3*np.hypot(*q[1:])/q[0]))
t=[o for o in out if o[0]==TOP][0];rt=np.array([o[1]/o[2] for o in out if o[0]!=TOP]);OUT["tidal_signals"]=dict(stars=len(out),top=dict(published_ppt=round(t[1],1),gaia_ppt=round(float(t[2]),1),ratio=round(float(t[1]/t[2]),1)),others_ratio_median=round(float(np.median(rt)),2),others_ratio_range=[round(float(rt.min()),2),round(float(rt.max()),2)])
# 2 ---- ends of the orbit
PER={r["source_id"]:float(r["P_d"]) for r in L};PER.update({"423427738955239936":105.099,"450207237998808064":37.113,"6790555608096181120":2.7597})
def load(i):
    E=Table.read(DATA/f"{i}_EPOCH_PARAMETERS_RVS_SINGLE.vot",format="votable");row={int(a):k for k,a in enumerate(E["transit_id"])};V,T,e=fl(E["radial_velocity"]),fl(E["obs_time_rv"]),fl(E["radial_velocity_error"]);h=[]
    for r in Table.read(DATA/f"{i}_EPOCH_SPECTRUM_RVS.vot",format="votable"):
        k=row.get(int(r["transit_id"]));f=np.asarray(r["flux"],float);q=np.asarray(r["flux_error"],float)
        if k is not None and np.isfinite(V[k]*T[k]*e[k]) and (np.isfinite(f*q)&(q>0)).sum()>700: h.append((T[k],V[k],e[k],f,q))
    t,v,e=[np.array([x[j] for x in h]) for j in range(3)];b=None;W=1/np.hypot(e,2)
    for p in PER[i]*(1+np.linspace(-2e-3,2e-3,81)):
        X=np.column_stack([np.ones(len(t)),np.sin(2*np.pi*t/p),np.cos(2*np.pi*t/p)]);w=W.copy()
        for _ in range(5): q=np.linalg.lstsq(X*w[:,None],v*w,rcond=None)[0];r=(v-X@q)*W;w=W/np.sqrt(1+(r/3)**2)
        s=np.log1p((r/3)**2).sum()
        if b is None or s<b[0]: b=(s,q,X@q)
    return np.array([x[3] for x in h]),np.array([x[4] for x in h]),(b[2]-b[1][0])/np.hypot(*b[1][1:]),b[1][0],float(np.hypot(*b[1][1:]))
cw=np.any([(lam>a)&(lam<b) for a,b in((847.6,848.6),(856.5,858.3),(862.8,863.8),(868.2,868.8))],0);tp=np.load(DATA/"plot.npz");G5=lambda x:np.interp(x,tp["grid"],tp["G5"],left=0,right=0);gas=lambda x:sum(a*np.exp(-.5*((x/l-1)*c/160)**2) for l,a in((850.036,.6),(854.444,1.),(866.452,.9)))
box=(lam>848.5)&(lam<868)
def frame(F,R,s,g,K):
    G,W=[],[]
    for f,q,u in zip(F,R,s): k=cw&np.isfinite(f*q)&(q>0);co=np.polyval(np.polyfit(lam[k]-858,f[k],1,w=1/q[k]),lam-858);x=lam*(1+(g+K*u)/c);ok=np.isfinite(f*q)&(q>0);G.append(np.interp(x,lam[ok],(f/co)[ok]));W.append(np.interp(x,lam[ok],((co/q)[ok])**2))
    return np.array(G),np.array(W)
def ends(G,W,s,K,tmpl,k2s,lim=.6):
    a,b=s>lim,s<-lim
    if a.sum()<2 or b.sum()<2: return None
    av=lambda X:(X[a]*W[a]).sum(0)/W[a].sum(0)-(X[b]*W[b]).sum(0)/W[b].sum(0);d=av(G);iv=box/(1/W[a].sum(0)+1/W[b].sum(0));o=[]
    for k2 in k2s: A=np.column_stack([av(np.array([tmpl(lam*(1+(K+k2)*u/c)) for u in s])),np.ones(961),lam-858]);N=A.T@(A*iv[:,None]);q=np.linalg.solve(N,A.T@(iv*d));o.append((((d-A@q)**2*iv).sum(),k2,q[0]))
    return min(o)
# speed of the visible star: each visit alone against a real star, then a straight line through the speeds
def real(i): y=np.asarray(Table.read(DATA/f"{i}_MEAN_SPECTRUM_RVS.vot",format="votable")[0]["flux"],float);k=cw&np.isfinite(y);return np.where(np.isfinite(y),y/np.polyval(np.polyfit(lam[k]-858,y[k],1),lam-858),1)-1
def speed(i,j,hide):
    F,R,s,g,K=load(i);y=real(j);vg=np.arange(-120,121,2.);V=[]
    for f,q,u in zip(F,R,s):
        c0=g+K*u;ok=np.isfinite(f*q)&(q>0)&box
        if hide:
            for l in(850.036,854.444,866.452): ok&=abs(lam-l*(1+c0/c))>2
        o=[]
        for v in vg: X=np.column_stack([np.ones(961),lam-858,(lam-858)**2,np.interp(lam/(1+(c0+v)/c),lam,y)])[ok]/q[ok][:,None];z=np.linalg.lstsq(X,f[ok]/q[ok],rcond=None)[0];o.append(((f[ok]/q[ok]-X@z)**2).sum()+(1e9 if z[3]<0 else 0))
        m=int(np.clip(np.argmin(o),1,len(vg)-2));a=np.polyfit(vg[m-1:m+2],o[m-1:m+2],2);V.append(c0-a[1]/2/a[0])
    V=np.array(V)
    def line(k):
        w=np.ones(len(k))
        for _ in range(30): b=np.polyfit(s[k],V[k],1,w=w);r=V[k]-np.polyval(b,s[k]);w=1/np.sqrt(1+(r/3/max(np.median(abs(r)),.3))**2)
        return b[0]
    N=len(s);bs=[line(k) for k in(rng.integers(0,N,N) for _ in range(200)) if np.ptp(s[k])>1.2];return [round(float(line(np.arange(N))),1),round(float(np.std(bs)),1)]
SP={f"{T} K":speed(TOP,j,True) for j,T in(("1217195037356631680",6631),("5563082778424141184",6879),("5657953658189672448",7360))};SH={f"{T} K":speed(HID,j,False) for j,T in(("1783437478347254272",4524),("4867605119390144640",4959))};OUT["visible_star_speed"]={TOP:SP,HID:SH};KT=float(np.mean([x[0] for x in SP.values()]));eT=float(np.hypot(max(x[1] for x in SP.values()),1.))
KS={TOP:KT,HID:float(np.mean([x[0] for x in SH.values()]))};OUT["ends_of_orbit"]={}
for i in(TOP,HID,"505042597305538944","4055067366503517952","6132401829045472256","423427738955239936","450207237998808064","6790555608096181120"):
    F,R,s,g,K=load(i);K=KS.get(i,K);G,W=frame(F,R,s,g,K);N=len(s);o={"visits_used":[int((s>.6).sum()),int((s<-.6).sum())]}
    for nm,tm in(("gas",gas),("second_star",G5)):
        k2s=np.arange(0,61,5.) if nm=="second_star" else np.array([15.]);r=ends(G,W,s,K,tm,k2s);b=[x for x in(ends(*(lambda j:(G[j],W[j],s[j]))(rng.integers(0,N,N)),K,tm,k2s) for _ in range(120)) if x];o[nm]=dict(light=round(float(r[2]),3),error=round(float(np.std([x[2] for x in b])),3))
        if nm=="second_star": o[nm].update(speed=float(r[1]),speed_error=round(float(np.std([x[1] for x in b])),1))
    OUT["ends_of_orbit"][i]=o
# 3 ---- wobble
o=[]
for r in Table.read(DATA/f"{TOP}_EPOCH_ASTROMETRY.vot",format="votable"):
    tt,w,er,th,u=[fl(r[k]).ravel() for k in("obs_time_tcb","centroid_pos_al","centroid_pos_error_al","scan_pos_angle","used_by_agis_al")]
    if len(w)==0 or not(len(tt)==len(w)==len(er)==len(th)==len(u)): continue
    k=(u==1)&np.isfinite(tt*w*er*th)&(er>0)
    if k.sum()>2: o.append(((np.median(tt[k])+float(r["obs_time_bary_corr"]))/86400e9,np.median(w[k]),1.25*np.std(w[k])/np.sqrt(k.sum()),np.deg2rad(np.median(th[k])),float(r["parallax_factor_al"])))
t,w,e,th,pf=np.array(o).T;S,C=np.sin(th),np.cos(th);y=(t-2739.375)/365.25;X0=np.column_stack([S,C,y*S,y*C,pf]);P=29.446
def ls(X,j): Wt=1/np.hypot(e,j);A=X*Wt[:,None];q=np.linalg.lstsq(A,w*Wt,rcond=None)[0];return q,((w*Wt-A@q)**2).sum()
def O(P_): a=2*np.pi*(t-2740)/P_;return np.column_stack([S*np.sin(a),C*np.sin(a),S*np.cos(a),C*np.cos(a)])
def jit(X): z=np.arange(0,.4,.002);return z[np.argmin([ls(X,j)[1]+np.log(np.hypot(e,j)**2).sum() for j in z])]
j0=jit(X0);c0=ls(X0,j0)[1];per=1/np.linspace(1/2000,1/8,6000);gain=np.array([c0-ls(np.column_stack([X0,O(a)]),j0)[1] for a in per]);j1=jit(np.column_stack([X0,O(P)]));OUT["wobble"]=dict(visits=len(w),best_period_from_positions_alone=round(float(per[gain.argmax()]),2),gain=round(float(gain.max()),1))
Wt=1/np.hypot(e,j1);Qm=np.linalg.qr(X0*Wt[:,None])[0];pr=lambda v:v-Qm@(Qm.T@v);x0=float(tp["x0"]);f=2*np.pi*((t-2740)/P-x0);B=np.array([pr(v*Wt) for v in(S*np.sin(f),C*np.sin(f),S*np.cos(f),C*np.cos(f))]).T;Gm,H=B.T@B,B.T@pr(w*Wt)
# 4 ---- masses: Kepler, Eggleton (1983), Morris & Naftilan (1993)
M=2000000
def masses(use="wtrk",K=KT,eK=eT,Gm=Gm,H=H,runs=5):
    Z=[]
    for sd in range(runs):
        r=np.random.default_rng(sd);q=np.exp(r.uniform(np.log(.03),np.log(1.3),M));ff=r.uniform(.4,1,M);ci=r.uniform(-.985,.985,M);si=np.sqrt(1-ci**2);lt=r.uniform(0,.7,M);px=r.uniform(.50,.56,M);k=r.normal(K,eK,M);om=r.uniform(0,2*np.pi,M);M2=1.0361e-7*P*k**3*(1+q)**2/si**3;M1=q*M2;a=4.2083*(P*P*(M1+M2))**(1/3);Rg=ff*a*.49*q**(2/3)/(.6*q**(2/3)+np.log(1+q**(1/3)));l=np.where(M2>60,-1e3,0.)
        if "w" in use: al=k*P*86400/2/np.pi/1.495978707e8/si*px*(1-lt*(1+q));U=al*np.array([np.sin(om),np.cos(om),ci*np.cos(om),-ci*np.sin(om)]);l+=(U*H[:,None]).sum(0)-.5*(U*(Gm@U)).sum(0)
        if "t" in use: l-=.5*((1e3*.15*(15.55/2.45)*(1+r.uniform(.25,.6,M))/q*(Rg/a)**3*si**2*(1-lt)*1.1-36.8)/6)**2     # 1.1: higher terms for a nearly lobe-filling star
        if "r" in use: l-=.5*((Rg/(r.uniform(17,22,M)*.527/px*np.sqrt(1-lt))-1)/.05)**2
        if "k" in use: l-=.5*((q*k-17)/15)**2
        m=l>l.max()-14;Z.append(np.array([M1,M2,lt,np.degrees(np.arccos(abs(ci))),l])[:,m])
    Z=np.hstack(Z);p=np.exp(Z[-1]-Z[-1].max());qn=lambda v:[round(float(x),2) for x in np.interp([.025,.5,.975],np.cumsum(p[np.argsort(v)])/p.sum(),np.sort(v))];return dict(visible_star=qn(Z[0]),companion=qn(Z[1]),companion_light=qn(Z[2]),tilt=qn(Z[3]),samples=int(p.sum()**2/(p**2).sum()))
# do the masses survive other treatments of the positions? extra terms, or only part of the visits
def wob(X,k):
    j=jit2(np.column_stack([X,O(P)]),k);Wt=1/np.hypot(e,j)[k];Q_=np.linalg.qr(X[k]*Wt[:,None])[0];pr=lambda v:v-Q_@(Q_.T@v);B=np.array([pr(v[k]*Wt) for v in(S*np.sin(f),C*np.sin(f),S*np.cos(f),C*np.cos(f))]).T;return B.T@B,B.T@pr(w[k]*Wt)
def jit2(X,k): z=np.arange(0,.4,.004);return z[np.argmin([(lambda W_:((w[k]*W_-(X[k]*W_[:,None])@np.linalg.lstsq(X[k]*W_[:,None],w[k]*W_,rcond=None)[0])**2).sum()-2*np.log(W_).sum())(1/np.hypot(e,j)[k]) for j in z])]
al_=np.ones(len(t),bool);hf=t<np.median(t);od=np.arange(len(t))%2==1;OUT["masses_other_position_fits"]={}
for nm,X,k in(("extra terms in scan angle (for the close neighbour)",np.column_stack([X0]+[g_(m*th) for m in(2,3,4) for g_ in(np.cos,np.sin)]),al_),("extra acceleration",np.column_stack([X0,y*y*S,y*y*C]),al_),("extra 446-day orbit",np.column_stack([X0,O(446.)]),al_),("first half",X0,hf),("second half",X0,~hf),("odd visits",X0,od),("even visits",X0,~od)): g_,h_=wob(X,k);z=masses(Gm=g_,H=h_,runs=4);OUT["masses_other_position_fits"][nm]={a:z[a] for a in("visible_star","companion","samples")}
OUT["masses_95pc"]={"everything":masses(),"without the wobble":masses("trk"),"without the tidal signal":masses("wrk"),"speed 80.4":masses(K=80.4,eK=1.4)}
# fastest speed we could see from gas circling both stars (it can be stable only beyond about 1.5-2 separations), and how close to the companion gas must circle to reach 200 km/s
m1,m2,ti=[OUT["masses_95pc"]["everything"][k][1] for k in("visible_star","companion","tilt")];a_=4.2083*(P*P*(m1+m2))**(1/3);vo=lambda m,r:436.7*np.sqrt(m/r)*np.sin(np.radians(ti));OUT["where_is_the_gas"]=dict(separation_solar_radii=round(a_,1),seen_speed_circling_both_stars=[round(vo(m1+m2,2*a_)),round(vo(m1+m2,1.5*a_))],radius_around_companion_for_200_km_s=round(m2*(436.7*np.sin(np.radians(ti))/200)**2,1))
(HERE/"check_results.json").write_text(json.dumps(OUT,indent=1)+"\n");print(json.dumps(OUT,indent=1))
