#!/usr/bin/env python3
"""Second, separate check of TYC 7182-1579-1. Shares no code with audit.py and uses simpler methods. Run audit.py first (it downloads the data), then:
    python3 check.py data
1 second star from plain averages of the spectra at the two ends of the orbit (nothing separated or fitted to the giant)   2 wobble from one median position per visit   3 masses from textbook formulas"""
import sys,json,pathlib,numpy as np,warnings
from astropy.table import Table
warnings.filterwarnings("ignore")
HERE=pathlib.Path(__file__).resolve().parent;DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");ID="5422232525706184192";P=41.9842;c=299792.458;OUT={}
fl=lambda x:np.ma.filled(np.ma.asarray(x,dtype=float),np.nan)
lam=846+.025*np.arange(961)
PER={ID:P,"6790555608096181120":2.7597,"423427738955239936":105.099,"844176650958726144":46.881,"486148348965519360":51.772,"1272856855736663040":30.8,"450207237998808064":37.113,"5345306191114022272":24.802}
# 1 ---- in the giant's frame its own lines cancel between the two ends; a second star leaves dark lines on opposite sides
LINES=(850.036,854.444,866.452)
def load(i):
    E=Table.read(DATA/f"{i}_EPOCH_PARAMETERS_RVS_SINGLE.vot",format="votable");row={int(a):k for k,a in enumerate(E["transit_id"])};V,T=fl(E["radial_velocity"]),fl(E["obs_time_rv"]);h=[]
    for r in Table.read(DATA/f"{i}_EPOCH_SPECTRUM_RVS.vot",format="votable"):
        k=row.get(int(r["transit_id"]));f=np.asarray(r["flux"],float);q=np.asarray(r["flux_error"],float)
        if k is not None and np.isfinite(V[k]*T[k]) and (np.isfinite(f*q)&(q>0)).sum()>700: h.append((T[k],V[k],f,q))
    t,v=np.array([x[0] for x in h]),np.array([x[1] for x in h]);b=None
    for p in PER[i]*(1+np.linspace(-2e-3,2e-3,81)):
        X=np.column_stack([np.ones(len(t)),np.sin(2*np.pi*t/p),np.cos(2*np.pi*t/p)]);q=np.linalg.lstsq(X,v,rcond=None)[0];s=((v-X@q)**2).sum()
        if b is None or s<b[0]: b=(s,q,X@q)
    return np.array([x[2] for x in h]),np.array([x[3] for x in h]),(b[2]-b[1][0])/np.hypot(*b[1][1:]),b[1][0],float(np.hypot(*b[1][1:]))
CW=((847.6,848.6),(856.5,858.3),(862.8,863.8),(868.2,868.8));cw=np.any([(lam>a)&(lam<b) for a,b in CW],0)
def giantframe(F,R,s,gam,K):
    G,W=[],[]
    for f,q,u in zip(F,R,s):
        k=cw&np.isfinite(f*q)&(q>0);co=np.polyval(np.polyfit(lam[k]-858,f[k],1,w=1/q[k]),lam-858);x=lam*(1+(gam+K*u)/c);ok=np.isfinite(f*q)&(q>0);G.append(np.interp(x,lam[ok],(f/co)[ok]));W.append(np.interp(x,lam[ok],((co/q)[ok]**2)))
    return np.array(G),np.array(W)
tp=np.load(DATA/"plot.npz");tgrid,tmpl=tp["grid"],tp["G5"]                                   # real 5,560 K star, continuum at zero
box=(lam>848.5)&(lam<868)
def model(s,W,K,K2,far):                                                                    # second star's lines seen in the giant's frame, averaged like the data
    m=np.array([np.interp(lam*(1+(K+K2)*u/c),tgrid,tmpl) for u in s]);return (m[far>0]*W[far>0]).sum(0)/W[far>0].sum(0)-(m[far<0]*W[far<0]).sum(0)/W[far<0].sum(0)
def ends(G,W,s,K,vis,lim=.6,k2s=np.arange(-40,81,5)):
    G,W,s=G[vis],W[vis],s[vis];far=np.where(s>lim,1,np.where(s<-lim,-1,0))
    if (far>0).sum()<2 or (far<0).sum()<2: return None
    d=(G[far>0]*W[far>0]).sum(0)/W[far>0].sum(0)-(G[far<0]*W[far<0]).sum(0)/W[far<0].sum(0);iv=1/(1/W[far>0].sum(0)+1/W[far<0].sum(0))*box;o=[]
    for k2 in k2s: A=np.column_stack([model(s,W,K,k2,far),np.ones(961),lam-858]);N_=A.T@(A*iv[:,None]);q=np.linalg.solve(N_,A.T@(iv*d));o.append((q[0],((d-A@q)**2*iv).sum()))
    o=np.array(o);j=int(np.clip(o[:,1].argmin(),1,len(k2s)-2));q=np.polyfit(k2s[j-1:j+2],o[j-1:j+2,1],2);kb=float(np.clip(-q[1]/2/q[0],k2s[0],k2s[-1])) if q[0]>0 else float(k2s[o[:,1].argmin()]);return kb,float(np.interp(kb,k2s,o[:,0])),d,iv
rng=np.random.default_rng(5);OUT["second_star_from_orbit_extremes"]={}
for i in PER:
    F,R,s,gam,K=load(i);K=65.3 if i==ID else K;G,W=giantframe(F,R,s,gam,K);al=np.arange(len(s));r=ends(G,W,s,K,al);bt=np.array([x[:2] for x in(ends(G,W,s,K,rng.integers(0,len(s),len(s))) for _ in range(150)) if x is not None])
    fix=np.array([x[1] for x in(ends(G,W,s,K,rng.integers(0,len(s),len(s)),k2s=np.array([12.,17,22])) for _ in range(150)) if x is not None]) if i==ID else bt[:,1]
    OUT["second_star_from_orbit_extremes"][i]=dict(visits=[int((s>.6).sum()),int((s<-.6).sum())],light=round(r[1],3),light_error_from_resampled_visits=round(float(bt[:,1].std()),3),K2=round(r[0],1),K2_error=round(float(bt[:,0].std()),1))
    if i==ID:
        d,iv=r[2:];KS,GT,WT,ST=K,G,W,s;wing={}
        for l in LINES: x=(lam/l-1)*c;wing[str(l)]=[round(100*float((d*iv)[abs(x-u)<20].sum()/iv[abs(x-u)<20].sum()),1) for u in(-85,85)]
        OUT["wings_percent_at_-85_and_+85_km_s"]=wing;np.savez(DATA/"plot2.npz",lam=lam,d=d,iv=iv,m=model(s,W,K,17,np.where(s>.6,1,np.where(s<-.6,-1,0)))*r[1],light=r[1])
# fake data: same visits and noise, giant only, then with a second star
far=np.where(ST>.6,1,np.where(ST<-.6,-1,0));master=(GT*WT).sum(0)/WT.sum(0);OUT["fake_data"]={}
for nm,f,k2 in(("giant alone",0,17),("second star 5% of the light, 17 km/s",.05,17),("second star 10%, 17 km/s",.1,17),("second star 10%, 8 km/s",.1,8)):
    o=[]
    for _ in range(20): g=master*(1-f)+f*np.array([1+np.interp(lam*(1+(KS+k2)*u/c),tgrid,tmpl) for u in ST])+rng.normal(0,1,GT.shape)/np.sqrt(np.maximum(WT,1.));o.append(ends(g,WT,ST,KS,np.arange(len(ST)))[:2])
    o=np.array(o);OUT["fake_data"][nm]=dict(light=[round(float(o[:,1].mean()),3),round(float(o[:,1].std()),3)],K2=[round(float(o[:,0].mean()),1),round(float(o[:,0].std()),1)])
# 2 ---- positions: one median per visit
o=[]
for r in Table.read(DATA/f"{ID}_EPOCH_ASTROMETRY.vot",format="votable"):
    tt,w,er,th,u=[fl(r[k]).ravel() for k in("obs_time_tcb","centroid_pos_al","centroid_pos_error_al","scan_pos_angle","used_by_agis_al")]
    if len(w)==0 or not(len(tt)==len(w)==len(er)==len(th)==len(u)): continue
    k=(u==1)&np.isfinite(tt*w*er*th)&(er>0)
    if k.sum()>2: o.append(((np.median(tt[k])+float(r["obs_time_bary_corr"]))/86400e9,np.median(w[k]),1.25*np.std(w[k])/np.sqrt(k.sum()),np.deg2rad(np.median(th[k])),float(r["parallax_factor_al"])))
t,w,e,th,pf=np.array(o).T;S,C=np.sin(th),np.cos(th);y=(t-2739.375)/365.25;X0=np.column_stack([S,C,y*S,y*C,pf])
def O(P_): a=2*np.pi*(t-2740)/P_;return np.column_stack([S*np.sin(a),C*np.sin(a),S*np.cos(a),C*np.cos(a)])
def ls(X,j): W=1/np.hypot(e,j);A=X*W[:,None];q=np.linalg.lstsq(A,w*W,rcond=None)[0];return q,((w*W-A@q)**2).sum(),np.linalg.inv(A.T@A)
def jit(X): z=np.arange(0,.4,.002);return z[np.argmin([ls(X,j)[1]+np.log(np.hypot(e,j)**2).sum() for j in z])]
j0=jit(X0);c0=ls(X0,j0)[1];per=1/np.linspace(1/600,1/5,6000);gain=np.array([c0-ls(np.column_stack([X0,O(a)]),j0)[1] for a in per]);j1=jit(np.column_stack([X0,O(P)]));q,c1,Vq=ls(np.column_stack([X0,O(P)]),j1)
def ti(q): M=np.array([[q[0],q[2]],[q[1],q[3]]]);u=(M**2).sum()/2;v=abs(np.linalg.det(M));a=np.sqrt(u+np.sqrt(max(u*u-v*v,0)));return a,np.degrees(np.arccos(min(v/a/a,1)))
dr=np.array([ti(x) for x in rng.multivariate_normal(q[5:],Vq[5:,5:],20000)]);full=65.3*P*86400/2/np.pi/1.495978707e8/np.sin(np.radians(dr[:,1]))*rng.uniform(.64,.72,len(dr))
pc=lambda x,d=3:[round(float(z),d) for z in np.percentile(x,[2.5,50,97.5])]
OUT["wobble"]=dict(visits=len(w),extra_scatter_mas=[round(float(j0),3),round(float(j1),3)],best_period_from_positions_alone=round(float(per[gain.argmax()]),2),gain=round(float(gain.max()),1),size_mas=pc(dr[:,0]),tilt_deg=pc(dr[:,1],1),size_over_that_for_a_dark_companion=pc(dr[:,0]/full),second_star_light_needed=pc((1-dr[:,0]/full)/1.2),chance_size_ratio_is_1_or_more=round(float((dr[:,0]/full>=1).mean()),3))
# 3 ---- masses: Kepler, Eggleton (1983) lobe size, Morris & Naftilan (1993) tidal signal, wobble size and tilt from step 2
cv=np.linalg.inv(np.cov(dr.T));mu=dr.mean(0);M=2000000
def masses(use="wtkrs",K=65.3,eK=.5):
    Z=[]
    for sd in range(4):
        r=np.random.default_rng(sd);q_=np.exp(r.uniform(np.log(.03),0,M));f=r.uniform(.5,1,M);ci=r.uniform(0,.77,M);si=np.sqrt(1-ci**2);lt=r.uniform(0,.4,M);px=r.uniform(.64,.72,M);k=r.normal(K,eK,M);M2=1.0361e-7*P*k**3*(1+q_)**2/si**3;M1=q_*M2;a=4.2083*(P*P*(M1+M2))**(1/3);Rg=f*a*.49*q_**(2/3)/(.6*q_**(2/3)+np.log(1+q_**(1/3)));l=np.zeros(M)
        if "w" in use: D=np.array([k*P*86400/2/np.pi/1.495978707e8/si*px*(1-lt*(1+q_))-mu[0],np.degrees(np.arccos(ci))-mu[1]]);l-=.5*np.einsum("ia,ij,ja->a",D,cv,D)
        if "t" in use: l-=.5*((1e3*.15*15.70*(1+r.uniform(.3,.6,M))/2.30/q_*(Rg/a)**3*si**2*(1-lt)-62.7)/8)**2
        if "k" in use: l-=.5*((q_*k-17)/6)**2
        if "s" in use: l-=.5*((2*np.pi*Rg*6.957e5/(P*86400)*si-15)/1.5)**2
        if "r" in use: l-=.5*((Rg-13.4*.65/px*np.sqrt(1-.6*lt))/.65)**2
        m=l>l.max()-14;Z.append(np.array([M1,M2,lt,np.degrees(np.arccos(ci)),l])[:,m])
    Z=np.hstack(Z);p=np.exp(Z[-1]-Z[-1].max());qn=lambda v,d=2:[round(float(x),d) for x in np.interp([.025,.5,.975],np.cumsum(p[np.argsort(v)])/p.sum(),np.sort(v))];return dict(giant=qn(Z[0]),companion=qn(Z[1]),companion_light=qn(Z[2],3),tilt=qn(Z[3],1),samples=int(p.sum()**2/(p**2).sum()))
OUT["masses_95pc"]={"everything":masses(),"giant speed 64.3 (Gaia's velocities)":masses(K=64.3,eK=.2),"without the wobble":masses("tkrs"),"without the tidal signal":masses("wkrs"),"without the second star's speed":masses("wtrs")}
(HERE/"check_results.json").write_text(json.dumps(OUT,indent=1)+"\n");print(json.dumps(OUT,indent=1))
