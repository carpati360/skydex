#!/usr/bin/env python3
"""Second, separate check of HD 300315. Shares no code with audit.py and uses simpler methods. Run audit.py first (it downloads the data), then:
    python3 check.py data
1 speed of the giant without the calcium lines, with fake-data tests   2 wobble from one median position per visit   3 masses from textbook formulas"""
import sys,json,pathlib,numpy as np,warnings,scipy.sparse as sp
from scipy.sparse.linalg import splu
from astropy.table import Table
warnings.filterwarnings("ignore")
HERE=pathlib.Path(__file__).resolve().parent;DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");ID="5307730209442216192";P=31.0986;c=299792.458;OUT={}
fl=lambda x:np.ma.filled(np.ma.asarray(x,dtype=float),np.nan)
T=lambda k:Table.read(DATA/f"{ID}_{k}.vot",format="votable")
# 1 ---- spectra: one unknown giant spectrum, shifted to each visit, times a cubic continuum
n=961;lam=846+.025*np.arange(n);D=np.log(lam[-1]/lam[0])/(n-1);CA=[850.036,854.444,866.452];E=T("EPOCH_PARAMETERS_RVS_SINGLE");row={int(a):k for k,a in enumerate(E["transit_id"])};h=[]
V,TM=fl(E["radial_velocity"]),fl(E["obs_time_rv"])
for r in T("EPOCH_SPECTRUM_RVS"):
    k=row.get(int(r["transit_id"]));f=np.asarray(r["flux"],float);q=np.asarray(r["flux_error"],float)
    if k is not None and np.isfinite(V[k]*TM[k]) and (np.isfinite(f*q)&(q>0)).sum()>600: h.append((TM[k]-2740,V[k],f,q))
t,vg=np.array([x[0] for x in h]),np.array([x[1] for x in h]);F=np.array([x[2] for x in h]);R=np.array([x[3] for x in h]);N=len(h);ok=np.isfinite(F*R)&(R>0);R=np.where(ok,R,1);F=np.where(ok,F,0)
X=np.column_stack([np.ones(N),np.sin(2*np.pi*t/P),np.cos(2*np.pi*t/P)]);q=np.linalg.lstsq(X,vg,rcond=None)[0];gam,K0=q[0],np.hypot(*q[1:]);s=X[:,1:]@q[1:]/K0;ph=np.arctan2(q[2],q[1])
def mat(v):
    p=(np.log(lam/(1+v/c))-np.log(lam[0]))/D;i=np.floor(p).astype(int);j=np.where((i>=0)&(i<n-1))[0];f=(p-i)[j];return sp.csr_matrix((np.r_[1-f,f],(np.r_[j,j],np.r_[i[j],i[j]+1])),shape=(n,n))
D2=sp.diags([1,-2,1],[0,1,2],shape=(n-2,n));REG=3*(D2.T@D2)+.05*sp.eye(n);L=np.vander(np.linspace(-1,1,n),4)
def fit(K,m,F,vis,ret=False):
    M={e:mat(gam+K*s[e]) for e in vis};co={e:np.full(n,np.median(F[e][ok[e]])) for e in vis}
    for _ in range(8):
        H=REG.copy();b=0
        for e in vis: MW=M[e].T@sp.diags(np.where(ok[e]&m,(co[e]/R[e])**2,0));H=H+MW@M[e];b=b+MW@(F[e]/co[e]-1)
        g=splu(H.tocsc()).solve(b);c2=g@(REG@g)
        for e in vis: k=ok[e]&m;Y=(L*(1+M[e]@g)[:,None])[k]/R[e][k,None];z=F[e][k]/R[e][k];a=np.linalg.lstsq(Y,z,rcond=None)[0];co[e]=L@a;c2+=((z-Y@a)**2).sum()
    return (g,co) if ret else c2
def speed(m,F=F,vis=None):
    vis=range(N) if vis is None else vis;G=np.arange(62,95,4.);y=[fit(x,m,F,vis) for x in G];j=int(np.clip(np.argmin(y),1,len(G)-2));G=G[j]+np.arange(-4,5,2.);a,b,_=np.polyfit(G-G[2],[fit(x,m,F,vis) for x in G],2);return round(float(G[2]-b/2/a),1)
base=(lam>847)&(lam<869);m=base&np.all([abs(lam-x)>1.6 for x in CA],0);rng=np.random.default_rng(3);g,co=fit(77.5,base,F,range(N),True)
fake=lambda K:np.array([np.where(ok[e],co[e]*(1+mat(gam+K*s[e])@g)+rng.normal(0,R[e]),0) for e in range(N)])
OUT["giant_speed_km_s"]={"Gaia's velocities":round(float(K0),1),"no calcium lines":speed(m),"no calcium lines, even visits":speed(m,vis=range(0,N,2)),"no calcium lines, odd visits":speed(m,vis=range(1,N,2)),**{f"{a}-{b} nm only":speed((lam>a)&(lam<b)) for a,b in((851.3,853),(856,861),(861,864.8),(867.3,869))},**{f"fake data, true {K}":speed(m,fake(K)) for K in(72,77.5,82.5)}}
# 2 ---- positions: one median per visit
o=[]
for r in T("EPOCH_ASTROMETRY"):
    tt,w,er,th,u=[fl(r[k]).ravel() for k in("obs_time_tcb","centroid_pos_al","centroid_pos_error_al","scan_pos_angle","used_by_agis_al")]
    if len(w)==0 or not(len(tt)==len(w)==len(er)==len(th)==len(u)): continue
    k=(u==1)&np.isfinite(tt*w*er*th)&(er>0)
    if k.sum()>2: o.append(((np.median(tt[k])+float(r["obs_time_bary_corr"]))/86400e9,np.median(w[k]),1.25*np.std(w[k])/np.sqrt(k.sum()),np.deg2rad(np.median(th[k])),float(r["parallax_factor_al"])))
t,w,e,th,pf=np.array(o).T;S,C=np.sin(th),np.cos(th);y=(t-2739.375)/365.25;X0=np.column_stack([S,C,y*S,y*C,pf])
def O(P_,f=0): a=2*np.pi*(t-2740)/P_+f;return np.column_stack([S*np.sin(a),C*np.sin(a),-S*np.cos(a),-C*np.cos(a)])
def ls(X,j): W=1/np.hypot(e,j);A=X*W[:,None];q=np.linalg.lstsq(A,w*W,rcond=None)[0];return q,((w*W-A@q)**2).sum(),np.linalg.inv(A.T@A)
def jit(X): z=np.arange(0,.3,.002);return z[np.argmin([ls(X,j)[1]+np.log(np.hypot(e,j)**2).sum() for j in z])]
j0=jit(X0);c0=ls(X0,j0)[1];per=1/np.linspace(1/400,1/5,8000);gain=np.array([c0-ls(np.column_stack([X0,O(a)]),j0)[1] for a in per]);pk=[]
for a in np.argsort(-gain):
    if all(abs(1/per[a]-1/x[0])>.0007 for x in pk): pk.append([round(float(per[a]),2),round(float(gain[a]),1)])
    if len(pk)==4: break
j1=jit(np.column_stack([X0,O(P)]));q,c1,Vq=ls(np.column_stack([X0,O(P)]),j1)
def ti(q): M=np.array([[q[0],q[2]],[q[1],q[3]]]);u=(M**2).sum()/2;v=abs(np.linalg.det(M));a=np.sqrt(u+np.sqrt(max(u*u-v*v,0)));return a,np.degrees(np.arccos(min(v/a/a,1)))
dr=np.array([ti(x) for x in rng.multivariate_normal(q[5:],Vq[5:,5:],8000)])
W=1/np.hypot(e,j1);Q=np.linalg.qr(X0*W[:,None])[0];pr=lambda v:v-Q@(Q.T@v);b=pr(w*W)
def GH(f): B=np.array([pr(u*W) for u in O(P,f).T]).T;return B.T@B,B.T@b,b@b
def bestphase(f):                       # best circular orbit (size, tilt, node free) for a fixed timing
    G,H,bb=GH(f);ci=np.linspace(-1,1,81);om=np.linspace(0,2*np.pi,181);CI,OM=np.meshgrid(ci,om);U=np.array([np.sin(OM),np.cos(OM),CI*np.cos(OM),-CI*np.sin(OM)]);a=np.tensordot(H,U,1);d=np.einsum("iab,ij,jab->ab",U,G,U);return bb-(np.where(a>0,a,0)**2/d).max()
fs=np.linspace(-np.pi/2,np.pi/2,91);cf=np.array([bestphase(ph+x) for x in fs]);k=cf<cf.min()+4
OUT["wobble"]=dict(visits=len(w),best_periods_and_gain=pk,size_mas=[round(float(x),3) for x in np.percentile(dr[:,0],[2.5,50,97.5])],tilt_deg=[round(float(x)) for x in np.percentile(dr[:,1],[2.5,50,97.5])],timing_offset_from_velocities_days=round(float(fs[cf.argmin()]*P/2/np.pi),1),timing_95pc_days=[round(float(x*P/2/np.pi),1) for x in(fs[k].min(),fs[k].max())],chi2=dict(no_orbit=round(float(bb0),1) if (bb0:=b@b) else 0,timing_from_velocities=round(float(bestphase(ph)),1),free_timing=round(float(cf.min()),1)))
# 3 ---- masses: Kepler, Eggleton (1983) lobe size, Morris & Naftilan (1993) tidal signal
G,H,_=GH(ph);M=3000000
def masses(K=77.5,eK=1.5,use="wtgsr",runs=8):
    Z=[]
    for sd in range(runs):
        r=np.random.default_rng(sd);q_=np.exp(r.uniform(np.log(.02),0,M));f=r.uniform(.5,1,M);ci=r.uniform(0,.87,M);si=np.sqrt(1-ci**2);lt=r.uniform(0,.5,M);px=r.uniform(.443,.50,M);k=r.normal(K,eK,M);om=r.uniform(0,2*np.pi,M);cs=ci*r.choice([-1,1],M)
        M2=1.0361e-7*P*k**3*(1+q_)**2/si**3;M1=q_*M2;a=4.2083*(P*P*(M1+M2))**(1/3);Rg=f*a*.49*q_**(2/3)/(.6*q_**(2/3)+np.log(1+q_**(1/3)));l=np.zeros(M)
        if "w" in use: al=k*P*86400/(2*np.pi)/1.495978707e8/si*px*(1-lt*(1+q_));U=al*np.array([np.sin(om),np.cos(om),cs*np.cos(om),-cs*np.sin(om)]);l+=(U*H[:,None]).sum(0)-.5*(U*(G@U)).sum(0)
        if "t" in use: A2=.15*15.62*(1+r.uniform(.3,.6,M))/2.38/q_*(Rg/a)**3*si**2*(1-lt);l-=.5*((1e3*A2-46.8)/8)**2
        if "g" in use: l-=.5*((q_*k-8.5)/3)**2
        if "s" in use: l-=.5*((2*np.pi*Rg*6.957e5/(P*86400)*si-21.55)/4)**2
        if "r" in use: Rb=17.34/1.9986/px*np.sqrt(1-lt);l-=.5*np.maximum(np.maximum(.76*Rb-Rg,Rg-1.03*Rb),0)**2
        k_=l>l.max()-14;Z.append(np.array([M1[k_],M2[k_],l[k_]]))
    Z=np.hstack(Z);p=np.exp(Z[2]-Z[2].max());qn=lambda v:[round(float(x),2) for x in np.interp([.025,.5,.975],np.cumsum(p[np.argsort(v)])/p.sum(),np.sort(v))];return dict(giant=qn(Z[0]),companion=qn(Z[1]),samples=int(p.sum()**2/(p**2).sum()))
OUT["masses_95pc"]={"everything":masses(),"giant speed 72":masses(72),"giant speed 82.5":masses(82.5),"without the wobble":masses(use="tgsr",runs=1),"without the tidal signal":masses(use="wgsr",runs=4),"without the gas speed":masses(use="wtsr")}
(HERE/"check_results.json").write_text(json.dumps(OUT,indent=1)+"\n");print(json.dumps(OUT,indent=1))
