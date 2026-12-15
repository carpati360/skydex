"""Frozen protocol v1: null (8 terms) vs null+circular orbit (12 terms) on Gaia DR4 epoch astrometry."""
import warnings;warnings.filterwarnings("ignore")
import numpy as np,glob,os
from astropy.table import Table
TREF=2739.375
P=1/np.linspace(1/4000,1/100,3000);P=P[(P<350)|(P>381)]
NEEDPH=lambda f:"/ep_D/" in f or "/ep_targets/" in f
def load(f):
    c=f[:-4]+".npz"
    if os.path.exists(c): return dict(np.load(c))
    T=Table.read(f,format="votable");o=[];ids=[]
    for r in T:
        if bool(r["multipeak"]) or bool(r["blended"]): continue
        g=lambda k:np.ma.filled(np.ma.asarray(r[k],dtype=float),np.nan).ravel()
        t,w,e,th,cf=map(g,("obs_time_tcb","centroid_pos_al","centroid_pos_error_al","scan_pos_angle","colour_factor_al"))
        u=np.ma.filled(np.ma.asarray(r["used_by_agis_al"]),False).astype(bool).ravel()
        if not(len(t)==len(w)==len(e)==len(th)==len(u)) or len(w)==0: continue
        if len(cf)!=len(w): cf=np.full(len(w),np.nan)
        m=u&np.isfinite(t*w*e*th)&(e>0)
        if not m.any(): continue
        v=1/e[m]**2;a=np.deg2rad(th[m]);c_=np.where(np.isfinite(cf[m]),cf[m],0)
        o.append(((t[m].mean()+float(r["obs_time_bary_corr"]))/86400e9-TREF,(v*w[m]).sum()/v.sum(),v.sum()**-.5,np.arctan2(np.sin(a).mean(),np.cos(a).mean()),float(r["parallax_factor_al"]),(v*c_).sum()/v.sum(),float(np.ma.filled(r["g_mag"],np.nan)),float((int(r["transit_id"])>>15)&3)));ids.append(int(r["transit_id"]))
    a=np.array(o).reshape(-1,8)
    h=f.replace("/ep_","/ph_")
    if os.path.exists(h):
        H=Table.read(h,format="votable");G={int(x):float(y) for x,y in zip(H["transit_id"],np.ma.filled(np.ma.asarray(H["g_mag"],dtype=float),np.nan)) if np.isfinite(y)}
        g=np.array([G.get(i,np.nan) for i in ids]);miss=np.isnan(g).mean()
        if miss>.2: a=a[:0]
        else: a[:,6]=np.where(np.isnan(g),np.nanmean(g),g)
    elif NEEDPH(f): raise FileNotFoundError(h)
    a=a[np.isfinite(a).all(1)];a=a[np.argsort(a[:,0])]
    d=dict(zip(("t","w","e","th","pf","cf","g","fov"),a.T));np.savez(c,**d);return d
def null(d):
    s,c=np.sin(d["th"]),np.cos(d["th"]);y=d["t"]/365.25
    fl=10**(-.4*(d["g"]-np.median(d["g"])));q=fl.mean()/fl-1
    return np.column_stack([s,c,y*s,y*c,d["pf"],d["cf"]*(d["g"]-d["g"].mean()),q*s,q*c])
def lsq(X,w,W):
    n=np.sqrt((X*X).sum(0));n[n==0]=1
    b=np.linalg.lstsq(X/n*W[:,None],w*W,rcond=None)[0];return b/n
def jit(X,w,e):
    lo,hi=0.,30.
    def r(s):
        W=1/np.sqrt(e**2+s*s);b=lsq(X,w,W);return (((w-X@b)*W)**2).sum()-(len(w)-X.shape[1])
    if r(0)<=0: return 0.
    for _ in range(40):
        m=(lo+hi)/2
        if r(m)>0: lo=m
        else: hi=m
    return hi
def prep(d):
    X=null(d);s=jit(X,d["w"],d["e"]);W=1/np.hypot(d["e"],s);r=(d["w"]-X@lsq(X,d["w"],W))
    k=abs(r-np.median(r))<5*1.4826*np.median(abs(r-np.median(r)))
    d={a:b[k] for a,b in d.items()};X=null(d);s=jit(X,d["w"],d["e"])
    return d,X,s
def scan(d,X,s,w=None,per=P,extra=None):
    """F for every period. Orbit columns are projected off the null space, then a 4x4 solve per period."""
    w=d["w"] if w is None else w
    if extra is not None: X=np.column_stack([X,extra])
    W=1/np.hypot(d["e"],s);A=X*W[:,None];U,S,_=np.linalg.svd(A/np.sqrt((A*A).sum(0)+1e-300),full_matrices=False);U=U[:,S>1e-9*S[0]]
    r=w*W;r=r-U@(U.T@r);c0=r@r
    ph=2*np.pi*d["t"][None]/per[:,None];C,Sn=np.cos(ph),np.sin(ph);a,b=np.sin(d["th"])*W,np.cos(d["th"])*W
    O=np.stack([C*a,C*b,Sn*a,Sn*b],2);O=O-np.einsum("nk,pkj->pnj",U,np.einsum("nk,pnj->pkj",U,O))
    M=np.einsum("pni,pnj->pij",O,O);v=np.einsum("pni,n->pi",O,r)
    M+=np.eye(4)[None]*1e-9*np.trace(M,axis1=1,axis2=2)[:,None,None]/4
    x=np.linalg.solve(M,v[...,None])[...,0];dc=(x*v).sum(1);n=len(w)
    F=(dc/4)/np.maximum(c0-dc,1e-9)*(n-X.shape[1]-4)
    i=F.argmax();return F,per[i],F[i],x[i]
def a0(x):
    B,A,G,F=x;u=(A*A+B*B+F*F+G*G)/2;v=A*G-B*F;return np.sqrt(u+np.sqrt(max(u*u-v*v,0)))
def run(f):
    d=load(f)
    if len(d["t"])<25: return None
    d,X,s=prep(d)
    if len(d["t"])<25: return None
    F,p,fm,x=scan(d,X,s);i=os.path.basename(f)[:-4]
    W=1/np.hypot(d["e"],s);b=lsq(X,d["w"],W)
    return dict(id=i,n=len(d["t"]),span=np.ptp(d["t"]),jit=s,err=np.median(d["e"]),P=p,F=fm,a0=a0(x),plx=b[4],colterm=b[5])
def vet(d,X,s,p,thr):
    """Protocol checks (a) both fields of view agree on the period, (b) orbit survives adding the close-pair scan pattern."""
    h=[]
    for v in(0,1):
        k=d["fov"]==v
        if k.sum()<18: h.append(np.nan);continue
        e={a:b[k] for a,b in d.items()};h.append(scan(e,null(e),s)[1])
    a=all(np.isfinite(h)) and all(abs(x/p-1)<.2 or (x>1500 and p>1500) for x in h)
    x=np.column_stack([np.sin(3*d["th"]),np.cos(3*d["th"])]);return a,scan(d,X,s,extra=x)[2]>thr,h
