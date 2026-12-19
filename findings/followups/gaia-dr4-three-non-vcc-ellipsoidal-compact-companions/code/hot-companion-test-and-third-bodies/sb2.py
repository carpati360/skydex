"""Search Gaia DR4 epoch RVS spectra for a second set of lines.
Each visit = continuum(quadratic) x [1 + giant(shifted) + A * template(shifted)], giant spectrum free, A = light ratio for giant-like lines."""
import numpy as np,warnings
from astropy.table import Table
from scipy.linalg import cho_factor,cho_solve
from scipy.optimize import least_squares
cl=299792.458;n=961;lam=846+.025*np.arange(n);D=np.log(lam[-1]/lam[0])/(n-1);leg=np.vander(np.linspace(-1,1,n),3);D2=np.diff(np.eye(n),2,axis=0)
def sh(v):
    p=(np.log(lam/(1+v/cl))-np.log(lam[0]))/D;i=np.floor(p).astype(int);ok=(i>=0)&(i<n-1);return np.clip(i,0,n-2),p-i,ok
fl=lambda c:np.ma.filled(np.ma.asarray(c,dtype=float),np.nan)
class Star:
    def __init__(s,spec,par,P):
        S=Table.read(spec,format="votable");E=Table.read(par,format="votable");m={int(a):k for k,a in enumerate(E["transit_id"])}
        S=S[[int(a) in m for a in S["transit_id"]]];E=E[[m[int(a)] for a in S["transit_id"]]]
        F=np.array([np.asarray(r["flux"],float) for r in S]);R=np.array([np.asarray(r["flux_error"],float) for r in S])
        rv=fl(E["radial_velocity"]);e=fl(E["radial_velocity_error"]);t=fl(E["obs_time_rv"])+np.nan_to_num(fl(E["obs_time_bary_corr"]))/86400e9
        k=np.isfinite(rv*e*t)&np.isfinite(F).sum(1).astype(bool);F,R,rv,e,t=F[k],R[k],rv[k],e[k],t[k];best=None
        for x in np.arange(0,1,.125):
            f=lambda p:(rv-p[0]-p[1]*np.sin(2*np.pi*((t-2740)/p[3]-p[2])))/np.hypot(e,2)
            r=least_squares(f,[np.median(rv),np.ptp(rv)/2,x,P],x_scale=[1,1,.01,P*1e-4],loss="soft_l1")
            if best is None or r.cost<best.cost:best=r
        p=best.x
        if p[1]<0:p[1]*=-1;p[2]+=.5
        s.gam,s.K1=p[0],p[1];s.s=np.sin(2*np.pi*((t-2740)/p[3]-p[2]));s.v1=s.gam+s.K1*s.s;s.rv=rv;s.rve=e;s.N=len(F);s.rms=np.std(rv-s.v1)
        s.R=np.where(np.isfinite(R)&(R>0),R,1);s.W=np.where(np.isfinite(F*R)&(R>0),1/R**2,0);s.F=np.where(s.W>0,F,0);s.W[:,(lam<847)|(lam>869)]=0
    def fit(s,sel=None,lr=10,l0=.1,W=None,v1=None,F=None):
        W=s.W if W is None else W;F=s.F if F is None else F;v1=s.v1 if v1 is None else v1;sel=list(range(s.N)) if sel is None else list(sel);A=[sh(v) for v in v1];nc=3*s.N;m=n+nc
        norm=np.ones_like(F);gi=np.zeros_like(F);reg=lr*D2.T@D2+l0*np.eye(n)
        for it in range(3):
            w=W*norm**2;N=np.zeros((m,m));b=np.zeros(m);N[:n,:n]+=reg;N[n:,n:]+=1e-6*np.eye(nc)
            for e in sel:
                i,f,ok=A[e];we=w[e]*ok;y=F[e]/norm[e]-1;X=leg*(1+gi[e])[:,None];sl=slice(n+3*e,n+3*e+3)
                for c,v in((i,1-f),(i+1,f)):
                    np.add.at(b,c,we*v*y)
                    for c2,v2 in((i,1-f),(i+1,f)): np.add.at(N,(c,c2),we*v*v2)
                    M=np.zeros((n,3));np.add.at(M,c,(we*v)[:,None]*X);N[:n,sl]+=M;N[sl,:n]+=M.T
                N[sl,sl]+=X.T@(X*we[:,None]);b[sl]+=X.T@(we*y)
            cf=cho_factor(N);sol=cho_solve(cf,b);z=sol[:n]
            if it<2:
                for e in sel: gi[e]=z[A[e][0]]*(1-A[e][1])+z[A[e][0]+1]*A[e][1];norm[e]*=1+leg@sol[n+3*e:n+3*e+3]
        s.sel,s.A,s.z,s.norm,s.gi,s.w,s.cf,s.sol,s.Fu=sel,A,z,norm,gi,w,cf,sol,F;return s
    def amp(s,tpl,K2=0,v0=None,v2=None):
        v0=s.gam if v0 is None else v0;h=np.zeros(n+3*s.N);HH=Hy=0
        for e in s.sel:
            i,f,ok=sh((v0-K2*s.s[e]) if v2 is None else v2[e]);H=(tpl[i]*(1-f)+tpl[i+1]*f)*ok;i,f,ok=s.A[e];we=s.w[e]*ok;X=leg*(1+s.gi[e])[:,None]
            np.add.at(h,i,we*(1-f)*H);np.add.at(h,i+1,we*f*H);h[n+3*e:n+3*e+3]=X.T@(we*H);HH+=(we*H*H).sum();Hy+=(we*H*(s.Fu[e]/s.norm[e]-1)).sum()
        q=cho_solve(s.cf,h);d=HH-h@q;return (Hy-h@s.sol)/d,d**-.5
