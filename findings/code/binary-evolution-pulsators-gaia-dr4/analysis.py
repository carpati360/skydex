"""Recompute every number in the entry from the tables next to this file (numpy, scipy; no downloads; about a minute)."""
import csv,os
import numpy as np
from scipy.optimize import least_squares,brentq
H=os.path.dirname(os.path.abspath(__file__));rd=lambda n:list(csv.DictReader(open(os.path.join(H,n))))
S1,S2="417906781837888896","5535693054726123136";NAME={S1:"star 1",S2:"star 2 (TYC 7654-3854-1)"};P0={S1:12.089,S2:20.242}
V=rd("velocities.csv");PP={r["gaia_dr4_id"]:float(r["puls_period_d"]) for r in V};C=299792.458
def rv(i): a=np.array([[float(r[k]) for k in("days_from_j2017p5","rv_kms","rv_err_kms")] for r in V if r["gaia_dr4_id"]==i]);return a.T
def puls(t,P,n=2): return np.column_stack([np.ones_like(t)]+[g(2*np.pi*k*t/P) for k in range(1,n+1) for g in(np.sin,np.cos)])
def wls(A,y,w): b=np.linalg.lstsq(A*w[:,None],y*w,rcond=None)[0];return b,(((y-A@b)*w)**2).sum()
def jitter(A,y,e,extra=0):
    dof=len(y)-A.shape[1]-extra
    if wls(A,y,1/e)[1]<=dof: return 0.
    return brentq(lambda s:wls(A,y,1/np.hypot(e,s))[1]-dof,0,500)
FR=np.arange(1/300,1/1.5,1/1900/6)
def search(i,nshuf=0):
    t,v,e=rv(i);B=puls(t,PP[i]);s=jitter(B,v,e);w=1/np.hypot(e,s);Q,_=np.linalg.qr(B*w[:,None]);ph=2*np.pi*FR[:,None]*t
    O=np.stack([np.cos(ph)*w,np.sin(ph)*w],2);O=O-np.einsum("nk,pkj->pnj",Q,np.einsum("nk,pnj->pkj",Q,O));M=np.einsum("pni,pnj->pij",O,O);M+=1e-9*np.trace(M,axis1=1,axis2=2)[:,None,None]*np.eye(2);M=np.linalg.inv(M);dof=len(v)-B.shape[1]-2
    def F(y): r=y*w;r=r-Q@(Q.T@r);z=np.einsum("pni,n->pi",O,r);d=np.einsum("pi,pij,pj->p",z,M,z);return d/2/np.maximum(r@r-d,1e-12)*dof
    f=F(v);b,_=wls(B,v,w);r=(v-B@b)*w;g=np.random.default_rng(11);return 1/FR[f.argmax()],f.max(),np.array([F(B@b+g.permutation(r)/w).max() for _ in range(nshuf)]),len(t)
def nu(t,q):
    M=2*np.pi*t/q[0]+q[2];E=M+q[1]*np.sin(M)
    for _ in range(80):E=E-(E-q[1]*np.sin(E)-M)/(1-q[1]*np.cos(E))
    return 2*np.arctan2(np.sqrt(1+q[1])*np.sin(E/2),np.sqrt(1-q[1])*np.cos(E/2))
def orbit(i):
    t,v,e=rv(i);B=puls(t,PP[i]);A=lambda q:np.column_stack([B,np.cos(nu(t,q)),np.sin(nu(t,q))]);s=0.
    for _ in range(8):
        w=1/np.hypot(e,s);best=min((least_squares(lambda q:(v-A(q)@wls(A(q),v,w)[0])*w,[P0[i],ec,m],bounds=([P0[i]*.99,0,-10],[P0[i]*1.01,.9,17]),x_scale=[P0[i]*1e-4,.05,.3]) for ec in(.05,.3) for m in np.arange(0,6.3,.9)),key=lambda z:z.cost);q=best.x
        n=jitter(A(q),v,e,3)
        if abs(n-s)<1e-3: break
        s=n
    b,c2=wls(A(q),v,w);cq=np.linalg.inv(best.jac.T@best.jac)**1 if True else 0;cb=np.linalg.inv((A(q)*w[:,None]).T@(A(q)*w[:,None]));K=np.hypot(*b[-2:]);u=b[-2:]/K
    return dict(P=q[0],sP=cq[0,0]**.5,e=q[1],se=cq[1,1]**.5,K=K,sK=(u@cb[-2:,-2:]@u)**.5,gam=b[0]+q[1]*b[-2],puls=np.hypot(b[1],b[2]),jit=s,n=len(t),q=q,b=b,t=t,v=v,err=e,B=B)
def curve(o,t): x=nu(t,o["q"]);return o["b"][-2]*np.cos(x)+o["b"][-1]*np.sin(x)
fm=lambda P,K,e:1.0361e-7*P*K**3*(1-e*e)**1.5
m2=lambda f,m:brentq(lambda x:x**3/(m+x)**2-f,1e-3,50)
def delay(o,t):
    """light-travel delay (s) of the pulsator from the velocity orbit alone"""
    g=np.linspace(0,o["P"],6001);v=curve(o,g)+o["q"][1]*o["b"][-2];z=np.concatenate([[0],np.cumsum((v[1:]+v[:-1])/2*np.diff(g)*86400)])/C;z-=np.linspace(0,1,len(z))*z[-1];return np.interp(np.mod(t,o["P"]),g,z-z.mean())
def timing(i,o):
    R=np.array([[float(r[k]) for k in("sector","days_from_j2017p5","pulsation_phase_s")] for r in rd("tess_timing.csv") if r["gaia_dr4_id"]==i]);s,t,y=R.T;W=PP[i]*86400;B=[]
    for a in np.unique(s): k=s==a;y[k]-=np.round((y[k]-np.median(y[k]))/W)*W;B+=[k*1.,k*(t-t[k].mean())]
    B=np.column_stack(B);D=delay(o,t);k=np.ones(len(t),bool)
    for _ in range(3): A=np.column_stack([B,D]);b=np.linalg.lstsq(A[k],y[k],rcond=None)[0];r=y-A@b;k=abs(r)<4*1.4826*np.median(abs(r[k]))
    A=A[k];b=np.linalg.lstsq(A,y[k],rcond=None)[0];r=y[k]-A@b;s1=r.std(ddof=A.shape[1]);r0=y[k]-B[k]@np.linalg.lstsq(B[k],y[k],rcond=None)[0]
    return dict(c=b[-1],sc=s1*np.linalg.inv(A.T@A)[-1,-1]**.5,n=k.sum(),semi=np.ptp(D)/2,before=r0.std(),after=r.std(),t=t[k],y=r+b[-1]*D[k],s=s1,sectors=sorted({int(a) for a in s}))
def position(i,o):
    """Along-scan positions: null = position, motion, parallax, colour and variability terms; orbit = 4 more terms at a fixed period"""
    R=np.array([[float(x) for k,x in r.items() if k!="gaia_dr4_id"] for r in rd("positions.csv") if r["gaia_dr4_id"]==i]);R=R[np.argsort(R[:,0])]
    def null(R): t,w,e,h,pf,cf,g,_=R.T;s,c=np.sin(h),np.cos(h);y=t/365.25;L=10**(-.4*(g-np.median(g)));q=L.mean()/L-1;return np.column_stack([s,c,y*s,y*c,pf,cf*(g-g.mean()),q*s,q*c])
    X=null(R);s=jitter(X,R[:,1],R[:,2]);r=R[:,1]-X@wls(X,R[:,1],1/np.hypot(R[:,2],s))[0];R=R[abs(r-np.median(r))<5*1.4826*np.median(abs(r-np.median(r)))]
    X=null(R);t,y,e,h=R[:,0],R[:,1],R[:,2],R[:,3];w=1/np.hypot(e,jitter(X,y,e));c0=wls(X,y,w)[1]
    def F(P): a=2*np.pi*t/P;A=np.column_stack([X]+[g(a)*k for g in(np.cos,np.sin) for k in(np.sin(h),np.cos(h))]);b,c=wls(A,y,w);return (c0-c)/4/c*(len(y)-A.shape[1]),b[-4:],b[4]
    per=1/np.linspace(1/40,1/5,2000);f=np.array([F(p)[0] for p in per]);f1,b,_=F(o["P"]);B_,A_,G_,F_=b;u=(b@b)/2;d=A_*G_-B_*F_
    return dict(f=f1,best=per[f.argmax()],fmax=f.max(),p99=np.percentile(f,99),wob=np.sqrt(u+np.sqrt(max(u*u-d*d,0))),n=len(t),rank=(f>=f1).mean())
def fundamental():
    R=rd("brightness_rrab.csv");g=lambda k:np.array([float(r[k]) if r[k] else np.nan for r in R]);x=np.log10(g("puls_period_d"))+.5;W=g("g_mag")-1.9*g("bp_rp")+5*np.log10(g("parallax_mas")/100);k=np.isfinite(x*W)
    for _ in range(30): c=np.polyfit(x[k],W[k],1);d=W-np.polyval(c,x);s=1.4826*np.median(abs(d[k]-np.median(d[k])));k=abs(d)<3*s
    return c,s,k.sum(),g("puls_period_d"),W
def roche(m1,m,P): a=((m1+m)*(P/365.25)**2)**(1/3)*215.03;q=m1/m;return a,a*.49*q**(2/3)/(.6*q**(2/3)+np.log(1+q**(1/3)))
def brightness():
    R=rd("brightness.csv");g=lambda k:np.array([float(r[k]) if r[k] else np.nan for r in R]);x=np.log10(g("puls_period_d"))+.5;W=g("g_mag")-1.9*g("bp_rp")+5*np.log10(g("parallax_mas")/100);m=g("mode068");ep=5/np.log(10)*g("parallax_err_mas")/g("parallax_mas");k=m==0
    for _ in range(30): c=np.polyfit(x[k],W[k],1);d=W-np.polyval(c,x);s=1.4826*np.median(abs(d[k]-np.median(d[k])));k=(m==0)&(abs(d)<3*s)
    return dict(W=W,id=[r["gaia_dr4_id"] for r in R],x=x,d=d,s=np.hypot(s,ep),m=m,c=c,scat=s,n=k.sum(),r21=g("r21_g"),amp=g("bp_over_rp_amplitude"),P=g("puls_period_d"))
def delta_scuti():
    # Rival: an ordinary ~2 Msun delta Scuti star. Fundamental-mode line from arXiv:2610.40656, M_G = -3.041 log10 P - 1.542, fitted there only for 0.016-0.16 d (scatter 0.25 mag), so extrapolated by a factor 2 in period.
    # Second test without that line: size from the pulsation density (Q = 0.033 d, fundamental mode, 2 Msun), coolest temperature the observed colour allows.
    R={r["gaia_dr4_id"]:r for r in rd("brightness.csv")}
    for i in(S1,S2):
        r=R[i];M=float(r["g_mag"])+5*np.log10(float(r["parallax_mas"])/100);L=-3.041*np.log10(float(r["puls_period_d"]))-1.542;c=float(r["bp_rp"])
        T={S1:7000,S2:7700}[i];rad=(2*(float(r["puls_period_d"])/.033)**2)**(1/3);B=4.74-2.5*np.log10(rad**2*(T/5772)**4)
        print("  density test",NAME[i],": a 2 Msun star would have %.1f Rsun and magnitude %.2f or brighter; observed star is at least %.2f mag fainter"%(rad,B,M-B))
        print("  delta Scuti test",NAME[i],": M_G %.2f without dust correction, delta Scuti line %.2f, too faint by %.2f mag; dust hiding that would need a true BP-RP of %.2f (observed %.2f)"%(M,L,M-L,c-(M-L)/1.9,c))
if __name__=="__main__":
    delta_scuti()
    Z=brightness();print("RR Lyrae (RRc) line: scatter %.3f mag from %d stars without the 0.68 signal; 0.68 stars %d of %d classified"%(Z["scat"],Z["n"],(Z["m"]==1).sum(),np.isfinite(Z["m"]).sum()))
    pred=2.5*.56/.822*np.log10(.65/np.array([.25,.20]));print("predicted faintness of a stripped star: %.2f mag (0.25 Msun), %.2f mag (0.20 Msun)"%tuple(pred))
    for a,d,s,m in sorted(zip(Z["id"],Z["d"],Z["s"],Z["m"]),key=lambda z:z[1]):
        if m==1: print("   0.68 star",a,"offset %+.2f +- %.2f mag, distance from prediction %.1f sigma"%(d,s,(pred[0]-d)/s))
    FU=fundamental();x0=np.log10(.335)+.5;print("at 0.335 d the fundamental line (scatter %.3f, %d stars) lies %.2f mag below the first-overtone line; a 0.25 Msun star would be %.2f mag below its own line in the fundamental mode"%(FU[1],FU[2],np.polyval(FU[0],x0)-np.polyval(Z["c"],x0),2.5*.58/.860*np.log10(.65/.25)))
    fa=[(search(i)[1],i) for i in {r["gaia_dr4_id"] for r in V if r["role"]=="faint"} if len(rv(i)[0])>=12];print("other faint RRc searched %d, highest orbit score %.1f"%(len(fa),max(fa)[0]))
    cm=[(search(i)[1],i) for i in {r["gaia_dr4_id"] for r in V if r["role"]=="comparison"} if len(rv(i)[0])>=12];print("comparison stars %d, highest orbit score %.1f"%(len(cm),max(cm)[0]))
    g=np.random.default_rng(4)
    for i in(S1,S2):
        o=orbit(i);T=timing(i,o);X=position(i,o);p,F,sh,n=search(i,1000);k=Z["id"].index(i)
        print("==",NAME[i],i);print("  blind velocity search: P %.3f d, F %.1f (shuffles max %.1f), %d visits"%(p,F,sh.max(),n))
        print("  orbit: P %.4f +- %.4f d, K %.1f +- %.1f km/s, e %.2f +- %.2f, systemic %.1f, pulsation semi-amplitude %.1f, extra scatter %.1f km/s, f(M) %.3f Msun"%(o["P"],o["sP"],o["K"],o["sK"],o["e"],o["se"],o["gam"],o["puls"],o["jit"],fm(o["P"],o["K"],o["e"])))
        tt=np.linspace(0,o["P"],20001);print("  epoch of greatest recession: JD %.2f (TCB)"%(2457936.875+tt[curve(o,tt).argmax()]))
        print("  positions (%d transits): F %.1f at the orbit period, 99%% level %.1f; highest of 5-40 d at %.3f d (F %.1f); wobble %.3f mas; share of periods as good %.4f"%(X["n"],X["f"],X["p99"],X["best"],X["fmax"],X["wob"],X["rank"]))
        print("  TESS timing sectors %s: expected +-%.0f s, measured/expected %.2f +- %.2f, scatter %.0f -> %.0f s, %d points"%(T["sectors"],T["semi"],T["c"],T["sc"],T["before"],T["after"],T["n"]))
        c,sf,nf,_,_=FU;off=Z["W"][k]-np.polyval(c,Z["x"][k])
        print("  brightness: %+.2f +- %.2f mag from the first-overtone line, %+.2f +- %.2f mag from the fundamental line (%d stars); R21 %.2f, BP/RP amplitude %.2f, share of RRc as extreme %.3f"%(Z["d"][k],Z["s"][k],off,sf,nf,Z["r21"][k],Z["amp"][k],np.mean((Z["r21"]>=Z["r21"][k])&(Z["amp"]<=Z["amp"][k]))))
        fM=fm(o["P"],o["K"],o["e"]) if i==S1 else fm(20.2422,55.84,.195)
        for m1 in(.25,.5,.65): x=m2(fM,m1);print("  if the pulsator has %.2f Msun: companion at least %.2f Msun, separation %.0f, pulsator's Roche limit %.1f Rsun"%((m1,x)+roche(m1,x,o["P"])))
    print("star 2 masses use the DR4 catalogue orbit (P 20.2422 d, K 55.84 km/s, e 0.195), f(M) = %.3f Msun"%fm(20.2422,55.84,.195))
