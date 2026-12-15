"""Pulsation timing (Gaia G 2014-2020, TESS QLP 2019-2024) against the light-travel delay predicted by the position orbit."""
import glob,re,csv,sys
from astropy.io import fits
from rvtest import *
S={"TYC3135":("2052128918706818944",),"J2134":("2223973442129066112",)}
def harm(t,P,n=4): return np.column_stack([f(2*np.pi*k*t/P) for k in range(1,n+1) for f in(np.cos,np.sin)])
def ph(t,m,P,trend=0):
    x=(t-t.mean())/max(np.ptp(t)/2,1e-9);A=np.column_stack([harm(t,P)]+[x**k for k in range(trend+1)])
    b=np.linalg.lstsq(A,m,rcond=None)[0];return np.arctan2(b[1],b[0])/(2*np.pi),np.hypot(b[0],b[1]),(m-A@b).std()
def delay(K,t):
    q,b=K["q"],K["b"];B,A,G,F=b[-4:];a=K["a0"];C=max(a*a-A*A-B*B,0)**.5;H=max(a*a-F*F-G*G,0)**.5*(-1 if -(A*F+B*G)<0 else 1)
    M=2*np.pi*t/np.exp(q[0])+q[2];E=M+q[1]*np.sin(M)
    for _ in range(80):E-=(E-q[1]*np.sin(E)-M)/(1-q[1]*np.cos(E))
    return (C*(np.cos(E)-q[1])+H*np.sqrt(1-q[1]**2)*np.sin(E))/K["plx"]*499.005
def times(n):
    i=S[n][0];P=float(I[i]["p1_o"]);R=[]
    H=Table.read(f"data/ph_targets/{i}.vot",format="votable");g=lambda c:np.ma.filled(np.ma.asarray(H[c],float),np.nan)
    t,m=g("g_obs_time")-TREF,g("g_mag");k=np.isfinite(t*m);t,m=t[k],m[k]
    # Gaia: shape from the whole set, phase shift per ~year (too few points for free harmonics)
    A=np.column_stack([np.ones_like(t),harm(t,P,3)]);b=np.linalg.lstsq(A,m,rcond=None)[0];r=m-A@b;ok=abs(r)<4*1.4826*np.median(abs(r));t,m=t[ok],m[ok];A=A[ok];b=np.linalg.lstsq(A,m,rcond=None)[0]
    f0=np.arctan2(b[2],b[1])/(2*np.pi);dm=lambda t:(np.column_stack([np.ones_like(t),harm(t+1e-4,P,3)])@b-np.column_stack([np.ones_like(t),harm(t-1e-4,P,3)])@b)/2e-4
    for e in np.array_split(np.argsort(t),5):
        D=np.column_stack([np.ones(len(e)),-dm(t[e])]);y=m[e]-A[e]@b;c=np.linalg.lstsq(D,y,rcond=None)[0];s=(y-D@c).std(ddof=2);R.append((t[e].mean(),(f0*P+c[1])*86400,s*np.linalg.inv(D.T@D)[1,1]**.5*86400,0,"Gaia"))
    for f in sorted(glob.glob(f"data/lc/{n}_*.fits")):
        d=fits.open(f)[1].data;T,F=d["TIME"].astype(float)-936.875,d["SAP_FLUX"].astype(float);k=np.isfinite(T*F)&(d["QUALITY"]==0)&(F>0);T,F=T[k],-2.5*np.log10(F[k])
        w=[]
        for a in np.arange(T.min(),T.max(),2.):
            j=(T>=a)&(T<a+2)
            if j.sum()<40 or np.ptp(T[j])<1.4: continue
            p,am,s=ph(T[j],F[j],P,3);w.append((T[j].mean(),p,am))
        w=np.array(w)
        if len(w)<4: print("skip",f,len(w));continue
        p=w[:,1];p=p-np.round(p-p[0]);md=np.median(p);q=abs(p-md)<5*1.4826*np.median(abs(p-md))+1e-9;p=p[q];R.append((w[q,0].mean(),p.mean()*P*86400,max(p.std(ddof=1)/len(p)**.5*P*86400,3.),1,"TESS s"+f[-8:-5]))
    R.sort();x=np.array([r[1] for r in R]);W=P*86400
    for j in range(1,len(x)): x[j]-=np.round((x[j]-x[j-1])/W)*W
    return i,P,np.array([r[0] for r in R]),x,np.array([r[2] for r in R]),np.array([r[3] for r in R]),[r[4] for r in R]
if __name__=="__main__":
    for n in S:
        i,P,t,x,e,tess,lab=times(n);d,X,s=prep(load(f"data/ep_targets/{i}.vot"));K=kep(d,X,scan(d,X,s)[1]);D=delay(K,t)
        y=t/1000;B=np.column_stack([np.ones_like(y),y,1-tess])
        def fit(A,floor):
            W=1/np.hypot(e,floor);b=np.linalg.lstsq(A*W[:,None],x*W,rcond=None)[0];return ((x-A@b)*W)@((x-A@b)*W),b,np.linalg.inv((A*W[:,None]).T@(A*W[:,None]))
        print("==",n,"P_puls",P,"P_orb %.0f"%K["P"],"predicted delay range %.0f s"%np.ptp(D))
        r=x-B@fit(B,0)[1];r2=x-np.column_stack([B,D])@fit(np.column_stack([B,D]),0)[1]
        for a in zip(lab,t,r,e,D,r2): print("  %-9s t %6.0f O-C(linear) %7.1f +- %5.1f  pred delay %7.1f  resid with orbit %7.1f"%a)
        for floor in(0,10,30):
            c0=fit(B,floor)[0];c1,b,c=fit(np.column_stack([B,D]),floor);c2,bq,_=fit(np.column_stack([B,y*y]),floor);c3,b3,cc=fit(np.column_stack([B,y*y,D]),floor)
            print("  floor %2d s: chi2 linear %.1f (N=%d) | +orbit %.1f scale c=%.2f+-%.2f | +quadratic %.1f | both %.1f c=%.2f+-%.2f"%(floor,c0,len(t),c1,b[-1],c[-1,-1]**.5,c2,c3,b3[-1],cc[-1,-1]**.5))
        np.savez(f"out/timing_{n}.npz",t=t,x=x,e=e,tess=tess,D=D)
