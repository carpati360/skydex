"""Independent check: does the Gaia radial velocity follow the orbit predicted from positions alone? One free scale c (dark companion: |c|=1)."""
from kep import *
import csv
I={r["source_id"]:r for r in csv.DictReader(open("data/tinfo.csv"))}
def pred(K,t):
    q,b=K["q"],K["b"];B,A,G,F=b[-4:];a=K["a0"];C2=max(a*a-A*A-B*B,0);H2=max(a*a-F*F-G*G,0);C=C2**.5;H=H2**.5*(-1 if -(A*F+B*G)<0 else 1)
    p,e,m0=np.exp(q[0]),q[1],q[2]
    def z(t):
        M=2*np.pi*t/p+m0;E=M+e*np.sin(M)
        for _ in range(60):E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
        return C*(np.cos(E)-e)+H*np.sqrt(1-e*e)*np.sin(E)
    return (z(t+1)-z(t-1))/2/K["plx"]*149597870.7/86400
def rv(i):
    T=Table.read(f"data/rv/{i}.vot",format="votable");g=lambda c:np.ma.filled(np.ma.asarray(T[c],dtype=float),np.nan)
    ok=np.array([bool(x) for x in T["rv_validity_flag"]])&np.isfinite(g("radial_velocity"))&np.isfinite(g("radial_velocity_error"))
    return g("obs_time_rv")[ok]-TREF,g("radial_velocity")[ok],g("radial_velocity_error")[ok]
def test(i,nh=2,out=True):
    d,X,s=prep(load(f"data/ep_targets/{i}.vot"));K=kep(d,X,scan(d,X,s)[1]);t,v,e=rv(i);r=I[i];P0=float(r["pf"] or r["p1_o"])
    def fit(o,P0=P0):
        A=[np.ones_like(t)]+[f(2*np.pi*k*t/P0) for k in range(1,nh+1) for f in(np.sin,np.cos)]+([] if o is None else [o]);A=np.column_stack(A)
        j=jit(A,v,e);return A,j
    A,j=fit(pred(K,t));W=1/np.hypot(e,j)
    def c2(A): b=lsq(A,v,W);return (((v-A@b)*W)**2).sum(),b,np.linalg.inv((A*W[:,None]).T@(A*W[:,None]))
    x1,b,c=c2(A);x0,_,_=c2(A[:,:-1])
    # control: same orbit shape at wrong start times
    ds=np.linspace(.15,.85,60)*K["P"];z=[]
    rng=np.random.default_rng(1)
    for _ in range(4000):
        o=rng.permutation(A[:,-1]);z.append(x0-c2(np.column_stack([A[:,:-1],o]))[0])
    if out: print(i,"N",len(t),"pred RV range %.1f km/s"%np.ptp(pred(K,np.linspace(t.min(),t.max(),400))),"median err %.1f jit %.1f"%(np.median(e),j),"scale c = %.2f +- %.2f"%(b[-1],c[-1,-1]**.5),"dchi2 %.1f"%(x0-x1),"chance p = %.4f"%((np.array(z)>=x0-x1).mean()),"puls amp %.1f"%np.hypot(b[1],b[2]))
    return dict(t=t,v=v-A[:,:-1]@b[:-1]+0,e=np.hypot(e,j),K=K,c=b[-1])
if __name__=="__main__":
    for i in ["2052128918706818944","2223973442129066112","6262626680572363648"]:
        for nh in(1,2,3) if i[:2]=="20" or i[:2]=="22" else (3,4,5): print("harmonics",nh,end=" ");test(i,nh)
