import glob,sys,csv
from fit import *
from multiprocessing import Pool
plx=np.array([float(r["parallax"]) for r in csv.DictReader(open("data/targets.csv"))])
THR=float(open('out/thr.txt').read())
PB=[(100,200),(200,500),(500,1000),(1000,2000),(2000,4000)];MB=[0.1,0.2,0.4,0.6,1.0]
def orbit(t,th,Pd,e,a,rng):
    ci=rng.uniform(-1,1);o,O,m0=rng.uniform(0,2*np.pi,3)
    A=a*(np.cos(o)*np.cos(O)-np.sin(o)*np.sin(O)*ci);B=a*(np.cos(o)*np.sin(O)+np.sin(o)*np.cos(O)*ci)
    Fq=-a*(np.sin(o)*np.cos(O)+np.cos(o)*np.sin(O)*ci);G=-a*(np.sin(o)*np.sin(O)-np.cos(o)*np.cos(O)*ci)
    M=2*np.pi*t/Pd+m0;E=M+e*np.sin(M)
    for _ in range(40): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    X,Y=np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E)
    return (B*X+G*Y)*np.sin(th)+(A*X+F_(Fq)*Y)*np.cos(th)
F_=lambda x:x
def job(a):
    f,ip,im,seed=a;rng=np.random.default_rng(seed);d=load(f)
    if len(d["t"])<25: return None
    Pd=np.exp(rng.uniform(*np.log(PB[ip])));e=rng.uniform(0,.6);m2=MB[im];m1=.65;pl=rng.choice(plx)
    aau=((m1+m2)*(Pd/365.25)**2)**(1/3)*m2/(m1+m2)
    d=dict(d);d["w"]=d["w"]+orbit(d["t"],d["th"],Pd,e,aau*pl,rng)
    d,X,s=prep(d);_,p,fm,x=scan(d,X,s);ok=fm>THR and not(abs(p-182.6)<5 or 345<=p<=386)
    if ok: ok=all(vet(d,X,s,p,THR)[:2])
    return ip,im,Pd,p,fm,aau*pl,e,a0(x),ok
if __name__=="__main__":
    fs=sorted(glob.glob("data/ep_D/*.vot"));rng=np.random.default_rng(7)
    J=[(fs[rng.integers(len(fs))],i,m,int(rng.integers(2**31))) for i in range(5) for m in range(5) for _ in range(int(sys.argv[1]))]
    with Pool(2) as p: R=[r for r in p.imap(job,J,20) if r]
    np.save("out/inject.npy",np.array(R));print(len(R))
