import csv
from rvtest import *
from scipy.optimize import brentq
from scipy.stats import chi2
for i in["2052128918706818944","2223973442129066112"]:
    d,X,s=prep(load(f"data/ep_targets/{i}.vot"));p=scan(d,X,s)[1];K=kep(d,X,p);W=1/np.hypot(d["e"],K["jit"])
    A=np.column_stack([X,col(d,K["P"],K["e"],K["q"][2])]);m=A@K["b"];rng=np.random.default_rng(5);S=[]
    for _ in range(40):
        e=dict(d);e["w"]=m+rng.normal(size=len(m))/W
        k=kep(e,X,K["P"]);S.append((k["P"],k["e"],k["a0"]/k["plx"],(k["a0"]/k["plx"])**3/(k["P"]/365.25)**2))
    S=np.array(S);M=lambda f,m1=.65:brentq(lambda x:x**3/(m1+x)**2-f,.01,10)
    m2=[M(f) for f in S[:,3]]
    print(i,"best P %.0f e %.2f a %.2f"%(K["P"],K["e"],K["a0"]/K["plx"]),"| 16-50-84%:",*[np.percentile(x,[16,50,84]).round(2) for x in(*S.T,m2)])
R=np.load("out/inject.npy");k=(R[:,0]>=2)&(R[:,1]>=2);c=R[k,8].mean();ok=set(open("out/rrl_ok.txt").read().split());fit={r["id"] for r in csv.DictReader(open("out/targets.csv"))};N=len(ok&fit)
print("completeness P 500-4000 d, M2>=0.4:",c,k.sum(),"genuine RRL fitted",N)
for n in(0,2,4): print(n,"detections -> rate %.2f%%, 95%% upper %.2f%%"%(100*n/N/c,100*chi2.ppf(.95,2*(n+1))/2/N/c))
