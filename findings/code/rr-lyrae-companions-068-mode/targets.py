import glob,csv,json
from kep import *
from multiprocessing import Pool
THR=float(open("out/thr.txt").read())
if __name__=="__main__":
    fs=sorted(glob.glob("data/ep_targets/*.vot"))
    with Pool(2) as p: R0=list(p.imap(run,fs,8))
    R=[r for r in R0 if r];w=csv.DictWriter(open("out/targets.csv","w"),R[0].keys());w.writeheader();w.writerows(R)
    F=np.array([r["F"] for r in R]);print("files",len(fs),"fitted",len(R),"dropped",[os.path.basename(f)[:-4] for f,r in zip(fs,R0) if not r])
    print("F pct 50/90/99/max",np.percentile(F,[50,90,99,100]).round(1),"above",(F>THR).sum())
    for r in sorted(R,key=lambda r:-r["F"])[:40]:
        d,X,s=prep(load(f"data/ep_targets/{r['id']}.vot"));a,b,h=vet(d,X,s,r["P"],min(THR,r["F"]*.5) if r["F"]<THR else THR)
        al=abs(r["P"]-182.6)<5 or 345<=r["P"]<=386
        print(r["id"],"F %.1f P %.0f a0 %.2f plx %.2f jit %.2f n %d | fov %s %s scan %s alias %s"%(r["F"],r["P"],r["a0"],r["plx"],r["jit"],r["n"],a,np.round(h),b,al),"<== DETECTION" if r["F"]>THR and a and b and not al else "")
