import glob,csv,sys
from fit import *
from multiprocessing import Pool
def scr(f):
    d=load(f)
    if len(d["t"])<25: return []
    d,X,s=prep(d);W=1/np.hypot(d["e"],s);r=d["w"]-X@lsq(X,d["w"],W);rng=np.random.default_rng(int(os.path.basename(f)[:-4])%2**32)
    k=r*W;return [scan(d,X,s,rng.permutation(k)/W)[2] for _ in range(5)]
if __name__=="__main__":
    with Pool(2) as p:
        for k in "BSD":
            fs=sorted(glob.glob(f"data/ep_{k}/*.vot"));R=[r for r in p.imap(run,fs,8) if r]
            w=csv.DictWriter(open(f"out/{k}.csv","w"),R[0].keys());w.writeheader();w.writerows(R)
            F=np.array([r["F"] for r in R]);print(k,"files",len(fs),"fitted",len(R),"F pct 50/90/99/99.8/max",np.percentile(F,[50,90,99,99.8,100]).round(1))
        S=np.concatenate(list(p.imap(scr,sorted(glob.glob("data/ep_D/*.vot")),8)));print("scrambled D",len(S),np.percentile(S,[50,90,99,99.8,100]).round(1));np.save("out/scr.npy",S)
