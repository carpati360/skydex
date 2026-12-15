"""Extra-mode test: share of RRc targets with the 0.68 signal, off-band controls, and whether those stars wobble more."""
import glob,csv,sys,warnings;warnings.filterwarnings("ignore")
import numpy as np
from astropy.io import fits
from scipy.stats import mannwhitneyu
from multiprocessing import Pool
BANDS={"0.68":(.675,.700),"c1":(.575,.600),"c2":(.625,.650),"c3":(.725,.750),"c4":(.775,.800)}
def sector(f,P):
    d=fits.open(f)[1].data;T,F=d["TIME"].astype(float),d["SAP_FLUX"].astype(float);k=np.isfinite(T*F)&(d["QUALITY"]==0)&(F>0);T,F=T[k],F[k]
    if len(T)<300: return None
    F=F/np.median(F);r=np.full(len(T),np.nan);amp=[]
    for a in np.arange(T.min(),T.max(),3.):
        j=(T>=a)&(T<a+3)
        if j.sum()<60 or np.ptp(T[j])<1.5: continue
        y=(T[j]-T[j].mean())/1.5;A=np.column_stack([g(2*np.pi*m*T[j]/P) for m in range(1,6) for g in(np.cos,np.sin)]+[y**m for m in range(4)])
        b=np.linalg.lstsq(A,F[j],rcond=None)[0];r[j]=F[j]-A@b;amp.append(np.hypot(b[0],b[1]))
    g=np.isfinite(r)
    if g.sum()<300: return None
    g[g]=abs(r[g])<5*1.4826*np.median(abs(r[g]));T,r=T[g],r[g];f1=1/P;fr=np.arange(.55*f1,.85*f1,.004)
    z=np.array([abs(np.exp(-2j*np.pi*u*T)@r)*2/len(T) for u in fr]);q=fr/f1;o={}
    for n,(a,b) in BANDS.items():
        i=(q>=a)&(q<=b);m=np.median(z[~i]);j=z[i].argmax();o[n]=(z[i][j]/m,fr[i][j],z[i][j]*1e3)
    return o,np.median(amp)
def star(r):
    P=float(r["p1_o"]);S=[s for s in(sector(f,P) for f in sorted(glob.glob(f"data/rrc/{r['source_id']}_*.fits"))) if s]
    if not S: return None
    o={"id":r["source_id"],"P":P,"G":float(r["phot_g_mean_mag"]),"nsec":len(S)}
    for n in BANDS:
        h=[s[0][n] for s in S if s[0][n][0]>=5];ok=False
        if len(S)==1: ok=len(h)==1
        else:
            fq=sorted(x[1] for x in h);ok=any(b-a<=.03 for a,b in zip(fq,fq[1:]))
        o[n]=int(ok);o[n+"_S"]=round(float(np.median([s[0][n][0] for s in S])),2)
        if n=="0.68": o["ratio"]=round(float(np.median([x[1] for x in h])*P),4) if h else "";o["amp_ppt"]=round(float(np.median([x[2] for x in h])),2) if h else ""
    return o
if __name__=="__main__":
    R=list(csv.DictReader(open("data/rrc.csv")))
    with Pool(2) as p: O=[x for x in p.imap(star,R) if x]
    F={r["id"]:float(r["F"]) for r in csv.DictReader(open("out/targets.csv"))};C=("2052128918706818944","2223973442129066112")
    for o in O:o["F"]=round(F[o["id"]],2)
    w=csv.DictWriter(open("out/mode68.csv","w"),O[0].keys());w.writeheader();w.writerows(O);N=len(O)
    print("RRc",len(R),"with usable TESS",N,{n:sum(o[n] for o in O) for n in BANDS})
    k=sum(o["0.68"] for o in O);print("companion stars:",[(o["id"],o["0.68"],o["0.68_S"],o["ratio"],o["nsec"]) for o in O if o["id"] in C])
    print("chance both: %.4f"%(k/N*(k-1)/(N-1)))
    a=[o["F"] for o in O if o["0.68"] and o["id"] not in C];b=[o["F"] for o in O if not o["0.68"]]
    print("F with signal",len(a),np.percentile(a,[25,50,75,100]).round(1),"without",len(b),np.percentile(b,[25,50,75,100]).round(1),"p=%.3f"%mannwhitneyu(a,b,alternative="greater").pvalue)
    for o in sorted(O,key=lambda o:-o["F"])[:14]: print(o)
