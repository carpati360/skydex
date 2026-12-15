import csv,os,subprocess
from concurrent.futures import ThreadPoolExecutor
from mast import mq
os.makedirs("data/rrc",exist_ok=True)
def go(r):
    i=r["source_id"];X=[]
    if os.path.exists(f"data/rrc/{i}.done"): return 1
    try:
        for x in mq("Mast.Caom.Cone",{"ra":float(r["ra"]),"dec":float(r["dec"]),"radius":.0025}):
            if x.get("dataproduct_type")=="timeseries" and x["provenance_name"]=="QLP": X.append((x["distance"] or 0,-int(x["sequence_number"]),x["obsid"],x["target_name"]))
        if not X: open(f"data/rrc/{i}.done","w").write("none");return 0
        tn={}
        for d,s,o,t in X: tn.setdefault(t,[]).append((s,o,d))
        t=min(tn,key=lambda k:min(a[2] for a in tn[k]));n=0
        for s,o,_ in sorted(tn[t]):
            if n==3: break
            for p in mq("Mast.Caom.Products",{"obsid":o}):
                if p["dataURI"].endswith("llc.fits"):
                    f=f"data/rrc/{i}_{-s:03d}.fits"
                    subprocess.run(["curl","-sL","-m","150","-o",f,"https://mast.stsci.edu/api/v0.1/Download/file?uri="+p["dataURI"]])
                    if os.path.exists(f) and open(f,"rb").read(6)==b"SIMPLE": n+=1
                    elif os.path.exists(f): os.remove(f)
        open(f"data/rrc/{i}.done","w").write(f"{t} {len(tn)} {n}");return n
    except Exception as e: print(i,repr(e)[:100],flush=True);return -1
R=list(csv.DictReader(open("data/rrc.csv")))
with ThreadPoolExecutor(6) as p:
    for k,n in enumerate(p.map(go,R),1):
        if k%20==0: print(k,len(R),flush=True)
print("done")
