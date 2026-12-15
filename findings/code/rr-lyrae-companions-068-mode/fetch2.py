import csv,os,sys,subprocess,time
from concurrent.futures import ThreadPoolExecutor
def one(a):
    k,i=a;f=f"data/ph_{k}/{i}.vot"
    if os.path.exists(f): return 1
    for n in range(4):
        subprocess.run(["curl","-s","-m","150","-o",f+".part",f"https://gea.esac.esa.int/data-server/data?RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_PHOTOMETRY&ID=Gaia+DR4+{i}&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=votable"])
        try: b=open(f+".part","rb").read()
        except OSError: b=b""
        if b"<STREAM" in b and b.rstrip().endswith(b"</VOTABLE>"): os.rename(f+".part",f);return 1
        time.sleep(10*(n+1))
    open("data/failed_ph.txt","a").write(f"{k},{i},{b[:80]!r}\n");return 0
J=[]
for s in sys.argv[1:]:
    k,n=s.split(":");os.makedirs(f"data/ph_{k}",exist_ok=True)
    J.append([(k,r["source_id"]) for r in csv.DictReader(open(f"data/{k}.csv"))][:int(n)])
Q=[x for g in J for x in g]
import random;random.Random(1).shuffle(Q)
with ThreadPoolExecutor(6) as p:
    for n,_ in enumerate(p.map(one,Q),1):
        if n%40==0: print(n,len(Q),time.strftime("%H:%M"),flush=True)
print("done")
