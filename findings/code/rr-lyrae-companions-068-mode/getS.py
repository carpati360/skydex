import subprocess,csv,io,random
from tap import run,C
random.seed(20261215)
import math
def sync(q):
    r=subprocess.run(["curl","-s","-m","100","-G","https://gea.esac.esa.int/tap-server/tap/sync"]+sum([["--data-urlencode",k+"="+v] for k,v in dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q).items()],[]),capture_output=True,text=True).stdout
    return list(csv.DictReader(io.StringIO(r))) if r.startswith("source_id") else None
R=[];fail=0
while len(R)<750:
    ra=random.uniform(0,360);de=math.degrees(math.asin(random.uniform(-1,1)))
    x=sync(f"SELECT TOP 20 {C} FROM gaiadr4.gaia_source AS g WHERE 1=CONTAINS(POINT(g.ra,g.dec),CIRCLE({ra:.4f},{de:.4f},1.0)) AND g.phot_g_mean_mag BETWEEN 10 AND 13 AND g.parallax BETWEEN 0.5 AND 2 AND g.bp_rp BETWEEN 0.3 AND 1.0")
    if x is None: fail+=1;print("fail",fail);
    else: R+=x
    if fail>8: break
print(len(R))
ids=[r["source_id"] for r in R];bad=set()
for t in("nss_two_body_orbit","nss_acceleration_astro","vari_summary"):
    run(f"SELECT source_id FROM gaiadr4.{t} WHERE source_id IN ({','.join(ids)})",f"data/S_{t}.csv")
    b={r["source_id"] for r in csv.DictReader(open(f"data/S_{t}.csv"))};bad|=b
R=[r for r in R if r["source_id"] not in bad][:500]
w=csv.DictWriter(open("data/S.csv","w"),R[0].keys());w.writeheader();w.writerows(R);print("S final",len(R))
