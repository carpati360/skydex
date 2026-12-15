import subprocess,os
from mast import mq
for n,ra,de,t in(("TYC3135",294.9625559815615,38.352159195661805,"138887802"),("J2134",323.51807236116167,69.17309600608354,"321913004")):
    for x in mq("Mast.Caom.Cone",{"ra":ra,"dec":de,"radius":.003}):
        if x.get("dataproduct_type")=="timeseries" and x["provenance_name"]=="QLP" and x["target_name"]==t:
            for p in mq("Mast.Caom.Products",{"obsid":x["obsid"]}):
                u=p["dataURI"]
                if u.endswith("llc.fits"):
                    f=f"data/lc/{n}_{int(x['sequence_number']):03d}.fits"
                    if os.path.exists(f): continue
                    r=subprocess.run(["curl","-sL","-m","120","-o",f,"-w","%{http_code} %{size_download} %{url_effective}","https://mast.stsci.edu/api/v0.1/Download/file?uri="+u],capture_output=True,text=True).stdout;print(f,r[:120])
                    if open(f,"rb").read(6)!=b"SIMPLE": os.remove(f)
