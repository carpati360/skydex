import json,subprocess,urllib.parse,sys
def mq(svc,par):
    r={"service":svc,"params":par,"format":"json","pagesize":2000,"page":1}
    o=subprocess.run(["curl","-s","-m","90","https://mast.stsci.edu/api/v0/invoke","--data-urlencode","request="+json.dumps(r)],capture_output=True,text=True).stdout
    try: return json.loads(o).get("data",[])
    except Exception: print(o[:300]);return []
if __name__=="__main__":
    for n,ra,de in(("TYC3135",294.9625559815615,38.352159195661805),("J2134",323.51807236116167,69.17309600608354)):
        for x in mq("Mast.Catalogs.Tic.Cone",{"ra":ra,"dec":de,"radius":.012}):
            if x.get("Tmag") and x["Tmag"]<16: print(n,"TIC",x["ID"],"Tmag",x["Tmag"],"GAIA",x.get("GAIA"),"KIC",x.get("KIC"),"sep\"",round(x["dstArcSec"],1))
        D=mq("Mast.Caom.Cone",{"ra":ra,"dec":de,"radius":.003})
        S={}
        for x in D:
            if x.get("dataproduct_type")=="timeseries": S.setdefault((x["obs_collection"],x["provenance_name"],x["t_exptime"]),[]).append((x["sequence_number"],x["obs_id"],x["obsid"],x["target_name"]))
        for k,v in sorted(S.items(),key=str): print(n,k,len(v),sorted({str(a[0]) for a in v}),v[0][1:])
