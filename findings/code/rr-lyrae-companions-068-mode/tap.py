import subprocess,time,re,sys
B="https://gea.esac.esa.int/tap-server/tap/async"
def run(Q,out):
    o=subprocess.run(["curl","-s","-i","-m","60",B]+sum([["--data-urlencode",k+"="+v] for k,v in dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",PHASE="RUN",QUERY=Q).items()],[]),capture_output=True,text=True).stdout
    u=re.search(r"(?im)^location:\s*(\S+)",o)[1]
    for _ in range(60):
        p=subprocess.run(["curl","-s","-m","30",u+"/phase"],capture_output=True,text=True).stdout.strip()
        if p in("COMPLETED","ERROR","ABORTED"):break
        time.sleep(8)
    r=subprocess.run(["curl","-sL","-m","200",u+("/results/result" if p=="COMPLETED" else "/error")],capture_output=True,text=True).stdout
    if p!="COMPLETED": print(out,p,re.sub("<[^>]*>","",r)[-600:]);return
    open(out,"w").write(r);print(out,r.count("\n")-1,flush=True)
C="g.source_id,g.phot_g_mean_mag,g.parallax,g.parallax_error,g.ruwe,g.random_index"
qs={
"targets":f"SELECT g.source_id,g.phot_g_mean_mag,g.parallax FROM gaiadr4.vari_rrlyrae AS r JOIN gaiadr4.gaia_source AS g ON r.source_id=g.source_id WHERE r.int_average_g<13 AND g.parallax>0.5",
"D":f"SELECT TOP 600 {C} FROM gaiadr4.vari_rrlyrae AS r JOIN gaiadr4.gaia_source AS g ON r.source_id=g.source_id WHERE r.int_average_g BETWEEN 12.5 AND 14.5 AND g.parallax<0.2 ORDER BY g.random_index",
"S":f"SELECT TOP 500 {C} FROM gaiadr4.gaia_source AS g LEFT JOIN gaiadr4.nss_two_body_orbit AS n ON g.source_id=n.source_id LEFT JOIN gaiadr4.nss_acceleration_astro AS a ON g.source_id=a.source_id LEFT JOIN gaiadr4.vari_summary AS v ON g.source_id=v.source_id WHERE g.random_index<6000000 AND g.phot_g_mean_mag BETWEEN 10 AND 13 AND g.parallax BETWEEN 0.5 AND 2 AND g.bp_rp BETWEEN 0.3 AND 1.0 AND n.source_id IS NULL AND a.source_id IS NULL AND v.source_id IS NULL",
"B":f"SELECT TOP 150 {C},n.period,n.eccentricity,n.semi_major_axis,n.significance FROM gaiadr4.nss_two_body_orbit AS n JOIN gaiadr4.gaia_source AS g ON g.source_id=n.source_id WHERE n.solution_type='Orbital' AND n.period BETWEEN 100 AND 2000 AND g.phot_g_mean_mag BETWEEN 10 AND 13 AND g.parallax BETWEEN 0.5 AND 2 AND g.bp_rp BETWEEN 0.3 AND 1.0 AND g.random_index<200000000",
}
if __name__=="__main__":
    for k in sys.argv[1:]: run(qs[k],f"data/{k}.csv")
