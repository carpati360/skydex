from tap import run
import csv,numpy as np
run("SELECT g.source_id,g.ra,g.dec,g.phot_g_mean_mag,g.bp_rp,g.parallax,g.parallax_error,g.pmra,g.pmdec,g.radial_velocity,r.best_classification,r.pf,r.p1_o,r.peak_to_peak_g FROM gaiadr4.vari_rrlyrae AS r JOIN gaiadr4.gaia_source AS g ON r.source_id=g.source_id WHERE r.int_average_g<13 AND g.parallax>0.5","data/tinfo.csv")
R=list(csv.DictReader(open("data/tinfo.csv")));f=lambda x:float(x) if x else np.nan
P=np.array([f(r["pf"]) if r["pf"] else 10**(np.log10(f(r["p1_o"]))+.127) for r in R])
M=np.array([f(r["phot_g_mean_mag"])-1.9*f(r["bp_rp"])+5*np.log10(f(r["parallax"])/100) for r in R])
A=np.array([f(r["phot_g_mean_mag"])+5*np.log10(f(r["parallax"])/100) for r in R])
x=np.log10(P)+.25;k=np.isfinite(M);c=np.polyfit(x[k],M[k],1)
for _ in range(8):
    d=M-np.polyval(c,x);s=1.4826*np.nanmedian(abs(d[k]));k=np.isfinite(d)&(abs(d)<3*s);c=np.polyfit(x[k],M[k],1)
d=M-np.polyval(c,x);print("ridge",c,"scatter",s,"n",len(R),"|d|>0.6:",(abs(d)>.6).sum(), "fainter",(d>.6).sum(),"brighter",(d<-.6).sum())
I="2052128918706818944 2223973442129066112 2966129192287164544 3370818117767792896 6262626680572363648 4022618712476736896".split()
for r,a,b,m in zip(R,d,A,P):
    if r["source_id"] in I:
        v=4.74*np.hypot(f(r["pmra"]),f(r["pmdec"]))/f(r["parallax"]);print(r["source_id"],r["best_classification"],"offset from RR Lyrae line %.2f mag, M_G(no ext) %.2f, v_tan %.0f km/s, RV %s, b-r %s"%(a,b,v,r["radial_velocity"][:6],r["bp_rp"][:5]))
np.savetxt("out/rrl_ok.txt",[r["source_id"] for r,a in zip(R,d) if abs(a)<=.6],fmt="%s")
