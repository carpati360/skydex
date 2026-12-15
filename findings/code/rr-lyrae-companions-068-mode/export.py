"""Write the small published tables (catalogue, controls, injections, velocities, timing) from the working files."""
import csv,sys,numpy as np
from rvtest import *
out=sys.argv[1]
def W(n,rows): w=csv.DictWriter(open(f"{out}/{n}","w",newline=""),rows[0].keys());w.writeheader();w.writerows(rows)
rd=lambda f:list(csv.DictReader(open(f)))
ok=set(open("out/rrl_ok.txt").read().split());M={r["id"]:r for r in rd("out/mode68.csv")};F={r["id"]:r for r in rd("out/targets.csv")};V={}
import glob,os
thr=float(open("out/thr.txt").read())
R=[]
for r in rd("data/tinfo.csv"):
    i=r["source_id"];f=F.get(i);m=M.get(i);g=lambda k,n=4:round(float(f[k]),n) if f else ""
    a=b=""
    if f and float(f["F"])>20:
        d,X,s=prep(load(f"data/ep_targets/{i}.vot"));x,y,_=vet(d,X,s,float(f["P"]),thr if float(f["F"])>thr else .5*float(f["F"]));a,b=int(x),int(y)
    R.append(dict(gaia_dr4_id=i,ra_deg=r["ra"],dec_deg=r["dec"],g_mag=r["phot_g_mean_mag"],parallax_mas=r["parallax"],type=r["best_classification"],p_puls_d=r["pf"] or r["p1_o"],
      on_rrl_line=int(i in ok),n_transits=f["n"] if f else "",orbit_f=g("F",2),orbit_period_d=g("P",1),wobble_mas=g("a0"),jitter_mas=g("jit"),pass_fov=a,pass_scan=b,
      tess_sectors=m["nsec"] if m else "",mode068=m["0.68"] if m else "",mode068_snr=m["0.68_S"] if m else "",mode068_ratio=m["ratio"] if m else "",mode068_amp_ppt=m["amp_ppt"] if m else "",
      band0575=m["c1"] if m else "",band0625=m["c2"] if m else "",band0725=m["c3"] if m else "",band0775=m["c4"] if m else ""))
W("catalog.csv",R)
B={r["source_id"]:r for r in rd("data/B.csv")}
W("controls.csv",[dict(group=k,gaia_dr4_id=r["id"],orbit_f=round(float(r["F"]),2),orbit_period_d=round(float(r["P"]),1),dr4_period_d=B[r["id"]]["period"] if k=="B" else "") for k in "BDS" for r in rd(f"out/{k}.csv")])
J=np.load("out/inject.npy");PB=["100-200","200-500","500-1000","1000-2000","2000-4000"];MB=[.1,.2,.4,.6,1.]
W("injections.csv",[dict(period_bin_d=PB[int(a[0])],m2_msun=MB[int(a[1])],period_d=round(a[2],1),found_period_d=round(a[3],1),orbit_f=round(a[4],2),wobble_mas=round(a[5],4),ecc=round(a[6],3),found=int(a[8])) for a in J])
L=[]
for i in("2052128918706818944","2223973442129066112"):
    o=test(i,2,False)
    for t,v,e,p in zip(o["t"],o["v"],o["e"],pred(o["K"],o["t"])): L.append(dict(gaia_dr4_id=i,days_from_j2017p5=round(t,3),rv_minus_mean_and_pulsation_kms=round(v,2),err_kms=round(e,2),predicted_from_positions_kms=round(p,3),fitted_scale=round(o["c"],3)))
W("velocities.csv",L)
L=[]
for n in("TYC3135","J2134"):
    z=np.load(f"out/timing_{n}.npz")
    for t,x,e,s,d in zip(z["t"],z["x"],z["e"],z["tess"],z["D"]): L.append(dict(star=n,days_from_j2017p5=round(t,1),raw_o_c_s=round(x,1),err_s=round(e,1),source="TESS" if s else "Gaia",predicted_delay_s=round(d,1)))
W("timing.csv",L)
