import csv,sys,numpy as np,matplotlib;matplotlib.use("Agg")
import matplotlib.pyplot as plt
from rvtest import *
from fit import *
from astropy.io import fits
import glob
H=sys.argv[1];rd=lambda f:list(csv.DictReader(open(f"{H}/{f}")))
B,O,G,INK,MUT="#257de0","#f47230","#9a9a9a","#191919","#666666"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.edgecolor":"#c8c8c8","axes.labelcolor":MUT,"xtick.color":MUT,"ytick.color":MUT,"axes.spines.top":False,"axes.spines.right":False,"text.color":INK})
f,ax=plt.subplots(1,3,figsize=(15,5),dpi=110)
# A velocities
T1="2052128918706818944";v=np.array([[float(r[x]) for x in("days_from_j2017p5","rv_minus_mean_and_pulsation_kms","err_kms")] for r in rd("velocities.csv") if r["gaia_dr4_id"]==T1])
o=test(T1,2,False);t=np.linspace(v[:,0].min(),v[:,0].max(),400);a=ax[0];yr=lambda t:2017.5+t/365.25
a.errorbar(yr(v[:,0]),v[:,1],v[:,2],fmt="o",ms=4,color=G,ecolor="#dddddd",lw=1,label="Single visits",zorder=1)
e=np.array_split(np.argsort(v[:,0]),7);w=1/v[:,2]**2
a.errorbar([yr(v[k,0].mean()) for k in e],[np.average(v[k,1],weights=w[k]) for k in e],[w[k].sum()**-.5 for k in e],fmt="o",ms=8,color=B,mec="white",mew=1.5,lw=2,label="Averages of 5-6 visits",zorder=3)
a.plot(yr(t),o["c"]*pred(o["K"],t),color=O,lw=2,label="Orbit from positions, size scaled x%.2f"%o["c"],zorder=2)
a.set(xlabel="Year",ylabel="Velocity after removing pulsation (km/s)",ylim=(-15,13));a.set_title("TYC 3135-673-1: velocities follow the orbit",loc="left",fontsize=12);a.legend(frameon=False,fontsize=9,loc="lower right")
# B extra mode
a=ax[1]
for n,(i,lab,c,fl) in enumerate(((T1,"TYC 3135-673-1",B,"data/lc/TYC3135_074.fits"),("2223973442129066112","J2134+6910",O,"data/lc/J2134_078.fits"))):
    Pp=float(I[i]["p1_o"]);d=fits.open(fl)[1].data;T,F=d["TIME"].astype(float),d["SAP_FLUX"].astype(float);k=np.isfinite(T*F)&(d["QUALITY"]==0)&(F>0);T,F=T[k],F[k]/np.median(F[k]);r=np.full(len(T),np.nan)
    for s in np.arange(T.min(),T.max(),3.):
        j=(T>=s)&(T<s+3)
        if j.sum()<60 or np.ptp(T[j])<1.5: continue
        y=(T[j]-T[j].mean())/1.5;A=np.column_stack([g(2*np.pi*m*T[j]/Pp) for m in range(1,6) for g in(np.cos,np.sin)]+[y**m for m in range(4)]);r[j]=F[j]-A@np.linalg.lstsq(A,F[j],rcond=None)[0]
    k=np.isfinite(r);k[k]=abs(r[k])<5*1.4826*np.median(abs(r[k]));q=np.linspace(.5,1.9,2200);z=np.array([abs(np.exp(-2j*np.pi*u/Pp*T[k])@r[k])*2/k.sum() for u in q])*1e3
    a.plot(q,z+n*6,color=c,lw=1.4);a.text(1.45,n*6+1.0,lab,ha="right",fontsize=10)
a.axvspan(.675,.700,color="#efefef",zorder=0);a.text(.71,11.6,"0.68 signal",fontsize=10,color=MUT)
a.set(xlabel="Frequency / main pulsation frequency",ylabel="Leftover brightness signal (parts per 1000, offset)",ylim=(0,12.4),xlim=(.5,1.9));a.set_title("Both stars share an uncommon extra pulsation",loc="left",fontsize=12)
# C scatter
a=ax[2];M=[r for r in rd("catalog.csv") if r["mode068"]!=""];X=lambda s:([float(r["orbit_f"]) for r in s],[float(r["mode068_snr"]) for r in s]);det=lambda r:r["gaia_dr4_id"] in(T1,"2223973442129066112")
a.scatter(*X([r for r in M if r["mode068"]=="0"]),s=26,color=G,alpha=.7,lw=0,label="No 0.68 signal (127)")
a.scatter(*X([r for r in M if r["mode068"]=="1" and not det(r)]),s=64,color=O,ec="white",lw=1.2,label="0.68 signal (9)",zorder=3)
a.scatter(*X([r for r in M if det(r)]),s=110,color=B,ec="white",lw=1.2,marker="D",label="0.68 signal and companion (2)",zorder=4)
a.axvline(60.4,color=MUT,lw=1,ls=(0,(4,3)));a.text(55,16.6,"detection limit",rotation=90,ha="right",va="top",fontsize=9,color=MUT)
for r in M:
    if det(r): n="TYC 3135-673-1" if r["gaia_dr4_id"]==T1 else "J2134+6910";a.annotate(n,(float(r["orbit_f"]),float(r["mode068_snr"])),xytext=(-9,-4),textcoords="offset points",ha="right",fontsize=9)
a.set(xscale="log",xlabel="Strength of the orbit signal (F)",ylabel="Strength of the 0.68 signal (S)",ylim=(0,21));a.set_title("138 first-overtone stars compared",loc="left",fontsize=12);a.legend(frameon=False,fontsize=9,loc="upper left",bbox_to_anchor=(0,1))
f.tight_layout(w_pad=2.5);f.savefig("out/fig.png",facecolor="white")
from PIL import Image
Image.open("out/fig.png").convert("RGB").save(sys.argv[2],"WEBP",quality=82,method=6)
