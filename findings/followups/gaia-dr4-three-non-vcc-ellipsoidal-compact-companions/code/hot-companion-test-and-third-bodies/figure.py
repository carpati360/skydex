#!/usr/bin/env python3
"""Draws the figure from results.json and the data folder of audit.py:  python3 figure.py data   (writes figure.png next to this file)"""
import sys,json,pathlib,numpy as np,pandas as pd,matplotlib
matplotlib.use("Agg");import matplotlib.pyplot as plt
from astropy.table import Table
HERE=pathlib.Path(__file__).resolve().parent;DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");R=json.loads((HERE/"results.json").read_text())
plt.rcParams.update({"font.size":9,"axes.labelsize":9,"axes.titlesize":9,"legend.fontsize":8,"xtick.labelsize":7,"ytick.labelsize":7,"axes.spines.top":False,"axes.spines.right":False,"axes.titlelocation":"left","legend.frameon":False,"savefig.dpi":400,"savefig.bbox":"tight"})
T3,T8,T4="4302505002297183872","579721530130028032","5614271783517764480";COL={T3:"#B5179E",T8:"#0072B2",T4:"#E69F00"};MK={T3:"D",T8:"s",T4:"o"};SH={T3:"…3872",T8:"…8032",T4:"…4480"}
fl=lambda x:np.ma.filled(np.ma.asarray(x,dtype=float),np.nan)
def kep(t,P,ecc,om,tp):
    M=2*np.pi*(t-tp)/P;Ea=M.copy()
    for _ in range(60): Ea=Ea-(Ea-ecc*np.sin(Ea)-M)/(1-ecc*np.cos(Ea))
    nu=2*np.arctan2(np.sqrt(1+ecc)*np.sin(Ea/2),np.sqrt(1-ecc)*np.cos(Ea/2));return np.cos(nu+om)+ecc*np.cos(om)
fig,axs=plt.subplots(2,2,figsize=(7.2,5.6))
# a: velocity drift of 5614...4480
E=Table.read(DATA/f"{T4}_EPOCH_PARAMETERS_RVS_SINGLE.vot",format="votable");t=fl(E["obs_time_rv"])+np.nan_to_num(fl(E["obs_time_bary_corr"]))/86400e9;v=fl(E["radial_velocity"]);e=fl(E["radial_velocity_error"]);k=np.isfinite(t*v*e);t,v,e=t[k],v[k],e[k]
nss=pd.read_csv(DATA/"targets_nss_two_body_orbit.csv");o=nss[nss.solution_type!="SB1"].iloc[0];Po,eo,om,tp=o.period,o.eccentricity,np.radians(o.arg_periastron),2739.375+o.t_periastron
Kp=R["outer_body_5614271783517764480_velocities"]["predicted_K_from_sky_motion"];Kf=R["outer_body_5614271783517764480_velocities"]["fits"]["Gaia outer orbit, size fitted"]["extra"][0]
P=R["orbits"][T4]["P"];X=np.column_stack([np.ones(len(t)),np.sin(2*np.pi*t/P),np.cos(2*np.pi*t/P),kep(t,Po,eo,om,tp)]);q=np.linalg.lstsq(X/np.hypot(e,4.5)[:,None],v/np.hypot(e,4.5),rcond=None)[0];res=v-X[:,1:3]@q[1:3]
tt=np.linspace(t.min()-60,t.max()+60,800);yr=lambda x:2010+x/365.25;ax=axs[0,0]
ax.errorbar(yr(t),res,yerr=np.hypot(e,R["orbits"][T4]["extra_scatter"]),fmt="o",ms=3,color="#555555",ecolor="#BBBBBB",elinewidth=.6,lw=0)
ax.plot(yr(tt),q[0]+Kp*kep(tt,Po,eo,om,tp),color=COL[T4],lw=1.6,label="Gaia's outer orbit from sky motion (no fit)")
ax.plot(yr(tt),q[0]+Kf*kep(tt,Po,eo,om,tp),color=COL[T4],lw=1,ls="--",label="same orbit, size fitted to velocities")
ax.set_xlabel("Year");ax.set_ylabel("Velocity minus 21-day orbit (km/s)");ax.set_title("…4480: velocities match Gaia's outer orbit");ax.legend(loc="upper left",fontsize=7,handlelength=1.6);ax.set_ylim(36,96)
# b: hydrogen line
H=R["hydrogen_line"];ax=axs[0,1];cr=np.array(H["control_residuals"]);ax.scatter(np.random.default_rng(2).uniform(-.12,.12,len(cr)),cr,s=10,color="#9A9A9A")
xs={T3:1,T8:2,T4:3}
for kk,x in xs.items(): d=H["targets"][kk];ax.errorbar(x,d["residual"],yerr=d["noise_from_visits"],fmt=MK[kk],color=COL[kk],ms=6,capsize=0,zorder=4)
for kk,ms in ((T3,("2.5","3.0")),(T8,("1.7","1.9"))):
    for m in ms:
        y=H["control_median"]+np.mean(H["targets"][kk]["normal_star_companion"][m]["expected_rise"]);ax.plot([xs[kk]-.25,xs[kk]+.25],[y,y],color=COL[kk],lw=1.2);ax.text(xs[kk]+.3,y,f"{float(m):g} M$_\\odot$ star",va="center",fontsize=7,color="#6B6B6B")
ax.set_xticks([0,1,2,3]);ax.set_xticklabels([f"{len(cr)} similar\nbinaries","…3872","…8032","…4480"]);ax.set_xlim(-.4,4.0);ax.set_ylim(-.45,.85);ax.set_ylabel("Hydrogen line vs giants (Å)");ax.set_title("No hot companion's hydrogen line")
# c: dust
ax=axs[1,0]
for j,kk in enumerate((T3,T8,T4)):
    d=R["dust"][kk];top=max(d["A_V_whole_column"]);ax.fill_between([j-.3,j+.3],0,top,color="#DDDDDD",lw=0);ax.plot([j-.3,j+.3],[top]*2,color="#6B6B6B",lw=1)
    ax.scatter([j-.12,j+.12],d["A_V_parent_SED_single_and_binary"],marker=MK[kk],color=COL[kk],s=28,zorder=4);ax.scatter([j],[d["A_G_gaia_gspphot"]/.79],marker="_",color="black",s=120,lw=1.5,zorder=5)
ax.set_xticks(range(3));ax.set_xticklabels([SH[x] for x in (T3,T8,T4)]);ax.set_ylabel("Dust dimming $A_V$ (mag)");ax.set_ylim(0,4.1);ax.set_title("Parent's colour fits need too much dust")
ax.text(.75,3.95,"coloured: parent's two fits\ngrey: all dust in that direction\nblack bar: Gaia's own estimate",fontsize=7,color="#333333",va="top")
# d: masses
ax=axs[1,1];M=R["masses_95pc_dark_companion"];PM={T3:(2.47,4.28),T8:(1.54,1.76),T4:(1.82,2.06)};yy={T3:2,T8:1,T4:0}
for kk,y0 in yy.items():
    lo,me,hi=M[kk if kk!=T4 else T4+" (DR4 distance)"]["all"]["companion"];ax.plot([lo,hi],[y0+.12]*2,color=COL[kk],lw=3,solid_capstyle="butt");ax.plot(me,y0+.12,MK[kk],color=COL[kk],ms=5,mec="white",mew=.5);ax.plot(PM[kk],[y0-.12]*2,color="#9A9A9A",lw=3,solid_capstyle="butt")
d3=M[T4+" (DR3 distance)"]["all"]["companion"];ax.plot([d3[0],d3[2]],[.32]*2,color=COL[T4],lw=1,ls=":")
ax.axvspan(1.2,2.3,color="#EEEEEE",zorder=0);ax.text(1.75,2.62,"neutron stars",ha="center",fontsize=7,color="#6B6B6B")
ax.set_yticks([0,1,2]);ax.set_yticklabels([SH[T4],SH[T8],SH[T3]]);ax.set_ylim(-.5,2.85);ax.set_xlabel("Unseen companion's mass (M$_\\odot$)");ax.set_title("Companion masses (95 %) if dark")
ax.text(3.0,1.0,"colour: this audit\ngrey: parent",fontsize=7,color="#333333",va="center")
for a_,l in zip(axs.flat,"abcd"): a_.text(-.2,1.04,l,transform=a_.transAxes,fontweight="bold",fontsize=10)
fig.tight_layout();fig.savefig(HERE/"figure.png");print("saved",HERE/"figure.png")
