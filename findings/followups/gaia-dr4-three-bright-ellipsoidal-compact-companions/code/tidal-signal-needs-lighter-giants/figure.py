#!/usr/bin/env python3
"""Draws the figure from results.json, check_results.json and the data folder of audit.py:  python3 figure.py data   (writes figure.png next to this file)"""
import sys,json,pathlib,numpy as np,matplotlib
matplotlib.use("Agg");import matplotlib.pyplot as plt
from astropy.table import Table
HERE=pathlib.Path(__file__).resolve().parent;DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data")
R=json.loads((HERE/"results.json").read_text());C=json.loads((HERE/"check_results.json").read_text())
plt.rcParams.update({"font.size":9,"axes.labelsize":9,"axes.titlesize":9,"legend.fontsize":8,"xtick.labelsize":7,"ytick.labelsize":7,"axes.spines.top":False,"axes.spines.right":False,"axes.titlelocation":"left","legend.frameon":False,"savefig.dpi":400,"savefig.bbox":"tight"})
A,B,Cc="6772575122655104640","4298051567869380352","6026165022757146624";IDS=(A,B,Cc);COL={A:"#B5179E",B:"#0072B2",Cc:"#E69F00"};MK={A:"D",B:"s",Cc:"o"};SH={A:"TIC 12189121",B:"TIC 69590117",Cc:"TIC 191520404"}
fl=lambda x:np.ma.filled(np.ma.asarray(x,dtype=float),np.nan)
fig,axs=plt.subplots(2,2,figsize=(7.2,5.6))
# a: tidal signal observed vs largest possible at the parent's giant mass
ax=axs[0,0]
for j,i in enumerate(IDS):
    obs=R["light_curves_ppt"][i]["g"];mx=R["largest_tidal_signal_ppt_at_parent_fill"][i]
    ax.bar(j-.17,mx,.32,color="#DDDDDD",edgecolor="#6B6B6B",lw=.8);ax.errorbar(j+.17,obs["tidal_2f"],yerr=obs["tidal_err"],fmt=MK[i],color=COL[i],ms=6,capsize=0)
ax.set_xticks(range(3));ax.set_xticklabels([SH[i] for i in IDS]);ax.set_ylabel("Tidal brightness signal, Gaia G (ppt)");ax.set_ylim(0,110)
ax.set_title("Two giants are too small for their signal");ax.text(.36,.97,"grey: the most a giant of the parent's mass\nand size could give (edge-on)\ncolour: observed",transform=ax.transAxes,va="top",fontsize=7,color="#333333")
# b: companion masses
ax=axs[0,1];PM={A:(1.75,2.13),B:(1.98,2.57),Cc:(1.52,1.93)};yy={A:2,B:1,Cc:0};M=R["masses_95pc_dark_companion"]
for i,y0 in yy.items():
    lo,me,hi=M[i]["all"]["companion"];ax.plot([lo,hi],[y0+.12]*2,color=COL[i],lw=3,solid_capstyle="butt");ax.plot(me,y0+.12,MK[i],color=COL[i],ms=5,mec="white",mew=.5);ax.plot(PM[i],[y0-.12]*2,color="#9A9A9A",lw=3,solid_capstyle="butt")
ax.axvspan(1.2,2.3,color="#EEEEEE",zorder=0);ax.text(1.75,2.62,"neutron stars",ha="center",fontsize=7,color="#6B6B6B")
ax.set_yticks([0,1,2]);ax.set_yticklabels([SH[Cc],SH[B],SH[A]]);ax.set_ylim(-.5,2.85);ax.set_xlim(.8,3.1);ax.set_xlabel("Unseen companion's mass (M$_\\odot$)");ax.set_title("Companion masses (95 %) if dark")
ax.text(2.35,.05,"colour: this audit\ngrey: parent",fontsize=7,color="#333333")
# c: hydrogen line
H=R["hydrogen_line"];ax=axs[1,0];cr=np.array(H["control_residuals"]);ax.scatter(np.random.default_rng(2).uniform(-.12,.12,len(cr)),cr,s=10,color="#9A9A9A")
for x,i in enumerate(IDS,1):
    d=H["targets"][i];ax.errorbar(x,d["residual"],yerr=d["noise_from_visits"],fmt=MK[i],color=COL[i],ms=6,capsize=0,zorder=4)
    for m in ("2.0","2.5"):
        y=H["control_median"]+np.mean(d["normal_star_companion"][m]["expected_rise"]);ax.plot([x-.22,x+.22],[y,y],color=COL[i],lw=1.1)
        if i==Cc: ax.text(x+.27,y,f"{float(m):g} M$_\\odot$ star",va="center",fontsize=7,color="#6B6B6B")
ax.set_xticks([0,1,2,3]);ax.set_xticklabels([f"{len(cr)} similar\nbinaries"]+[SH[i].replace(" ","\n") for i in IDS]);ax.set_xlim(-.4,4.25);ax.set_ylim(-.6,.75);ax.set_ylabel("Hydrogen line vs giants (Å)")
ax.set_title("No hot-star line, but 2 M$_\\odot$ stars still fit")
# d: velocities of ...4640 folded, circular and eccentric
ax=axs[1,1];E=Table.read(DATA/f"{A}_EPOCH_PARAMETERS_RVS_SINGLE.vot",format="votable");t=fl(E["obs_time_rv"])+np.nan_to_num(fl(E["obs_time_bary_corr"]))/86400e9;v=fl(E["radial_velocity"]);e=fl(E["radial_velocity_error"]);k=np.isfinite(t*v*e);t,v,e=t[k],v[k],e[k]
o=R["orbits"][A];P=o["P"];w=2*np.pi*t/P;X=np.column_stack([np.ones(len(t)),np.sin(w),np.cos(w)]);X2=np.column_stack([X,np.sin(2*w),np.cos(2*w)])
q=np.linalg.lstsq(X,v,rcond=None)[0];q2=np.linalg.lstsq(X2,v,rcond=None)[0];ph=(t/P)%1;pp=np.linspace(0,1,300);W_=2*np.pi*pp
ax.errorbar(ph,v,yerr=np.hypot(e,o["extra_scatter"]),fmt="o",ms=3.5,color="#555555",ecolor="#BBBBBB",elinewidth=.7,lw=0)
ax.plot(pp,q[0]+q[1]*np.sin(W_)+q[2]*np.cos(W_),color="#9A9A9A",lw=1.2,label="circular orbit")
ax.plot(pp,q2[0]+q2[1]*np.sin(W_)+q2[2]*np.cos(W_)+q2[3]*np.sin(2*W_)+q2[4]*np.cos(2*W_),color=COL[A],lw=1.4,label="slightly oval orbit (e ≈ 0.1-0.2)")
ax.set_xlabel("Orbital phase");ax.set_ylabel("Velocity of TIC 12189121 (km/s)");ax.set_title("TIC 12189121: maybe a slightly oval orbit");ax.legend(loc="upper right",fontsize=7);ax.margins(.04)
for a_,l in zip(axs.flat,"abcd"): a_.text(-.2,1.04,l,transform=a_.transAxes,fontweight="bold",fontsize=10)
fig.tight_layout();fig.savefig(HERE/"figure.png");print("saved",HERE/"figure.png")
