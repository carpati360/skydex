#!/usr/bin/env python3
"""Second, separate check with simpler methods; shares no code with audit.py. Run audit.py first (it downloads the data), then:
    python3 check.py data
1 orbits: straight least squares at Gaia's catalogue period     2 drift of 5614...4480: yearly mean velocities after removing the 21-day orbit
3 smallest giant mass that fits in its Roche lobe, and the companion mass that follows (edge-on, textbook formulas)
4 hydrogen 859.8 nm line from plain shift-and-add of the epoch spectra, against 16 control binaries, with fake hot companions"""
import sys,json,pathlib,numpy as np,pandas as pd,warnings
from astropy.table import Table
warnings.filterwarnings("ignore")
HERE=pathlib.Path(__file__).resolve().parent;DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");OUT={};c=299792.458
fl=lambda x:np.ma.filled(np.ma.asarray(x,dtype=float),np.nan)
nss=pd.read_csv(DATA/"targets_nss_two_body_orbit.csv");sb1=nss[nss.solution_type=="SB1"].set_index("source_id")
def vel(i):
    E=Table.read(DATA/f"{i}_EPOCH_PARAMETERS_RVS_SINGLE.vot",format="votable");t=fl(E["obs_time_rv"]);v=fl(E["radial_velocity"]);e=fl(E["radial_velocity_error"]);k=np.isfinite(t*v*e);return t[k],v[k],e[k],E,k
# 1 ----
OUT["orbits"]={}
for i in sb1.index:
    t,v,e,_,_=vel(i);P=sb1.loc[i,"period"];X=np.column_stack([np.ones(len(t)),np.sin(2*np.pi*t/P),np.cos(2*np.pi*t/P)]);q=np.linalg.lstsq(X,v,rcond=None)[0];r=v-X@q
    C=np.linalg.inv(X.T@X)*r.var(ddof=3);K=np.hypot(q[1],q[2]);eK=np.sqrt((q[1]**2*C[1,1]+q[2]**2*C[2,2])/K**2)
    OUT["orbits"][str(i)]=dict(P_gaia=round(P,4),K1=round(K,2),K1_err=round(eK,2),f_M=round(1.036149e-7*P*K**3,3),rms=round(r.std(),1))
# 2 ----
i="5614271783517764480";t,v,e,_,_=vel(i);P=sb1.loc[int(i),"period"];X=np.column_stack([np.ones(len(t)),np.sin(2*np.pi*t/P),np.cos(2*np.pi*t/P)]);q=np.linalg.lstsq(X,v,rcond=None)[0];r=v-X@q+q[0]
yr=2010+t/365.25;bins=[]
for a in range(2014,2021):
    k=(yr>=a)&(yr<a+1)
    if k.sum()>=3: bins.append(dict(year=a,visits=int(k.sum()),mean_velocity=round(float(r[k].mean()),1),err=round(float(r[k].std(ddof=1)/np.sqrt(k.sum())),1)))
o=nss[nss.solution_type!="SB1"].iloc[0];Kp=2*np.pi*o.semi_major_axis/o.parallax*np.sin(np.radians(o.inclination))/(o.period/365.25*np.sqrt(1-o.eccentricity**2))*4.74047
OUT["drift_5614271783517764480"]=dict(yearly=bins,first_to_last_year_change=round(bins[-1]["mean_velocity"]-bins[0]["mean_velocity"],1),outer_orbit_semi_amplitude_from_sky_motion=round(Kp,2))
# 3 ----
egg=lambda q:.49*q**(2/3)/(.6*q**(2/3)+np.log(1+q**(1/3)))
res=json.loads((HERE/"results.json").read_text())
def minmass(fM,P,R):
    for M1 in np.arange(.2,4,.005):
        M2=np.roots([1,-fM,-2*fM*M1,-fM*M1**2]);M2=float(max(x.real for x in M2 if abs(x.imag)<1e-9));a=4.2083*(P*P*(M1+M2))**(1/3)
        if egg(M1/M2)*a>=R: return round(M1,2),round(M2,2)
OUT["roche_lobe_minimum_masses_edge_on"]={}
for k,R in (("4302505002297183872",res["radius"]["4302505002297183872"]["R_range"][0]),("579721530130028032",res["radius"]["579721530130028032"]["R_range"][0]),("5614271783517764480 (DR4 distance, smallest radius)",res["radius"]["5614271783517764480"]["R_DR4_parallax"][0])):
    j=k.split()[0];o_=OUT["orbits"][j];m1,m2=minmass(o_["f_M"],o_["P_gaia"],R);OUT["roche_lobe_minimum_masses_edge_on"][k]=dict(giant_radius=R,giant_at_least=m1,companion_at_least=m2)
# 4 ----
lam=846+.025*np.arange(961);cw=((lam>857.6)&(lam<858.6))|((lam>861.0)&(lam<862.2));core=abs(lam-859.8)<.7
def stack(i,P):
    t,v,e,E,k=vel(i);row={int(a):j for j,a in enumerate(np.asarray(E["transit_id"])[k])};X=np.column_stack([np.ones(len(t)),np.sin(2*np.pi*t/P),np.cos(2*np.pi*t/P)]);fit=X@np.linalg.lstsq(X,v,rcond=None)[0];acc=np.zeros(961);wt=np.zeros(961)
    for s in Table.read(DATA/f"{i}_EPOCH_SPECTRUM_RVS.vot",format="votable"):
        j=row.get(int(s["transit_id"]))
        if j is None: continue
        f=np.asarray(s["flux"],float);er=np.asarray(s["flux_error"],float);ok=np.isfinite(f*er)&(er>0)
        if ok.sum()<700: continue
        x=lam/(1+fit[j]/c);ff=np.interp(lam,x[ok],f[ok]);w=np.interp(lam,x[ok],1/er[ok]**2);acc+=ff*w;wt+=w
    y=acc/np.maximum(wt,1e-30);return y/np.polyval(np.polyfit(lam[cw]-860,y[cw],1),lam-860)
depth=lambda y:float(np.mean(1-y[core]))
ctl=pd.read_csv(DATA/"control_binaries.csv");ctl=ctl[ctl.source_id!=5614271783517764480].head(16);cd=[]
for _,r in ctl.iterrows():
    try: cd.append(depth(stack(str(r.source_id),r.period)))
    except Exception: pass
cd=np.array(cd);cm=float(np.median(cd));cs=float(1.4826*np.median(abs(cd-cm)))
def tmpl(i):
    y=np.asarray(Table.read(DATA/f"{i}_MEAN_SPECTRUM_RVS.vot",format="votable")[0]["flux"],float);y=np.where(np.isfinite(y),y,np.nanmedian(y));return y/np.polyval(np.polyfit(lam[cw]-860,y[cw],1),lam-860)
A=tmpl("1287340825490042752");Bs=tmpl("4344348360366581376")   # 8514 K and 13057 K stars
OUT["hydrogen_line_from_stacked_epochs"]=dict(controls=len(cd),control_median_depth=round(cm,4),control_robust_sd=round(cs,4),targets={})
for i,P in (("4302505002297183872",15.3304),("579721530130028032",12.2493),("5614271783517764480",20.8726)):
    y=stack(i,P);d=depth(y);OUT["hydrogen_line_from_stacked_epochs"]["targets"][i]=dict(depth=round(d,4),in_control_sd=round((d-cm)/cs,1),
        rise_with_25pc_8514K_star=round(depth(.75*y+.25*A)-d,4),rise_with_40pc_13057K_star=round(depth(.6*y+.4*Bs)-d,4),sigma_against_25pc_8514K=round((cm+(depth(.75*y+.25*A)-d)-d)/cs,1),sigma_against_40pc_13057K=round((cm+(depth(.6*y+.4*Bs)-d)-d)/cs,1))
(HERE/"check_results.json").write_text(json.dumps(OUT,indent=1)+"\n");print(json.dumps(OUT,indent=1))
