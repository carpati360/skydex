#!/usr/bin/env python3
"""Second, separate check with simpler methods; shares no code with audit.py. Run audit.py first (it downloads the data), then:
    python3 check.py data
1 orbits: straight least squares at Gaia's catalogue period, and an eccentricity test (Lucy & Sweeney 1971)
2 tidal signal from the textbook formula A = alpha (R/a)^3 q sin^2 i (Faigler & Mazeh 2011): largest signal at the parent's giant mass, and the largest giant mass that can give the observed signal
3 hydrogen 859.8 nm line from plain shift-and-add of the epoch spectra, against 16 control binaries, with fake hot companions"""
import sys,json,pathlib,numpy as np,pandas as pd,warnings
from astropy.table import Table
warnings.filterwarnings("ignore")
HERE=pathlib.Path(__file__).resolve().parent;DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");OUT={};c=299792.458
fl=lambda x:np.ma.filled(np.ma.asarray(x,dtype=float),np.nan)
nss=pd.read_csv(DATA/"bright_nss_two_body_orbit.csv").set_index("source_id");gs=pd.read_csv(DATA/"bright_gaia_source.csv").set_index("source_id")
res=json.loads((HERE/"results.json").read_text())
PARENT={6772575122655104640:(1.01,9.2),4298051567869380352:(2.02,8.5),6026165022757146624:(2.07,9.01)}
def vel(i):
    E=Table.read(DATA/f"{i}_EPOCH_PARAMETERS_RVS_SINGLE.vot",format="votable");t=fl(E["obs_time_rv"]);v=fl(E["radial_velocity"]);e=fl(E["radial_velocity_error"]);k=np.isfinite(t*v*e);return t[k],v[k],e[k],E,k
# 1 ----
OUT["orbits"]={}
for i in PARENT:
    t,v,e,_,_=vel(i);P=nss.loc[i,"period"];w=2*np.pi*t/P
    X=np.column_stack([np.ones(len(t)),np.sin(w),np.cos(w)]);q=np.linalg.lstsq(X,v,rcond=None)[0];r=v-X@q;C=np.linalg.inv(X.T@X)*r.var(ddof=3);K=np.hypot(q[1],q[2])
    X2=np.column_stack([X,np.sin(2*w),np.cos(2*w)]);q2=np.linalg.lstsq(X2,v,rcond=None)[0];r2=v-X2@q2   # first-order eccentric orbit = second harmonic
    ecc=2*np.hypot(q2[3],q2[4])/np.hypot(q2[1],q2[2]);F=((r@r-r2@r2)/2)/(r2@r2/(len(t)-5));from scipy.stats import f as Fd
    OUT["orbits"][str(i)]=dict(P_gaia=round(P,4),K1=round(K,2),K1_err=round(float(np.sqrt((q[1]**2*C[1,1]+q[2]**2*C[2,2])/K**2)),2),f_M=round(1.036149e-7*P*K**3,3),eccentricity_first_order=round(ecc,3),probability_circular=round(float(Fd.sf(F,2,len(t)-5)),3))
# 2 ----
egg=lambda q:.49*q**(2/3)/(.6*q**(2/3)+np.log(1+q**(1/3)))
def M2of(fM,M1,si=1.):
    r=np.roots([si**3,-fM,-2*fM*M1,-fM*M1**2]);return float(max(x.real for x in r if abs(x.imag)<1e-9))
OUT["tidal_formula"]={}
for i,(M1p,R1p) in PARENT.items():
    o=res["orbits"][str(i)];P,fM=o["P"],o["f_M"];A=res["light_curves_ppt"][str(i)]["g"]["tidal_2f"];R=res["radius"][str(i)]["R_68"]
    def Amax(M1,R1,alpha=1.6):   # edge-on, generous alpha (strong gravity darkening)
        M2=M2of(fM,M1);a=4.2083*(P*P*(M1+M2))**(1/3);return 1e3*alpha*min(R1/a,egg(M1/M2))**3*(M2/M1),M2,R1/(egg(M1/M2)*a)
    a_p,m2p,fp=Amax(M1p,R1p)
    ok=[M1 for M1 in np.arange(.2,3.01,.01) if Amax(M1,R[1])[0]>=A and Amax(M1,R[1])[2]<=1]
    OUT["tidal_formula"][str(i)]=dict(observed_ppt=A,largest_at_parent_mass_and_radius=round(a_p,1),parent_lobe_filling=round(fp,2),largest_giant_mass_that_works=round(max(ok),2) if ok else None,companion_at_that_mass_edge_on=round(Amax(max(ok),R[1])[1],2) if ok else None)
# 3 ----
lam=846+.025*np.arange(961);cw=((lam>857.6)&(lam<858.6))|((lam>861.0)&(lam<862.2));core=abs(lam-859.8)<.7
def visits(i,P):
    t,v,e,E,k=vel(i);row={int(a):j for j,a in enumerate(np.asarray(E["transit_id"])[k])};X=np.column_stack([np.ones(len(t)),np.sin(2*np.pi*t/P),np.cos(2*np.pi*t/P)]);fit=X@np.linalg.lstsq(X,v,rcond=None)[0];out=[]
    for s in Table.read(DATA/f"{i}_EPOCH_SPECTRUM_RVS.vot",format="votable"):
        j=row.get(int(s["transit_id"]))
        if j is None: continue
        f=np.asarray(s["flux"],float);er=np.asarray(s["flux_error"],float);ok=np.isfinite(f*er)&(er>0)
        if ok.sum()<700: continue
        x=lam/(1+fit[j]/c);out.append((np.interp(lam,x[ok],f[ok]),np.interp(lam,x[ok],1/er[ok]**2)))
    return out
def combine(vs):
    acc=sum(f*w for f,w in vs);wt=sum(w for f,w in vs);y=acc/np.maximum(wt,1e-30);return y/np.polyval(np.polyfit(lam[cw]-860,y[cw],1),lam-860)
def stack(i,P): return combine(visits(i,P))
depth=lambda y:float(np.mean(1-y[core]))
ctl=pd.read_csv(DATA/"control_binaries.csv");ctl=ctl[ctl.source_id!=5614271783517764480].head(16);cd=[]
for _,r in ctl.iterrows():
    try: cd.append(depth(stack(str(r.source_id),r.period)))
    except Exception: pass
cd=np.array(cd);cm=float(np.median(cd));cs=float(1.4826*np.median(abs(cd-cm)))
def tmpl(i):
    y=np.asarray(Table.read(DATA/f"{i}_MEAN_SPECTRUM_RVS.vot",format="votable")[0]["flux"],float);y=np.where(np.isfinite(y),y,np.nanmedian(y));return y/np.polyval(np.polyfit(lam[cw]-860,y[cw],1),lam-860)
A8=tmpl("1287340825490042752")   # 8514 K star, stands in for a 2 Msun main-sequence star
OUT["hydrogen_line_from_stacked_epochs"]=dict(controls=len(cd),control_median_depth=round(cm,4),control_robust_sd=round(cs,4),targets={})
for i in PARENT:
    vs=visits(str(i),nss.loc[i,"period"]);y=combine(vs);d=depth(y);rise=depth(.8*y+.2*A8)-d;g=np.random.default_rng(3)
    nz=float(np.std([depth(combine([vs[j] for j in g.integers(0,len(vs),len(vs))])) for _ in range(200)]));sd=float(np.hypot(cs,nz))
    OUT["hydrogen_line_from_stacked_epochs"]["targets"][str(i)]=dict(depth=round(d,4),noise_from_visits=round(nz,4),in_combined_sd=round((d-cm)/sd,1),rise_with_20pc_8514K_star=round(rise,4),sigma_against_it=round((cm+rise-d)/sd,1))
(HERE/"check_results.json").write_text(json.dumps(OUT,indent=1)+"\n");print(json.dumps(OUT,indent=1))
