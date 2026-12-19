#!/usr/bin/env python3
"""Follow-up audit of the three bright Gaia DR4 ellipsoidal compact-companion candidates
(Gaia DR4 6772575122655104640, 4298051567869380352, 6026165022757146624).
Usage: python3 audit.py [data_folder]      needs numpy, scipy, pandas, astropy and gcc.
First run downloads about 140 small files from the Gaia archive and IRSA (up to an hour when the Gaia server is slow); then about 3 minutes.
 1 orbits from Gaia velocities (circular, and eccentric against Gaia's catalogue)   2 extra Gaia solutions (outer bodies)
 3 giant radii from distance, temperature and dust, against the Roche lobe          4 Gaia G/BP/RP light curves
 5 masses (orbit + radius + Roche lobe + tidal signal + line width; dark companion)
 6 hydrogen 860 nm line: hot-companion test against 70 single giants and 39 Gaia SB1 giant binaries"""
import sys,json,time,ctypes,subprocess,tempfile,pathlib,urllib.request,urllib.parse,re,warnings
import numpy as np,pandas as pd
from astropy.table import Table
from scipy.optimize import least_squares,brentq
from scipy.interpolate import RegularGridInterpolator as RG
warnings.filterwarnings("ignore")
HERE=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
from sb2 import Star,lam,n,D,cl
DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");DATA.mkdir(parents=True,exist_ok=True);OUT={}
IDS={"6772575122655104640":14.926,"4298051567869380352":15.2058,"6026165022757146624":14.6014}
POS={"6772575122655104640":(290.269246,-22.514821),"4298051567869380352":(297.04628,8.002623),"6026165022757146624":(252.672857,-34.053428)}
PARENT={"6772575122655104640":dict(M1=1.01,R1=9.2,RL1=11.86,M2=(1.75,2.13),A2_G=66.18),"4298051567869380352":dict(M1=2.02,R1=8.5,RL1=15.47,M2=(1.98,2.57),A2_G=53.55),"6026165022757146624":dict(M1=2.07,R1=9.01,RL1=15.49,M2=(1.52,1.93),A2_G=40.09)}
fl=lambda c:np.ma.filled(np.ma.asarray(c,dtype=float),np.nan)
def gaia(i,kind):
    p=DATA/f"{i}_{kind}.vot"
    for k in range(4):
        if p.exists() and p.stat().st_size>500: return p
        try: p.write_bytes(urllib.request.urlopen(f"https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+{i}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE={kind}&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=votable",timeout=600).read())
        except Exception: time.sleep(20)
    return p
def tap(q,name):
    p=DATA/name
    for k in range(5):
        if p.exists(): break
        try: p.write_text(urllib.request.urlopen("https://gea.esac.esa.int/tap-server/tap/sync",data=urllib.parse.urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",QUERY=q)).encode(),timeout=900).read().decode())
        except Exception: time.sleep(30)
    return pd.read_csv(p)
ids=",".join(IDS)
GS=tap(f"SELECT source_id,astrometry_origin,parallax,parallax_error,ruwe,phot_g_mean_mag,bp_rp,vbroad,vbroad_error,rvs_spec_sig_to_noise,teff,logg,mh,ag,l,b,phot_variable_best_class FROM gaiadr4.gaia_source WHERE source_id IN ({ids})","bright_gaia_source.csv").set_index("source_id")
NSS=tap(f"SELECT source_id,solution_type,period,period_error,eccentricity,eccentricity_error,semi_amplitude_primary,semi_amplitude_primary_error,arg_periastron,t_periastron,significance,flags FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids})","bright_nss_two_body_orbit.csv")
ACC=tap(f"SELECT source_id,solution_type,significance FROM gaiadr4.nss_acceleration_astro WHERE source_id IN ({ids})","bright_nss_acceleration_astro.csv")
# 1 -------- orbits
def rv(i):
    E=Table.read(gaia(i,"EPOCH_PARAMETERS_RVS_SINGLE"),format="votable");t=fl(E["obs_time_rv"])+np.nan_to_num(fl(E["obs_time_bary_corr"]))/86400e9;v=fl(E["radial_velocity"]);e=fl(E["radial_velocity_error"]);k=np.isfinite(t*v*e);return t[k],v[k],e[k]
def kepv(t,P,ecc,om,tp):
    M=2*np.pi*(t-tp)/P;Ea=M.copy()
    for _ in range(60): Ea=Ea-(Ea-ecc*np.sin(Ea)-M)/(1-ecc*np.cos(Ea))
    nu=2*np.arctan2(np.sqrt(1+ecc)*np.sin(Ea/2),np.sqrt(1-ecc)*np.cos(Ea/2));return np.cos(nu+om)+ecc*np.cos(om)
def fitc(t,v,w,P0):
    best=None
    for x in np.arange(8)/8:
        r=least_squares(lambda p:(v-p[0]-p[1]*np.sin(2*np.pi*((t-2740)/p[3]-p[2])))/w,[np.median(v),np.ptp(v)/2,x,P0],x_scale=[1,1,.01,P0*1e-4])
        if best is None or r.cost<best.cost: best=r
    p=best.x.copy();pe=np.sqrt(np.diag(np.linalg.inv(best.jac.T@best.jac)))
    if p[1]<0: p[1]*=-1;p[2]+=.5
    return p,pe,2*best.cost
def fite(t,v,w,P0):
    best=None
    for x in np.arange(8)/8:
        for om in np.radians([0,90,180,270]):
            r=least_squares(lambda p:(v-p[0]-p[1]*kepv(t,p[2],np.clip(np.hypot(p[3],p[4]),0,.9),np.arctan2(p[4],p[3]),2740+p[5]))/w,[np.median(v),np.ptp(v)/2,P0,.1*np.cos(om),.1*np.sin(om),x*P0],x_scale=[1,1,P0*1e-4,.05,.05,1])
            if best is None or r.cost<best.cost: best=r
    p=best.x;pe=np.sqrt(np.diag(np.linalg.inv(best.jac.T@best.jac)));e_=np.hypot(p[3],p[4])
    return dict(K1=round(abs(p[1]),2),K1_err=round(pe[1],2),e=round(e_,3),e_err=round(float(np.hypot(p[3]*pe[3],p[4]*pe[4])/max(e_,1e-6)),3),chi2=round(2*best.cost,1),f_M=round(float(1.036149e-7*p[2]*abs(p[1])**3*(1-e_**2)**1.5),3))
OUT["orbits"]={};EPH={}
for i,P0 in IDS.items():
    t,v,e=rv(i);jit=0.
    for _ in range(20):
        p,pe,c2=fitc(t,v,np.hypot(e,jit),P0);r=v-p[0]-p[1]*np.sin(2*np.pi*((t-2740)/p[3]-p[2]));g=lambda s:np.sum(r**2/(e**2+s**2))-(len(t)-4)
        nj=brentq(g,0,200) if g(0)>0 else 0.
        if abs(nj-jit)<.01: break
        jit=nj
    EPH[i]=dict(P=p[3],x=p[2],jit=jit);ec=fite(t,v,np.hypot(e,jit),p[3])
    cat=NSS[NSS.source_id==int(i)].iloc[0]
    OUT["orbits"][i]=dict(visits=len(t),P=round(p[3],4),P_err=round(pe[3],4),K1=round(p[1],2),K1_err=round(pe[1],2),gamma=round(p[0],2),extra_scatter=round(jit,2),f_M=round(1.036149e-7*p[3]*p[1]**3,3),circular_chi2=round(c2,1),
        eccentric_fit=ec,gaia_catalogue=dict(P=round(cat.period,4),e=round(cat.eccentricity,3),e_err=round(cat.eccentricity_error,3),K1=round(cat.semi_amplitude_primary,2),K1_err=round(cat.semi_amplitude_primary_error,2),flags=int(cat["flags"])))
# 2 -------- extra Gaia solutions
OUT["extra_gaia_solutions"]=dict(astrometry_origin=GS.astrometry_origin.astype(str).to_dict(),nss_solutions={i:NSS[NSS.source_id==int(i)].solution_type.tolist() for i in IDS},acceleration_solutions=ACC.source_id.astype(str).tolist(),ruwe=GS.ruwe.round(3).to_dict())
# 3 -------- radii and Roche lobes (Andrae et al. 2018 bolometric correction; dust from Gaia GSP-Phot and the Schlafly & Finkbeiner 2011 map)
dust={}
for i,(ra,de) in POS.items():
    p=DATA/f"{i}_irsa_dust.xml"
    if not p.exists(): p.write_text(urllib.request.urlopen(f"https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr={ra}+{de}+equ+j2000&regSize=2.0",timeout=200).read().decode())
    x=p.read_text();dust[i]=dict(EBV_SandF=float(re.search(r"<refPixelValueSandF>\s*([\d.]+)",x).group(1)),EBV_SFD=float(re.search(r"<refPixelValueSFD>\s*([\d.]+)",x).group(1)),A_G_gaia=round(float(GS.loc[int(i),"ag"]),2),galactic_latitude=round(float(GS.loc[int(i),"b"]),1))
OUT["dust"]=dust
bc=lambda T:6.000e-02+6.731e-05*(T-5772)-6.647e-08*(T-5772)**2+2.859e-11*(T-5772)**3-7.197e-15*(T-5772)**4
OUT["radius"]={};RAD={}
for i in IDS:
    T=float(GS.loc[int(i),"teff"]);plx=float(GS.loc[int(i),"parallax"]);pe_=float(GS.loc[int(i),"parallax_error"]);G=float(GS.loc[int(i),"phot_g_mean_mag"])
    AG=[float(GS.loc[int(i),"ag"]),.8*3.1*dust[i]["EBV_SandF"]]     # Gaia GSP-Phot, and all dust in the line of sight (A_G ~ 0.8 A_V)
    g=np.random.default_rng(1);N=200000;TT=g.normal(T,150,N);ag=g.uniform(min(AG),max(AG),N);pp=g.normal(plx,pe_,N)
    R=np.sqrt(10**(-.4*(G-ag+5*np.log10(pp/100)+bc(TT)-4.74)))*(5772/TT)**2
    RAD[i]=(float(np.median(R)),float(np.std(R)));OUT["radius"][i]=dict(teff=round(T),parallax=round(plx,4),parallax_error=round(pe_,4),A_G_range=[round(min(AG),2),round(max(AG),2)],R_median=round(float(np.median(R)),2),R_68=[round(float(x),2) for x in np.percentile(R,[16,84])],parent_R1=PARENT[i]["R1"])
# 4 -------- Gaia light curves; phase 0 = giant nearest us
OUT["light_curves_ppt"]={}
for i,ep in EPH.items():
    PH=Table.read(gaia(i,"EPOCH_PHOTOMETRY"),format="votable");T0=2740+ep["P"]*ep["x"];o={}
    for b in("g","bp","rp"):
        x=fl(PH[b+"_obs_time"]);m=fl(PH[b+"_mag"]);k=np.isfinite(x*m);x,m=x[k],m[k];f=10**(-.4*(m-np.median(m)));ph=2*np.pi*(x-T0)/ep["P"]
        H=np.column_stack([np.ones(len(x))]+[g(j*ph) for j in(1,2,3) for g in(np.cos,np.sin)]);kk=np.ones(len(x),bool)
        for _ in range(5): q=np.linalg.lstsq(H[kk],f[kk],rcond=None)[0];r=f-H@q;kk=abs(r)<4*1.4826*np.median(abs(r[kk]))
        er=np.sqrt(np.diag(np.linalg.inv(H[kk].T@H[kk])*r[kk].var()))/q[0]*1e3;c=q/q[0]*1e3
        o[b]=dict(n=int(kk.sum()),one_per_orbit_cos=round(c[1],1),sin=round(c[2],1),err=round(er[1],1),tidal_2f=round(float(np.hypot(c[3],c[4])),1),tidal_err=round(er[3],1),tidal_phase_deg=round(float(np.degrees(np.arctan2(c[4],c[3]))),1))
    o["tidal_blue_over_red"]=round(o["bp"]["tidal_2f"]/o["rp"]["tidal_2f"],3);OUT["light_curves_ppt"][i]=o
# 5 -------- masses
so=pathlib.Path(tempfile.mkdtemp())/"roche.so";subprocess.run(["gcc","-O3","-ffast-math","-shared","-fPIC","-o",str(so),str(HERE/"roche.c"),"-lm"],check=True)
L=ctypes.CDLL(str(so));_d=np.ctypeslib.ndpointer(dtype=float,flags="C");_c=ctypes.c_double;L.roche.argtypes=[_c]*5+[ctypes.c_int,_d,_d,ctypes.c_int]+[_d]*5;F48=np.arange(48)/48
def rch(q,f,i,be,T,h=2):
    F=np.zeros((48,1));V_=np.zeros(48);S=V_.copy();r=np.zeros(2);L.roche(q,f,np.radians(i),T,be,1,np.array([.64]),np.array([.70]),48,F48,F,V_,S,r);x=F[:,0]/F[:,0].mean()-1;return abs(2e3*(x*np.cos(2*h*np.pi*F48)).mean())
Q=np.exp(np.linspace(np.log(.03),np.log(1.5),10));FL=np.array([.4,.5,.6,.7,.8,.87,.94,1.]);I=np.arange(20,91,10.);BE=np.array([.05,.15,.25])
GT={T:RG((BE,np.log(Q),FL,I),np.array([[[[rch(q,f,i,be,T) for i in I] for f in FL] for q in Q] for be in BE])) for T in(4650,4830)}
egg=lambda q:.49*q**(2/3)/(.6*q**(2/3)+np.log(1+q**(1/3)))
OUT["largest_tidal_signal_ppt_at_parent_fill"]={i:round(max(rch(q,min(1,PARENT[i]["R1"]/PARENT[i]["RL1"]),90,.25,4650) for q in (1.01/2.0,2.02/2.27,2.07/1.73,.3,.5,1.0)),1) for i in IDS}
def mc(i,use,M=2_000_000,seed=0):
    o_=OUT["orbits"][i];g=np.random.default_rng(seed);P=o_["P"];T=4650 if GS.loc[int(i),"teff"]<4740 else 4830
    M1=np.exp(g.uniform(np.log(.15),np.log(3.5),M));ci=g.uniform(0,1,M);si=np.sqrt(1-ci*ci);inc=np.degrees(np.arccos(ci));be=g.uniform(.05,.25,M)
    K=g.normal(o_["K1"],o_["K1_err"],M);fM=1.036149e-7*P*K**3;R1=g.normal(*RAD[i],M);M2=np.maximum(2*fM,1.)
    for _ in range(60): h=(M2*si)**3-fM*(M1+M2)**2;M2=np.clip(M2-h/(3*M2**2*si**3-2*fM*(M1+M2)),.05,200)
    a=4.2083*(P**2*(M1+M2))**(1/3);q=M1/M2;f=R1/(egg(q)*a);ok=(f>=.4)&(f<=1)&(q>=.03)&(q<=1.5)&(inc>=20);ll=np.zeros(M)
    if "tidal" in use:
        A=np.zeros(M);A[ok]=GT[T](np.c_[be[ok],np.log(q[ok]),f[ok],inc[ok]]);g2=OUT["light_curves_ppt"][i]["g"];ll-=.5*((A-g2["tidal_2f"])/np.hypot(g2["tidal_err"],.1*g2["tidal_2f"]))**2
    vb=GS.loc[int(i),"vbroad"]
    if "spin" in use and np.isfinite(vb): ll-=.5*((2*np.pi*R1*6.957e5/(P*86400)*si-np.sqrt(max(vb**2-25,1)))/max(3,float(GS.loc[int(i),"vbroad_error"]) if np.isfinite(GS.loc[int(i),"vbroad_error"]) else 3))**2
    if not ok.any(): return dict(note="no allowed solutions")
    w=np.where(ok,np.exp(ll-ll[ok].max()),0);w/=w.sum();qn=lambda x,d=2:[round(float(y),d) for y in np.interp([.025,.5,.975],np.cumsum(w[np.argsort(x)]),np.sort(x))]
    return dict(giant=qn(M1),companion=qn(M2),tilt=qn(inc,0),lobe_filling=qn(f),best_tidal_model_ppt=round(float(np.interp(.5,np.cumsum(w[np.argsort(A)]),np.sort(A))),1) if "tidal" in use else None,effective_samples=int(1/(w**2).sum()))
OUT["masses_95pc_dark_companion"]={i:{"all":mc(i,("tidal","spin")),"without tidal signal":mc(i,("spin",)),"without line width":mc(i,("tidal",))} for i in IDS}
# 6 -------- hydrogen 860 nm line (Paschen 14) against single giants and ordinary SB1 giant binaries
grid=np.exp(np.arange(n)*D)*lam[0];dv=D*cl;pol=np.vander(np.linspace(-1,1,n),4)
def norm(path):
    y=np.asarray(Table.read(path,format="votable")[0]["flux"],float);y=np.interp(grid,lam,np.where(np.isfinite(y),y,1));b=(grid>847)&(grid<869);k=b
    for _ in range(12): c=pol@np.linalg.lstsq(pol[k],y[k],rcond=None)[0];r=y/c-1;q=max(1.48*np.median(abs(r[k]-np.median(r[k]))),.004);k=b&(r>-q)&(r<3*q)
    return y/c-1
def rot(v,eps=.6):
    m=int(np.ceil(v/dv))+1;o=21;x=np.arange(-m*o,m*o+1)/o*dv/v;k=np.where(abs(x)<1,2*(1-eps)*np.sqrt(np.clip(1-x*x,0,1))+.5*np.pi*eps*(1-x*x),0);b=np.add.reduceat(np.pad(k,(o//2,o-1-o//2)),np.arange(0,len(k)+o-1,o));return b/b.sum()
def pa(z):
    y=1+z;k=((grid>857.6)&(grid<858.6))|((grid>861.0)&(grid<862.2));r=y/np.polyval(np.polyfit(grid[k]-860,y[k],1),grid-860);m=abs(grid-859.8)<.7;return float(np.trapezoid(1-r[m],grid[m])*10)
GQ="SELECT TOP 120 source_id,phot_g_mean_mag,teff,logg,mh,vbroad,rvs_spec_sig_to_noise,rv_renormalised_gof,ruwe,ag,b FROM gaiadr4.gaia_source WHERE teff BETWEEN 4450 AND 5050 AND logg BETWEEN 2.1 AND 3.0 AND mh BETWEEN -0.35 AND 0.25 AND phot_g_mean_mag BETWEEN 8.5 AND 11.5 AND rvs_spec_sig_to_noise>100 AND ruwe<1.2 AND fraction_double_lined=0 AND ABS(b)>12 ORDER BY random_index"
CQ="""SELECT TOP 40 n.source_id,n.period,n.semi_amplitude_primary AS k1,g.phot_g_mean_mag AS g,g.teff,g.logg,g.mh,g.rvs_spec_sig_to_noise AS sn,g.vbroad,g.phot_variable_best_class AS var FROM gaiadr4.nss_two_body_orbit AS n JOIN gaiadr4.gaia_source AS g ON g.source_id=n.source_id WHERE n.solution_type='SB1' AND n.period BETWEEN 8 AND 30 AND n.semi_amplitude_primary BETWEEN 45 AND 100 AND n.eccentricity<0.1 AND g.phot_g_mean_mag BETWEEN 11 AND 13.3 AND g.teff BETWEEN 4450 AND 5050 AND g.logg<3.0 AND g.rvs_spec_sig_to_noise BETWEEN 20 AND 90 ORDER BY g.random_index"""
GI=tap(GQ,"single_giants.csv").head(70);CB=tap(CQ,"control_binaries.csv");CB=CB[~CB.source_id.astype(str).isin(list(IDS)+["5614271783517764480"])]
GZ=[np.convolve(norm(gaia(i,"MEAN_SPECTRUM_RVS")),rot(30),"same") for i in GI.source_id.astype(str)]
Xg=np.column_stack([np.ones(len(GI)),GI.teff-4700,GI.logg-2.5,GI.mh]);yg=np.array([pa(z) for z in GZ]);cg=np.linalg.lstsq(Xg,yg,rcond=None)[0];sg=float((yg-Xg@cg).std(ddof=4))
pred=lambda T,lg,mh:float(cg@[1,T-4700,lg-2.5,mh])
cres=np.array([pa(norm(gaia(str(r.source_id),"MEAN_SPECTRUM_RVS")))-pred(r.teff,r.logg,r.mh) for _,r in CB.iterrows() if gaia(str(r.source_id),"MEAN_SPECTRUM_RVS").stat().st_size>500])
cmed=float(np.median(cres));csd=float(1.4826*np.median(abs(cres-cmed)))
HOT={"7279":"6694639058411987456","7520":"4571475263291931904","8168":"4838503348705343360","8514":"1287340825490042752","8544":"3300153918496727168","12586":"1668737391706400768"}
TPL={k:norm(gaia(v,"MEAN_SPECTRUM_RVS")) for k,v in HOT.items()}
MSMAP={1.5:["7279"],1.7:["7520"],1.9:["8168"],2.0:["8514"],2.5:["8544","12586"]};MSTR={1.5:(7000,1.6),1.7:(7600,1.75),1.9:(8200,1.9),2.0:(8600,2.0),2.5:(10500,2.3)}
lb=np.linspace(847e-9,871e-9,200);B=lambda T:np.trapezoid(1/lb**5/(np.exp(6.626e-34*2.998e8/(lb*1.381e-23*T))-1),lb)
def epoch_noise(i,nb=200):
    s=Star(str(gaia(i,"EPOCH_SPECTRUM_RVS")),str(gaia(i,"EPOCH_PARAMETERS_RVS_SINGLE")),IDS[i]).fit();g=np.random.default_rng(7);out=[]
    for _ in range(nb):
        acc=np.zeros(n);wt=np.zeros(n)
        for e in g.integers(0,s.N,s.N):
            y=s.F[e]/s.norm[e]-1;w=s.W[e]*s.norm[e]**2;ok=w>0;rest=lam/(1+s.v1[e]/cl);yi=np.interp(grid,rest[ok],y[ok],left=np.nan,right=np.nan);wi=np.interp(grid,rest[ok],w[ok],left=0,right=0);k=np.isfinite(yi);acc[k]+=yi[k]*wi[k];wt[k]+=wi[k]
        out.append(pa(np.where(wt>0,acc/np.maximum(wt,1e-9),0)))
    return float(np.std(out))
OUT["hydrogen_line"]=dict(single_giants=len(GI),scatter_single_giants=round(sg,3),control_binaries=len(cres),control_median=round(cmed,3),control_robust_sd=round(csd,3),control_residuals=[round(float(x),3) for x in cres],targets={})
for i in IDS:
    T,lg,mh=float(GS.loc[int(i),"teff"]),float(GS.loc[int(i),"logg"]),float(GS.loc[int(i),"mh"]);res=pa(norm(gaia(i,"MEAN_SPECTRUM_RVS")))-pred(T,lg,mh);nz=epoch_noise(i);sd=float(np.hypot(csd,nz));ms={}
    lo,hi=OUT["radius"][i]["R_68"]
    for m in MSTR:
        T2,R2=MSTR[m];shares=[R2**2*B(T2)/(R2**2*B(T2)+R1**2*B(T)) for R1 in (hi,lo)];tp=np.convolve(np.mean([TPL[k] for k in MSMAP[m]],0),rot(100),"same")
        sh_=[float(np.median([pa((1-f)*z+f*tp)-pa(z) for z in GZ])) for f in shares]
        ms[str(m)]=dict(light_share_860nm=[round(x,3) for x in shares],expected_rise=[round(x,3) for x in sh_],sigma_against=[round((cmed+x-res)/sd,1) for x in sh_])
    OUT["hydrogen_line"]["targets"][i]=dict(residual=round(res,3),noise_from_visits=round(nz,3),in_control_sd=round((res-cmed)/sd,1),normal_star_companion=ms)
(HERE/"results.json").write_text(json.dumps(OUT,indent=1,default=float)+"\n");print(json.dumps(OUT,indent=1,default=float))
