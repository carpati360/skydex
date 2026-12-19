#!/usr/bin/env python3
"""Follow-up audit of the three non-VCC Gaia DR4 ellipsoidal compact-companion candidates
(Gaia DR4 4302505002297183872, 579721530130028032, 5614271783517764480).
Usage: python3 audit.py [data_folder]      needs numpy, scipy, pandas, astropy and gcc.
First run downloads about 190 small files from the Gaia archive and IRSA (an hour or more when the Gaia server is slow); then about 3 minutes.
 1 orbits from Gaia velocities        2 outer bodies (Gaia sky-motion solutions; velocity drift of 5614...4480)
 3 dust: parent's SED values against the whole dust column       4 giant radii from distance and temperature
 5 Gaia G/BP/RP light curves          6 masses (orbit + radius + Roche lobe + tidal signal + line width, dark companion)
 7 hydrogen 860 nm line: hot-companion test against 70 single giants and 37 control binaries
 8 calcium triplet strength           9 second set of lines (sb2.py) with wrong-phase and control-binary calibration"""
import sys,os,io,json,time,ctypes,subprocess,tempfile,pathlib,urllib.request,urllib.parse,re,warnings
import numpy as np,pandas as pd
from astropy.table import Table
from scipy.optimize import least_squares,brentq
from scipy.interpolate import RegularGridInterpolator as RG
warnings.filterwarnings("ignore")
HERE=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
from sb2 import Star,sh,lam,n,D,cl
DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");DATA.mkdir(parents=True,exist_ok=True);OUT={}
IDS={"4302505002297183872":15.3304,"579721530130028032":12.2493,"5614271783517764480":20.8726}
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
GS=tap(f"SELECT source_id,astrometry_origin,parallax,phot_g_mean_mag,bp_rp,vbroad,vbroad_error,rvs_spec_sig_to_noise,teff,logg,mh,ag,l,b,phot_variable_best_class FROM gaiadr4.gaia_source WHERE source_id IN ({ids})","targets_gaia_source.csv").set_index("source_id")
NSS=tap(f"SELECT source_id,solution_type,period,period_error,eccentricity,semi_amplitude_primary,semi_amplitude_primary_error,inclination,semi_major_axis,semi_major_axis_error,arg_periastron,t_periastron,parallax,parallax_error,significance,flags FROM gaiadr4.nss_two_body_orbit WHERE source_id IN ({ids})","targets_nss_two_body_orbit.csv")
ACC=tap(f"SELECT source_id,solution_type,significance,parallax,parallax_error,acceleration_ra,acceleration_ra_error,acceleration_dec,acceleration_dec_error,derivative_acceleration_ra,derivative_acceleration_ra_error,derivative_acceleration_dec,derivative_acceleration_dec_error FROM gaiadr4.nss_acceleration_astro WHERE source_id IN ({ids})","targets_nss_acceleration_astro.csv")
# 1 -------- orbits
def rv(i):
    E=Table.read(gaia(i,"EPOCH_PARAMETERS_RVS_SINGLE"),format="votable");t=fl(E["obs_time_rv"])+np.nan_to_num(fl(E["obs_time_bary_corr"]))/86400e9;v=fl(E["radial_velocity"]);e=fl(E["radial_velocity_error"]);k=np.isfinite(t*v*e);return t[k],v[k],e[k]
def kep(t,P,ecc,om,tp):
    M=2*np.pi*(t-tp)/P;Ea=M.copy()
    for _ in range(60): Ea=Ea-(Ea-ecc*np.sin(Ea)-M)/(1-ecc*np.cos(Ea))
    nu=2*np.arctan2(np.sqrt(1+ecc)*np.sin(Ea/2),np.sqrt(1-ecc)*np.cos(Ea/2));return np.cos(nu+om)+ecc*np.cos(om)
def fit(t,v,w,P0,extra=None,nx=0):
    best=None
    for x in np.arange(8)/8:
        f=lambda p:(v-p[0]-p[1]*np.sin(2*np.pi*((t-2740)/p[3]-p[2]))-(extra(t,p[4:]) if extra else 0))/w
        r=least_squares(f,[np.median(v),np.ptp(v)/2,x,P0]+[1.]*nx,x_scale=[1,1,.01,P0*1e-4]+[1]*nx)
        if best is None or r.cost<best.cost: best=r
    p=best.x.copy();cov=np.linalg.inv(best.jac.T@best.jac)
    if p[1]<0: p[1]*=-1;p[2]+=.5
    return p,np.sqrt(np.diag(cov)),2*best.cost
OUT["orbits"]={};EPH={}
for i,P0 in IDS.items():
    t,v,e=rv(i);jit=0.
    for _ in range(20):
        p,pe,c2=fit(t,v,np.hypot(e,jit),P0);r=v-p[0]-p[1]*np.sin(2*np.pi*((t-2740)/p[3]-p[2]));g=lambda s:np.sum(r**2/(e**2+s**2))-(len(t)-4)
        nj=brentq(g,0,200) if g(0)>0 else 0.
        if abs(nj-jit)<.01: break
        jit=nj
    EPH[i]=dict(P=p[3],x=p[2],gam=p[0],K=p[1],jit=jit)
    OUT["orbits"][i]=dict(visits=len(t),P=round(p[3],4),P_err=round(pe[3],4),K1=round(p[1],2),K1_err=round(pe[1],2),gamma=round(p[0],2),gamma_err=round(pe[0],2),extra_scatter=round(jit,2),f_M=round(1.036149e-7*p[3]*p[1]**3,3),
        gaia_catalogue=NSS[(NSS.source_id==int(i))&(NSS.solution_type=="SB1")][["period","semi_amplitude_primary","semi_amplitude_primary_error","flags"]].round(4).to_dict("records")[0])
# 2 -------- outer bodies
o5=NSS[(NSS.source_id==5614271783517764480)&(NSS.solution_type!="SB1")].iloc[0];a=ACC.iloc[0]
OUT["outer_body_5614271783517764480_gaia"]=dict(solution=o5.solution_type,P_d=round(o5.period,1),P_err=round(o5.period_error,1),e=round(o5.eccentricity,3),inclination=round(o5.inclination,1),a0_mas=round(o5.semi_major_axis,3),a0_err=round(o5.semi_major_axis_error,3),parallax=round(o5.parallax,4),parallax_err=round(o5.parallax_error,4),significance=round(o5.significance,2))
Po,eo,omo,tpo=o5.period,o5.eccentricity,np.radians(o5.arg_periastron),2739.375+o5.t_periastron     # DR4 times count from J2017.5 = 2739.375 in Gaia days
Kp=2*np.pi*o5.semi_major_axis/o5.parallax*np.sin(np.radians(o5.inclination))/(Po/365.25*np.sqrt(1-eo**2))*1.495978707e8/3.15576e7
t,v,e=rv("5614271783517764480");w=np.hypot(e,EPH["5614271783517764480"]["jit"]);rr={}
for nm,ex,nx in (("no drift",None,0),("straight-line drift",lambda t,q:q[0]*(t-2740)/1000,1),("Gaia outer orbit, size fitted",lambda t,q:q[0]*kep(t,Po,eo,omo,tpo),1),("Gaia outer orbit, size from sky motion",lambda t,q:Kp*kep(t,Po,eo,omo,tpo),0)):
    p,pe,c2=fit(t,v,w,20.8726,ex,nx);rr[nm]=dict(chi2=round(c2,1),extra=[round(float(x),2) for x in p[4:]],extra_err=[round(float(x),2) for x in pe[4:]])
days=np.unique(np.floor(t));jk=np.array([fit(t[np.floor(t)!=d],v[np.floor(t)!=d],w[np.floor(t)!=d],20.8726,lambda t,q:q[0]*kep(t,Po,eo,omo,tpo),1)[0][4] for d in days])
rr["Gaia outer orbit, size fitted"]["leave_one_day_out_error"]=round(float(np.sqrt((len(days)-1)/len(days)*np.sum((jk-jk.mean())**2))),2)
m3=brentq(lambda m:m**3/(2.0+1.3+m)**2-(o5.semi_major_axis/o5.parallax)**3/(Po/365.25)**2,.01,10)
OUT["outer_body_5614271783517764480_velocities"]=dict(predicted_K_from_sky_motion=round(Kp,2),fits=rr,third_body_mass_if_faint_for_inner_pair_3_3_Msun=round(m3,2))
OUT["outer_body_4302505002297183872_gaia"]=dict(solution=a.solution_type,significance=round(a.significance,2),parallax=round(a.parallax,4),acceleration_mas_yr2=[round(a.acceleration_ra,4),round(a.acceleration_ra_error,4),round(a.acceleration_dec,4),round(a.acceleration_dec_error,4)],jerk_mas_yr3=[round(a.derivative_acceleration_ra,4),round(a.derivative_acceleration_ra_error,4),round(a.derivative_acceleration_dec,4),round(a.derivative_acceleration_dec_error,4)])
OUT["astrometry_origin_in_gaia_source"]=GS.astrometry_origin.astype(str).to_dict()
# 3 -------- dust column
dust={};SED={"4302505002297183872":(3.1,3.6),"579721530130028032":(1.9,1.6),"5614271783517764480":(2.7,2.5)}   # parent's bundle.json: single and binary SED fits, both at Teff 6500 K
POS={"4302505002297183872":(293.732676,9.832586),"579721530130028032":(138.981185,5.116144),"5614271783517764480":(115.303377,-25.062645)}
for i,(ra,de) in POS.items():
    p=DATA/f"{i}_irsa_dust.xml"
    if not p.exists(): p.write_text(urllib.request.urlopen(f"https://irsa.ipac.caltech.edu/cgi-bin/DUST/nph-dust?locstr={ra}+{de}+equ+j2000&regSize=2.0",timeout=200).read().decode())
    x=p.read_text();sf=float(re.search(r"<refPixelValueSandF>\s*([\d.]+)",x).group(1));sfd=float(re.search(r"<refPixelValueSFD>\s*([\d.]+)",x).group(1))
    dust[i]=dict(EBV_SandF=sf,EBV_SFD=sfd,A_V_whole_column=[round(3.1*sf,2),round(3.1*sfd,2)],A_V_parent_SED_single_and_binary=SED[i],A_G_gaia_gspphot=round(float(GS.loc[int(i),"ag"]),2),galactic_latitude=round(float(GS.loc[int(i),"b"]),1))
OUT["dust"]=dust
# 4 -------- radii (Andrae et al. 2018 bolometric correction)
bc=lambda T:6.000e-02+6.731e-05*(T-5772)-6.647e-08*(T-5772)**2+2.859e-11*(T-5772)**3-7.197e-15*(T-5772)**4
PLX={"4302505002297183872":[float(a.parallax),.5888],"579721530130028032":[float(GS.loc[579721530130028032,"parallax"]),1.0127],"5614271783517764480":[float(o5.parallax),.492]}   # DR4, DR3
AGs={i:[float(GS.loc[int(i),"ag"]),.8*dust[i]["A_V_whole_column"][0]] for i in IDS};OUT["radius"]={}
for i in IDS:
    T=float(GS.loc[int(i),"teff"]);rs=[float(np.sqrt(10**(-.4*(GS.loc[int(i),"phot_g_mean_mag"]-ag+5*np.log10(p/100)+bc(TT)-4.74)))*(5772/TT)**2) for p in PLX[i] for ag in AGs[i] for TT in(T-150,T,T+150)]
    OUT["radius"][i]=dict(teff=round(T),parallaxes_DR4_DR3=PLX[i],A_G_used=[round(x,2) for x in AGs[i]],R_range=[round(min(rs),1),round(max(rs),1)])
r5=[float(np.sqrt(10**(-.4*(GS.loc[5614271783517764480,"phot_g_mean_mag"]-ag+5*np.log10(PLX["5614271783517764480"][0]/100)+bc(4670)-4.74)))*(5772/4670)**2) for ag in AGs["5614271783517764480"]];OUT["radius"]["5614271783517764480"]["R_DR4_parallax"]=[round(min(r5),1),round(max(r5),1)]
# 5 -------- Gaia light curves; phase 0 = giant nearest us
OUT["light_curves_ppt"]={}
for i,ep in EPH.items():
    PH=Table.read(gaia(i,"EPOCH_PHOTOMETRY"),format="votable");o={}
    T0=2740+ep["P"]*(ep["x"]+.25)-ep["P"]/4    # max recession at phase x+0.25 of the sine; giant nearest us a quarter period earlier
    for b in("g","bp","rp"):
        x=fl(PH[b+"_obs_time"]);m=fl(PH[b+"_mag"]);k=np.isfinite(x*m);x,m=x[k],m[k];f=10**(-.4*(m-np.median(m)));ph=2*np.pi*(x-T0)/ep["P"]
        H=np.column_stack([np.ones(len(x))]+[g(j*ph) for j in(1,2,3) for g in(np.cos,np.sin)]);kk=np.ones(len(x),bool)
        for _ in range(5): q=np.linalg.lstsq(H[kk],f[kk],rcond=None)[0];r=f-H@q;kk=abs(r)<4*1.4826*np.median(abs(r[kk]))
        er=np.sqrt(np.diag(np.linalg.inv(H[kk].T@H[kk])*r[kk].var()))/q[0]*1e3;c=q/q[0]*1e3
        o[b]=dict(n=int(kk.sum()),one_per_orbit_cos=round(c[1],1),sin=round(c[2],1),err=round(er[1],1),tidal_2f=round(float(np.hypot(c[3],c[4])),1),tidal_err=round(er[3],1))
    o["tidal_blue_over_red"]=round(o["bp"]["tidal_2f"]/o["rp"]["tidal_2f"],3);OUT["light_curves_ppt"][i]=o
# 6 -------- masses
so=pathlib.Path(tempfile.mkdtemp())/"roche.so";subprocess.run(["gcc","-O3","-ffast-math","-shared","-fPIC","-o",str(so),str(HERE/"roche.c"),"-lm"],check=True)
L=ctypes.CDLL(str(so));_d=np.ctypeslib.ndpointer(dtype=float,flags="C");_c=ctypes.c_double;L.roche.argtypes=[_c]*5+[ctypes.c_int,_d,_d,ctypes.c_int]+[_d]*5;F48=np.arange(48)/48
def rch(q,f,i,be,T,h=2):
    F=np.zeros((48,1));V_=np.zeros(48);S=V_.copy();r=np.zeros(2);L.roche(q,f,np.radians(i),T,be,1,np.array([.64]),np.array([.70]),48,F48,F,V_,S,r);x=F[:,0]/F[:,0].mean()-1;return abs(2e3*(x*np.cos(2*h*np.pi*F48)).mean())
Q=np.exp(np.linspace(np.log(.05),np.log(1.5),9));FL=np.array([.5,.6,.7,.8,.87,.94,1.]);I=np.arange(20,91,10.);BE=np.array([.05,.15,.25])
GT={T:RG((BE,np.log(Q),FL,I),np.array([[[[rch(q,f,i,be,T) for i in I] for f in FL] for q in Q] for be in BE])) for T in(4650,4880)}
OUT["one_per_orbit_from_tidal_shape_ppt"]={f"q {q} fill {f} i {i}":round(rch(q,f,i,.15,4650,1),1) for q,f,i in((.7,.83,74),(.7,.92,80),(.7,1.,90))}
egg=lambda q:.49*q**(2/3)/(.6*q**(2/3)+np.log(1+q**(1/3)))
lc=OUT["light_curves_ppt"];o_=OUT["orbits"]
INP={"4302505002297183872":dict(R=(10.8,.6),T=4880,vs=(27,4)),"579721530130028032":dict(R=(8.3,.7),T=4650,vs=(31.6,3)),"5614271783517764480 (DR4 distance)":dict(R=(17.3,1.6),T=4650,vs=(29,4)),"5614271783517764480 (DR3 distance)":dict(R=(13.9,1.3),T=4650,vs=(29,4))}
def mc(i,p,use,M=2_000_000,seed=0):
    g=np.random.default_rng(seed);P=o_[i]["P"];M1=np.exp(g.uniform(np.log(.2),np.log(3.5),M));ci=g.uniform(0,1,M);si=np.sqrt(1-ci*ci);inc=np.degrees(np.arccos(ci));be=g.uniform(.05,.25,M)
    K=g.normal(o_[i]["K1"],o_[i]["K1_err"],M);fM=1.036149e-7*P*K**3;R1=g.normal(*p["R"],M);M2=np.maximum(2*fM,1.)
    for _ in range(60): h=(M2*si)**3-fM*(M1+M2)**2;M2=np.clip(M2-h/(3*M2**2*si**3-2*fM*(M1+M2)),.05,200)
    a=4.2083*(P**2*(M1+M2))**(1/3);q=M1/M2;f=R1/(egg(q)*a);ok=(f>=.5)&(f<=1)&(q>=.05)&(q<=1.5)&(inc>=20);ll=np.zeros(M)
    if "tidal" in use:
        A=np.zeros(M);A[ok]=GT[p["T"]](np.c_[be[ok],np.log(q[ok]),f[ok],inc[ok]]);g2=lc[i]["g"];ll-=.5*((A-g2["tidal_2f"])/np.hypot(g2["tidal_err"],.1*g2["tidal_2f"]))**2
    if "spin" in use: ll-=.5*((2*np.pi*R1*6.957e5/(P*86400)*si-p["vs"][0])/p["vs"][1])**2
    w=np.where(ok,np.exp(ll-ll[ok].max()),0);w/=w.sum();qn=lambda x,d=2:[round(float(y),d) for y in np.interp([.025,.5,.975],np.cumsum(w[np.argsort(x)]),np.sort(x))]
    return dict(giant=qn(M1),companion=qn(M2),tilt=qn(inc,0),lobe_filling=qn(f))
OUT["masses_95pc_dark_companion"]={k:{"all":mc(k.split()[0],p,("tidal","spin")),"without tidal signal":mc(k.split()[0],p,("spin",)),"without line width":mc(k.split()[0],p,("tidal",))} for k,p in INP.items()}
# 7 -------- hydrogen 860 nm line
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
GI=tap(GQ,"single_giants.csv").head(70)
CQ="""SELECT TOP 40 n.source_id,n.period,n.semi_amplitude_primary AS k1,g.phot_g_mean_mag AS g,g.teff,g.logg,g.mh,g.rvs_spec_sig_to_noise AS sn,g.vbroad,g.phot_variable_best_class AS var FROM gaiadr4.nss_two_body_orbit AS n JOIN gaiadr4.gaia_source AS g ON g.source_id=n.source_id WHERE n.solution_type='SB1' AND n.period BETWEEN 8 AND 30 AND n.semi_amplitude_primary BETWEEN 45 AND 100 AND n.eccentricity<0.1 AND g.phot_g_mean_mag BETWEEN 11 AND 13.3 AND g.teff BETWEEN 4450 AND 5050 AND g.logg<3.0 AND g.rvs_spec_sig_to_noise BETWEEN 20 AND 90 ORDER BY g.random_index"""
CB=tap(CQ,"control_binaries.csv");CB=CB[CB.source_id!=5614271783517764480]
GZ=[np.convolve(norm(gaia(i,"MEAN_SPECTRUM_RVS")),rot(30),"same") for i in GI.source_id.astype(str)]
Xg=np.column_stack([np.ones(len(GI)),GI.teff-4700,GI.logg-2.5,GI.mh]);yg=np.array([pa(z) for z in GZ]);cg=np.linalg.lstsq(Xg,yg,rcond=None)[0];sg=float((yg-Xg@cg).std(ddof=4))
pred=lambda T,lg,mh:float(cg@[1,T-4700,lg-2.5,mh])
cres=[]
for _,r in CB.iterrows():
    p=gaia(str(r.source_id),"MEAN_SPECTRUM_RVS")
    if p.exists() and p.stat().st_size>500: cres.append(pa(norm(p))-pred(r.teff,r.logg,r.mh))
cres=np.array(cres);cmed=float(np.median(cres));csd=float(1.4826*np.median(abs(cres-cmed)))
HOT={"7279":"6694639058411987456","7520":"4571475263291931904","8168":"4838503348705343360","8514":"1287340825490042752","8544":"3300153918496727168","12586":"1668737391706400768","13057":"4344348360366581376","14275":"6746415748160423168","15400":"3530851111774637440"}
TPL={k:norm(gaia(v,"MEAN_SPECTRUM_RVS")) for k,v in HOT.items()}
MSMAP={1.5:["7279"],1.7:["7520"],1.9:["8168"],2.0:["8514"],2.5:["8544","12586"],3.0:["12586"],3.3:["13057"],4.0:["14275"],4.3:["15400"]}    # mid main sequence: 7000, 7600, 8200, 8600, 10500, 12000, 13100, 14500, 15000 K
MSTR={1.5:(7000,1.6),1.7:(7600,1.75),1.9:(8200,1.9),2.0:(8600,2.0),2.5:(10500,2.3),3.0:(12000,2.6),3.3:(13066,2.63),4.0:(14500,3.0),4.3:(15000,3.1)}
lb=np.linspace(847e-9,871e-9,200);B=lambda T:np.trapezoid(1/lb**5/(np.exp(6.626e-34*2.998e8/(lb*1.381e-23*T))-1),lb)
RANGE={"4302505002297183872":((2.5,3.0,3.3,4.0,4.3),(10.0,11.0)),"579721530130028032":((1.5,1.7,1.9,2.0),(7.7,8.9)),"5614271783517764480":((1.7,1.9,2.0),(12.2,19.4))}
def epoch_noise(i,nb=200):
    s=Star(str(gaia(i,"EPOCH_SPECTRUM_RVS")),str(gaia(i,"EPOCH_PARAMETERS_RVS_SINGLE")),IDS[i]).fit();g=np.random.default_rng(7);out=[]
    for _ in range(nb):
        acc=np.zeros(n);wt=np.zeros(n)
        for e in g.integers(0,s.N,s.N):
            y=s.F[e]/s.norm[e]-1;w=s.W[e]*s.norm[e]**2;ok=w>0;rest=lam/(1+s.v1[e]/cl);yi=np.interp(grid,rest[ok],y[ok],left=np.nan,right=np.nan);wi=np.interp(grid,rest[ok],w[ok],left=0,right=0);k=np.isfinite(yi);acc[k]+=yi[k]*wi[k];wt[k]+=wi[k]
        out.append(pa(np.where(wt>0,acc/np.maximum(wt,1e-9),0)))
    return float(np.std(out)),s
OUT["hydrogen_line"]=dict(single_giants=len(GI),scatter_single_giants=round(sg,3),control_binaries=len(cres),control_median=round(cmed,3),control_robust_sd=round(csd,3),control_residuals=[round(float(x),3) for x in cres],targets={});ST={}
for i in IDS:
    T,lg,mh=float(GS.loc[int(i),"teff"]),float(GS.loc[int(i),"logg"]),float(GS.loc[int(i),"mh"]);res=pa(norm(gaia(i,"MEAN_SPECTRUM_RVS")))-pred(T,lg,mh);nz,ST[i]=epoch_noise(i);sd=float(np.hypot(csd,nz));ms={}
    for m in RANGE[i][0]:
        T2,R2=MSTR[m];sh_=[];shares=[]
        for R1 in RANGE[i][1]:
            f=R2**2*B(T2)/(R2**2*B(T2)+R1**2*B(T));shares.append(round(f,3));tp=np.convolve(np.mean([TPL[k] for k in MSMAP[m]],0),rot(100),"same");sh_.append(float(np.median([pa((1-f)*z+f*tp)-pa(z) for z in GZ])))
        ms[str(m)]=dict(light_share_860nm=shares,expected_rise=[round(x,3) for x in sh_],sigma_against=[round((cmed+x-res)/sd,1) for x in sh_])
    OUT["hydrogen_line"]["targets"][i]=dict(residual=round(res,3),noise_from_visits=round(nz,3),normal_star_companion=ms)
# narrower index (mean depth within 0.4 nm, continuum 0.65-1.05 nm away, in Angstrom over 8 A): less sensitive, since hot stars' Paschen wings reach its continuum
def pa_narrow(z):
    y=1+z;d=abs(grid-859.8);return float((1-y[d<=.4].mean()/y[(d>=.65)&(d<=1.05)].mean())*8.0)
yn=np.array([pa_narrow(z) for z in GZ]);cn=np.linalg.lstsq(Xg,yn,rcond=None)[0]
rn=np.array([pa_narrow(norm(gaia(str(r.source_id),"MEAN_SPECTRUM_RVS")))-float(cn@[1,r.teff-4700,r.logg-2.5,r.mh]) for _,r in CB.iterrows() if gaia(str(r.source_id),"MEAN_SPECTRUM_RVS").stat().st_size>500])
s4=ST["4302505002297183872"];s4.fit();g4=np.random.default_rng(7);nn=[]
for _ in range(200):
    acc=np.zeros(n);wt=np.zeros(n)
    for e in g4.integers(0,s4.N,s4.N):
        y=s4.F[e]/s4.norm[e]-1;w_=s4.W[e]*s4.norm[e]**2;ok=w_>0;rest=lam/(1+s4.v1[e]/cl);yi=np.interp(grid,rest[ok],y[ok],left=np.nan,right=np.nan);wi=np.interp(grid,rest[ok],w_[ok],left=0,right=0);k=np.isfinite(yi);acc[k]+=yi[k]*wi[k];wt[k]+=wi[k]
    nn.append(pa_narrow(np.where(wt>0,acc/np.maximum(wt,1e-9),0)))
nsd=float(np.hypot(1.4826*np.median(abs(rn-np.median(rn))),np.std(nn)))
cmp_={}
for m,ids,f in (("2.5",MSMAP[2.5],.275),("4.0",MSMAP[4.0],.53)):
    tp=np.convolve(np.mean([TPL[k] for k in ids],0),rot(100),"same");a=float(np.median([pa((1-f)*z+f*tp)-pa(z) for z in GZ]));b=float(np.median([pa_narrow((1-f)*z+f*tp)-pa_narrow(z) for z in GZ]))
    cmp_[m+" Msun beside 4302505002297183872"]=dict(wide_rise=round(a,3),wide_signal_to_noise=round(a/float(np.hypot(csd,OUT["hydrogen_line"]["targets"]["4302505002297183872"]["noise_from_visits"])),1),narrow_rise=round(b,3),narrow_signal_to_noise=round(b/nsd,1))
OUT["hydrogen_line"]["narrow_index_comparison"]=dict(noise_4302_from_visits=round(float(np.std(nn)),3),control_robust_sd=round(float(1.4826*np.median(abs(rn-np.median(rn)))),3),cases=cmp_)
# 8 -------- calcium triplet strength (Gaia mean spectra), relative to single giants
def ew23(z):
    y=1+z;k=np.any([(grid>a)&(grid<b) for a,b in((847.6,848.6),(856.5,858.3),(862.8,863.8),(868.2,868.8))],0);r=y/np.polyval(np.polyfit(grid[k]-858,y[k],1),grid-858);return float(sum(np.trapezoid(1-r[abs(grid-L)<.55],grid[abs(grid-L)<.55])*10 for L in(854.444,866.452)))
ye=np.array([ew23(norm(gaia(i,"MEAN_SPECTRUM_RVS"))) for i in GI.source_id.astype(str)]);ce=np.linalg.lstsq(Xg,ye,rcond=None)[0];rat=lambda e,T,lg,mh:e/float(ce@[1,T-4700,lg-2.5,mh])
crat=[rat(ew23(norm(gaia(str(r.source_id),"MEAN_SPECTRUM_RVS"))),r.teff,r.logg,r.mh) for _,r in CB.iterrows() if gaia(str(r.source_id),"MEAN_SPECTRUM_RVS").stat().st_size>500]
OUT["calcium_strength_ratio"]=dict(single_giant_scatter=round(float((ye-Xg@ce).std(ddof=4)/ye.mean()),3),control_binaries=[round(float(np.median(crat)),3),round(float(1.4826*np.median(abs(np.array(crat)-np.median(crat)))),3),len(crat)],
    targets={i:round(rat(ew23(norm(gaia(i,"MEAN_SPECTRUM_RVS"))),float(GS.loc[int(i),"teff"]),float(GS.loc[int(i),"logg"]),float(GS.loc[int(i),"mh"])),3) for i in IDS},hot_stars_same_windows={k:round(ew23(v),2) for k,v in TPL.items()})
# 9 -------- second set of lines (template 5559 K, blurred 50 km/s): true phase, wrong phases, control binaries
G5=np.convolve(norm(gaia("3779486081343943296","MEAN_SPECTRUM_RVS")),rot(50),"same");KG=np.arange(-40,161,10.)
def phase(s,i):
    t,_,_=rv(i);E=Table.read(gaia(i,"EPOCH_PARAMETERS_RVS_SINGLE"),format="votable");S=Table.read(gaia(i,"EPOCH_SPECTRUM_RVS"),format="votable");m={int(a):k for k,a in enumerate(E["transit_id"])}
    S=S[[int(a) in m for a in S["transit_id"]]];E=E[[m[int(a)] for a in S["transit_id"]]];tt=fl(E["obs_time_rv"])+np.nan_to_num(fl(E["obs_time_bary_corr"]))/86400e9
    F=np.array([np.asarray(r["flux"],float) for r in S]);k=np.isfinite(fl(E["radial_velocity"])*fl(E["radial_velocity_error"])*tt)&np.isfinite(F).sum(1).astype(bool);tt=tt[k]
    xs=np.linspace(0,1,4001);d=[np.sum((np.sin(2*np.pi*((tt-2740)/IDS.get(i,0)-x))-s.s)**2) for x in xs];return 2*np.pi*((tt-2740)/IDS.get(i,0)-xs[int(np.argmin(d))])
offs=np.radians([a for a in range(0,360,10) if 40<a<140 or 220<a<320]);OUT["second_lines"]={}
for i,s in ST.items():
    s.fit();g=np.array([s.amp(G5,k) for k in KG]);sgm=g[:,0]/g[:,1];ph=phase(s,i);nul=[]
    for d_ in offs: sd_=np.sin(ph+d_);h=np.array([s.amp(G5,0,v2=s.gam-k*sd_) for k in KG]);nul.append(float((h[:,0]/h[:,1]).max()))
    fast=s.W*(abs(s.s)>.6)[:,None];s.fit(W=fast);gf=np.array([s.amp(G5,k) for k in KG]);s.fit()
    OUT["second_lines"][i]=dict(formal_sigma=round(float(sgm.max()),1),K2=float(KG[sgm.argmax()]),light=round(float(g[sgm.argmax(),0]),3),fast_visits_sigma=round(float((gf[:,0]/gf[:,1]).max()),1),wrong_phase_sigma_median_max=[round(float(np.median(nul)),1),round(float(max(nul)),1)])
cs=[]
for _,r in CB.head(16).iterrows():
    try: s=Star(str(gaia(str(r.source_id),"EPOCH_SPECTRUM_RVS")),str(gaia(str(r.source_id),"EPOCH_PARAMETERS_RVS_SINGLE")),float(r.period)).fit();g=np.array([s.amp(G5,k) for k in KG]);cs.append(round(float((g[:,0]/g[:,1]).max()),1))
    except Exception: pass
OUT["second_lines_control_binaries_formal_sigma"]=sorted(cs)
# 10 ------- blue-to-red ratio of the tidal signal in ordinary ellipsoidal giant binaries (Gaia variability class ECL)
eb={}
for _,r in CB[CB["var"]=="ECL"].iterrows():
    PH=Table.read(gaia(str(r.source_id),"EPOCH_PHOTOMETRY"),format="votable");a2={}
    for b in("bp","rp"):
        x=fl(PH[b+"_obs_time"]);m=fl(PH[b+"_mag"]);k=np.isfinite(x*m);x,m=x[k],m[k];f=10**(-.4*(m-np.median(m)));ph=2*np.pi*x/r.period
        H=np.column_stack([np.ones(len(x))]+[g(j*ph) for j in(1,2,3) for g in(np.cos,np.sin)]);kk=np.ones(len(x),bool)
        for _ in range(5): q=np.linalg.lstsq(H[kk],f[kk],rcond=None)[0];rr_=f-H@q;kk=abs(rr_)<4*1.4826*np.median(abs(rr_[kk]))
        a2[b]=np.hypot(q[3],q[4])/q[0]
    eb[str(r.source_id)]=round(float(a2["bp"]/a2["rp"]),3)
OUT["tidal_blue_over_red_ordinary_ellipsoidal_binaries"]=eb
(HERE/"results.json").write_text(json.dumps(OUT,indent=1,default=float)+"\n");print(json.dumps(OUT,indent=1,default=float))
