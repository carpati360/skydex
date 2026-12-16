#!/usr/bin/env python3
"""Independent audit of TIC 456760147 (Gaia DR4 5620089711849774080).
Usage: python3 audit.py [data_folder]     needs numpy, scipy, astropy, gcc. Downloads about 5 MB on the first run (10-20 min: the Gaia server is slow); then about 2 min.
1 line-width flags  2 tidal signal in TESS and Gaia  3 does the published star reproduce it?  4 spin from stacked spectra, checked on stars of known width
5 second-star search on the target and seven control binaries  6 masses"""
import sys,os,json,csv,ctypes,subprocess,tempfile,pathlib,urllib.request,warnings
import numpy as np
warnings.filterwarnings("ignore")
HERE=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
from sb2 import *
from astropy.table import Table
from astropy.io import fits
from scipy.interpolate import RegularGridInterpolator as RG
from scipy.optimize import brentq,least_squares
DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");DATA.mkdir(exist_ok=True,parents=True)
ID="5620089711849774080";P0=8.26197
CTRL={"1788540281748282112":11.603,"2909188268223437312":8.147,"4549434388780555008":7.298,"4585290729974164992":7.409,"5415458572008488320":7.174,"5530860490659487488":4.892,"5577168660545076736":11.333}
TPL=["6673710679211233408","4771174651098743680","1079050682751584000","3330395848382879616","40146060045654912"]      # sharp-lined giants
WIDE={"6322546250349960064":35.1,"2885015058409883136":30.0,"5266088852223008512":41.1}                                   # giants with known Gaia line width
def gaia(i,kind):
    p=DATA/f"{i}_{kind}.vot"
    if not p.exists():
        u=f"https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+{i}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE={kind}&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=votable"
        p.write_bytes(urllib.request.urlopen(u,timeout=400).read())
    return str(p)
def qlp(s):
    p=DATA/f"qlp{s}.fits"
    if not p.exists():
        z="0000000456760147";d="/".join(z[i:i+4] for i in(0,4,8,12));p.write_bytes(urllib.request.urlopen(f"https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/qlp/s{s:04d}/{d}/hlsp_qlp_tess_ffi_s{s:04d}-{z}_tess_v01_llc.fits",timeout=300).read())
    return p
OUT={}
# 1 -------- line-width flags and orbit
E=Table.read(gaia(ID,"EPOCH_PARAMETERS_RVS_SINGLE"),format="votable");vb=fl(E["vbroad"])
OUT["vbroad"]=dict(visits=len(E),valid=int(np.array(E["vbroad_validity_flag"]).sum()),median=float(np.nanmedian(vb)),p16_p84=np.nanpercentile(vb,[16,84]).round(1).tolist())
t=fl(E["obs_time_rv"])+fl(E["obs_time_bary_corr"])/86400e9;v=fl(E["radial_velocity"]);e=fl(E["radial_velocity_error"]);best=None
for x in range(8):
    r=least_squares(lambda p:(v-p[0]-p[1]*np.sin(2*np.pi*(t-p[2])/p[3]))/e,[0,105,2740+x*1.03,P0],x_scale=[1,1,.1,1e-3])
    if best is None or r.cost<best.cost:best=r
p=best.x
if p[1]<0:p[1]*=-1;p[2]+=p[3]/2
OUT["orbit"]=dict(P=p[3],K1=p[1],gamma=p[0],rms=float(np.std(best.fun*e)));Tc=p[2]-p[3]/2;P=p[3]   # Tc: companion in front
# 2 -------- tidal signal (cosine at half the orbital period), parts per thousand
def harm(t,f):
    x=2*np.pi*(t-Tc)/P;k=np.ones(len(t),bool);A=np.column_stack([np.ones(len(t)),t-t.mean()]+[g(j*x) for j in(1,2,3,4) for g in(np.cos,np.sin)])
    for _ in range(4):
        q=np.linalg.lstsq(A[k],f[k],rcond=None)[0];r=f-A@q;k=abs(r)<5*1.48*np.median(abs(r[k]))
    return 1e3*q[2:]/q[0],1e3*r[k].std()/q[0],k,q,x
tess=[];fold=[]
for s in(34,61,88):
    d=fits.open(qlp(s))[1].data;tt=d["TIME"]+2457000-2455197.5;f=d["SAP_FLUX"].astype(float);k=(d["QUALITY"]==0)&np.isfinite(f);tt,f=tt[k],f[k]/np.median(f[k]);h,_,k,q,x=harm(tt,f);tess.append(h)
    ph=((tt-Tc)/P)%1;y=f/q[0]-1-q[1]/q[0]*(tt-tt.mean())-(h[0]*np.cos(x)+h[1]*np.sin(x))/1e3;fold.append([1e3*np.median(y[k&(ph>=b/40)&(ph<(b+1)/40)]) if (k&(ph>=b/40)&(ph<(b+1)/40)).any() else np.nan for b in range(40)])
tess=np.array(tess);OUT["tess_c2_ppt"]=tess[:,2].round(1).tolist();OUT["tess_c3_ppt"]=tess[:,4].round(1).tolist();OUT["tess_c2_mean"]=float(tess[:,2].mean());OUT["tess_once_per_orbit_ppt"]=np.hypot(tess[:,0],tess[:,1]).round(1).tolist()
PH=Table.read(gaia(ID,"EPOCH_PHOTOMETRY"),format="votable");OUT["gaia"]={}
for b in("g","bp","rp"):
    tt=fl(PH[b+"_obs_time"]);m=fl(PH[b+"_mag"]);k=np.isfinite(tt*m);h,r,kk,_,_=harm(tt[k],10**(-.4*(m[k]-np.median(m[k]))));OUT["gaia"][b]=dict(c2=round(h[2],1),err=round(r*np.sqrt(2/kk.sum()),1),scatter=round(r,1),n=int(kk.sum()))
# 3 -------- Roche model
so=pathlib.Path(tempfile.mkdtemp())/"roche.so";subprocess.run(["gcc","-O3","-ffast-math","-shared","-fPIC","-o",str(so),str(HERE/"roche.c"),"-lm"],check=True)
L=ctypes.CDLL(str(so));_d=np.ctypeslib.ndpointer(dtype=float,flags="C");_c=ctypes.c_double;L.roche.argtypes=[_c]*5+[ctypes.c_int,_d,_d,ctypes.c_int]+[_d]*5
LAM=np.array([.622,.511,.777,.787]);U=np.array([.68,.80,.57,.56]);PHS=np.arange(48)/48;CO=np.cos(2*np.pi*np.outer((1,2,3),PHS))
def roche(q,fill,inc,beta=.08,T=4819.,ph=PHS):
    F=np.zeros((len(ph),4));V=np.zeros(len(ph));S=V.copy();r=np.zeros(2);L.roche(q,fill,np.radians(inc),T,beta,4,LAM,U,len(ph),np.array(ph,float),F,V,S,r);return F/F.mean(0)-1,r
K=OUT["orbit"]["K1"];fm=1.0361e-7*P*K**3;sma=lambda M:4.2083*(P*P*M)**(1/3);OUT["f_M"]=fm;OUT["published_star"]={}
for i in(90,60,52.9):
    M2=brentq(lambda m:(m*np.sin(np.radians(i)))**3/(1.451+m)**2-fm,.1,99)
    for R in(6.08,7.0):
        q=1.451/M2;rl=roche(q,1.,i)[1][1];y,_=roche(q,R/sma(1.451+M2)/rl,i);OUT["published_star"][f"i={i} R={R}"]=dict(M2=round(M2,2),lobe_filling=round(R/sma(1.451+M2)/rl,2),tess_c2=round(float(2e3*(y[:,3]*CO[1]).mean()),1))
# 4 -------- spin
grid=np.exp(np.arange(n)*D)*lam[0];dv=D*cl;pol=np.vander(np.linspace(-1,1,n),5);use=(grid>847.5)&(grid<868.5);vg=np.arange(4,60,1.)
def mean(i): f=np.asarray(Table.read(gaia(i,"MEAN_SPECTRUM_RVS"),format="votable")[0]["flux"],float);return np.interp(grid,lam,np.where(np.isfinite(f),f,1))
def rot(v,eps=.6):
    m=int(np.ceil(v/dv))+1;o=21;x=np.arange(-m*o,m*o+1)/o*dv/v;k=np.where(abs(x)<1,2*(1-eps)*np.sqrt(np.clip(1-x*x,0,1))+.5*np.pi*eps*(1-x*x),0);b=np.add.reduceat(np.pad(k,(o//2,o-1-o//2)),np.arange(0,len(k)+o-1,o));return b/b.sum()
tp=[mean(i) for i in TPL];BR=[[np.convolve(T-1,rot(v),"same") for v in vg] for T in tp]
def spin(y,w):
    o=[]
    for B in BR:
        c=[];a=[]
        for b in B:
            bb=(1e99,0)
            for sf in range(-2,3):
                X=np.column_stack([pol,np.roll(b,sf)])[use]*np.sqrt(w[use])[:,None];z=(y*np.sqrt(w))[use];q=np.linalg.lstsq(X,z,rcond=None)[0];cc=((X@q-z)**2).sum()
                if cc<bb[0]:bb=(cc,q[-1]/q[4])
            c.append(bb[0]);a.append(bb[1])
        i=int(np.clip(np.argmin(c),1,len(vg)-2));pp=np.polyfit(vg[i-1:i+2],c[i-1:i+2],2);o.append((min(c),-pp[1]/2/pp[0],a[i]))
    return min(o)[1:]
OUT["spin_check"]={i:dict(gaia=g,mine=round(r[0],1),line_depth=round(r[1],2)) for i,g in WIDE.items() for r in[spin(mean(i),np.full(n,1e4))]}
star=Star(gaia(ID,"EPOCH_SPECTRUM_RVS"),gaia(ID,"EPOCH_PARAMETERS_RVS_SINGLE"),P0)
def coadd(sel):
    a=np.zeros(n);b=np.zeros(n)
    for e in sel:
        k=star.W[e]>0
        if k.sum()<400: continue
        f=star.F[e]/np.polyval(np.polyfit(lam[k],star.F[e][k],1),lam);i=np.round(np.log(lam/(1+star.rv[e]/cl)/lam[0])/D).astype(int);o=k&(i>=0)&(i<n);np.add.at(a,i[o],f[o]*star.W[e][o]);np.add.at(b,i[o],star.W[e][o])
    return np.where(b>0,a/np.where(b>0,b,1),1),b
rng=np.random.default_rng(1);s0=spin(*coadd(range(star.N)));bt=np.array([spin(*coadd(rng.integers(0,star.N,star.N))) for _ in range(25)])
OUT["spin"]=dict(vsini=round(s0[0],1),bootstrap_mean=round(bt[:,0].mean(),1),bootstrap_sd=round(bt[:,0].std(),1),line_depth=round(s0[1],2),line_depth_sd=round(bt[:,1].std(),2))
# 5 -------- second-star search
V=np.arange(-300,301,15);rows=[];OUT["second_star"]={}
for i,pp in {ID:P0,**CTRL}.items():
    s=star if i==ID else Star(gaia(i,"EPOCH_SPECTRUM_RVS"),gaia(i,"EPOCH_PARAMETERS_RVS_SINGLE"),pp)
    s.fit();T=s.z.copy();a,er=s.amp(T,20);m=[float(np.divide(*s.amp(T,20,v0=s.gam+x))) for x in V];rows.append([i]+[round(x,2) for x in m])
    OUT["second_star"][i]=dict(visits=s.N,light_ratio=round(a,3),formal_error=round(er,3),formal_sigma=round(a/er,2),highest_anywhere=round(max(m),2),at_offset=int(V[int(np.argmax(m))]),scatter_off_peak=round(float(np.std(np.array(m)[abs(V)>75])),2))
    if i==ID: T0=T
star.fit(sel=np.argsort(-abs(star.s))[:8]);OUT["eight_extreme_visits"]={f"K2={k}":[round(x,3) for x in star.amp(T0,k)] for k in(20,35,105)}
with open(HERE/"second_star_map.csv","w",newline="") as f:
    w=csv.writer(f);w.writerow(["gaia_dr4_id"]+[f"dv_{x}" for x in V]);w.writerows(rows)
# 6 -------- masses
Q=np.array([.06,.08,.1,.13,.16,.2,.25,.3,.37,.45,.55,.7,.9]);FL=np.array([.5,.6,.65,.7,.75,.8,.85,.9,.94,.97,1.]);I=np.arange(30,91,5.);B=np.array([.05,.12])
H=np.zeros((2,len(Q),len(FL),len(I),2));RA=np.zeros((len(Q),len(FL)))
for b,be in enumerate(B):
    for j,q in enumerate(Q):
        for k,ff in enumerate(FL):
            for l,i in enumerate(I): y,r=roche(q,ff,i,be);H[b,j,k,l]=2e3*(y[:,0]*CO[1]).mean(),2e3*(y[:,3]*CO[1]).mean();RA[j,k]=r[0]
hi=RG((B,np.log(Q),FL,I),H);ra=RG((np.log(Q),FL),RA);rng=np.random.default_rng(3);N=400000;Kd=K+rng.normal(0,1.5,N)
q=np.exp(rng.uniform(np.log(.061),np.log(.89),N));ff=rng.uniform(.5,1,N);i=np.degrees(np.arccos(rng.uniform(0,np.cos(np.radians(30.1)),N)));h=hi(np.c_[rng.uniform(.05,.12,N),np.log(q),ff,i]);si=np.sin(np.radians(i))
M2=1.0361e-7*P*Kd**3*(1+q)**2/si**3;M1=q*M2;a=sma(M1+M2);R=ra(np.c_[np.log(q),ff])*a;vs=2*np.pi*R*6.957e5/(P*86400)*si
def post(f2,v=None):
    """f2: companion light / giant light. Radius 6.1-7.0 Rsun (distance 1233-1342 pc), shrunk for the companion's light. A shining companion must not be eclipsed."""
    d=1+f2;lo,up=6.1/d**.5,7/d**.5;w=np.exp(-.5*((h[:,1]/d-OUT["tess_c2_mean"])/6)**2-.5*((h[:,0]/d-OUT["gaia"]["g"]["c2"])/7)**2);w*=np.exp(-.5*(np.maximum(np.maximum(lo-R,R-up),0)/.35)**2)
    if v: w*=np.exp(-.5*((vs-v[0])/v[1])**2)
    if f2: w*=np.cos(np.radians(i))>(R+1.5)/a
    return w/w.sum()
OUT["masses_95pc"]={};keep={}
for nm,arg in {"dark companion, spin not used":(0,),"dark companion, spin 26+-5 km/s":(0,(26,5)),"companion gives 35% of giant's light, spin 26+-5":(.35,(26,5))}.items():
    w=post(*arg);o=lambda x:[round(float(z),2) for z in np.interp([.025,.5,.975],np.cumsum(w[np.argsort(x)]),np.sort(x))]
    OUT["masses_95pc"][nm]=dict(giant=o(M1),companion=o(M2),radius=o(R),inclination=o(i),lobe_filling=o(ff),K2=o(q*K),chance_giant_above_1p38=round(float(w[M1>1.38].sum()),4),chance_companion_above_3=round(float(w[M2>3].sum()),2));keep[nm]=rng.choice(N,3000,p=w)
def curve(k): return roche(q[k],ff[k],i[k],ph=np.arange(81)/80)[0][:,3]*1e3
kk=keep["dark companion, spin 26+-5 km/s"][:60];m2=brentq(lambda m:(m*np.sin(np.radians(52.9)))**3/(1.451+m)**2-fm,.1,99);rl=roche(1.451/m2,1.,52.9)[1][1];pub=roche(1.451/m2,6.08/sma(1.451+m2)/rl,52.9,ph=np.arange(81)/80)[0][:,3]*1e3
cen=lambda y:y-2*np.mean(y[:80]*np.cos(2*np.pi*np.arange(80)/80))*np.cos(2*np.pi*np.arange(81)/80)
np.savez(DATA/"plot.npz",fold=np.array(fold),pub=cen(pub),fit=np.array([cen(curve(k)) for k in kk]),V=V,sn=np.array([r[1:] for r in rows]),**{f"m{j}":np.c_[M1[x],M2[x]] for j,x in enumerate(keep.values())})
(HERE/"results.json").write_text(json.dumps(OUT,indent=1,default=float)+"\n");print(json.dumps(OUT,indent=1,default=float))
