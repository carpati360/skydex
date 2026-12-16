#!/usr/bin/env python3
"""Independent audit of TIC 326395240 (Gaia DR4 6790555608096181120).
Usage: python3 audit.py [data_folder]     needs numpy, scipy, astropy, gcc. Downloads about 4 MB on the first run.
1 orbit from velocities  2 wobble in the raw Gaia positions: detection, size, tilt  3 injection tests  4 tidal signal in TESS  5 spin
6 search for light from the companion  7 companion mass from positions, from spin and light, and from everything together"""
import sys,os,json,ctypes,subprocess,tempfile,pathlib,urllib.request,warnings
import numpy as np
warnings.filterwarnings("ignore")
HERE=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
from sb2 import *
from astropy.io import fits
from scipy.interpolate import RegularGridInterpolator as RG
from scipy.ndimage import gaussian_filter1d
DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");DATA.mkdir(exist_ok=True,parents=True);ID="6790555608096181120";OUT={}
COOL,FDW="6673710679211233408","2087620020178367360"     # K giant (cool-star lines) and sharp-lined F dwarf
def gaia(i,kind):
    p=DATA/f"{i}_{kind}.vot"
    if not p.exists(): p.write_bytes(urllib.request.urlopen(f"https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+{i}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE={kind}&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=votable",timeout=400).read())
    return str(p)
def tess(s):
    p=DATA/f"tess{s}.fits";z="0000000326395240";d="/".join(z[i:i+4] for i in(0,4,8,12))
    if not p.exists():
        f=f"HLSP/tess-spoc/s{s:04d}/target/{d}/hlsp_tess-spoc_tess_phot_{z}-s{s:04d}_tess_v1_lc.fits" if s<90 else f"HLSP/qlp/s{s:04d}/{d}/hlsp_qlp_tess_ffi_s{s:04d}-{z}_tess_v01_llc.fits"
        p.write_bytes(urllib.request.urlopen("https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:"+f,timeout=300).read())
    return p
# 1 -------- orbit
E=Table.read(gaia(ID,"EPOCH_PARAMETERS_RVS_SINGLE"),format="votable");t=fl(E["obs_time_rv"])+fl(E["obs_time_bary_corr"])/86400e9;v=fl(E["radial_velocity"]);e=fl(E["radial_velocity_error"]);k=np.isfinite(t*v*e);t,v,e=t[k],v[k],e[k];best=None
for x in np.arange(8)/8:
    r=least_squares(lambda p:(v-p[0]-p[1]*np.sin(2*np.pi*((t-2740)/p[3]-p[2])))/e,[-17,87,x,2.759705],x_scale=[1,1,.01,1e-5])
    if best is None or r.cost<best.cost:best=r
p=best.x
if p[1]<0:p[1]*=-1;p[2]+=.5
ep=np.sqrt(np.diag(np.linalg.inv(best.jac.T@best.jac)));P,K=p[3],p[1];OUT["orbit"]=dict(P=P,K1=round(K,2),K1_err=round(ep[1],2),gamma=round(p[0],2),chi2=round(2*best.cost,1),visits=len(v),f_M=round(1.0361e-7*P*K**3,4))
# 2 -------- wobble. The velocities fix its period, phase and least size; only the tilt and the direction on the sky are free
PLX=3.868+.02                                              # mas; midway between no and full tentative bias correction
A0=K*P*86400/2/np.pi/1.495978707e8*PLX;OUT["least_wobble_mas"]=round(A0,4)
o=[]
for r in Table.read(gaia(ID,"EPOCH_ASTROMETRY"),format="votable"):
    g=lambda k:np.ma.filled(np.ma.asarray(r[k],dtype=float),np.nan).ravel()
    tt,w,er,th=map(g,("obs_time_tcb","centroid_pos_al","centroid_pos_error_al","scan_pos_angle"));u=np.ma.filled(np.ma.asarray(r["used_by_agis_al"]),False).astype(bool).ravel()
    if len(w)==0 or not(len(tt)==len(er)==len(th)==len(u)==len(w)): continue
    for j in range(len(w)):
        if u[j] and np.isfinite(tt[j]*w[j]*er[j]*th[j]) and er[j]>0: o.append(((tt[j]+float(r["obs_time_bary_corr"]))/86400e9,w[j],er[j],np.deg2rad(th[j]),float(r["parallax_factor_al"]),int(r["transit_id"])))
tt,w,er,th,pf,tr=np.array(o).T;vis=np.unique(tr);ix=[np.where(tr==q)[0] for q in vis];order=np.argsort(np.concatenate(ix));s,c=np.sin(th),np.cos(th);y=(tt-2739.375)/365.25;X0=np.column_stack([s,c,y*s,y*c,pf])
def XO(P_,x): f=2*np.pi*((tt-2740)/P_-x);return np.column_stack([s*np.sin(f),s*np.cos(f),c*np.sin(f),c*np.cos(f)])
X4=XO(P,p[2])
def TH(ci,Om): a=A0/np.sqrt(1-ci**2);return np.array([a*np.sin(Om),a*ci*np.cos(Om),a*np.cos(Om),-a*ci*np.sin(Om)])
ci=np.linspace(-.995,.995,200);Om=np.linspace(0,2*np.pi,180,endpoint=False);CI,OM=np.meshgrid(ci,Om,indexing="ij");Th=TH(CI,OM);inc=np.degrees(np.arccos(abs(ci)))
class Noise:
    """jc: extra error per CCD, jv: extra error shared by a whole visit (mas)"""
    def __init__(s_,jc,jv,extra=None):
        s_.L=[np.linalg.inv(np.linalg.cholesky(np.diag(er[i]**2+jc**2)+jv**2)) for i in ix];s_.ld=-2*sum(np.log(np.diag(l)).sum() for l in s_.L);s_.A=s_.a(X0 if extra is None else np.column_stack([X0,extra]));s_.Q=np.linalg.qr(s_.A)[0];s_.B=s_.pr(s_.a(X4));s_.G=s_.B.T@s_.B;s_.gg=np.einsum("iab,ij,jab->ab",Th,s_.G,Th)
    def a(s_,m): return np.concatenate([l@m[i] for l,i in zip(s_.L,ix)])
    def pr(s_,v): return v-s_.Q@(s_.Q.T@v)
    def D(s_,y): return 2*np.tensordot(s_.B.T@s_.pr(s_.a(y)),Th,1)-s_.gg
    def free(s_,P_,x,b): B=s_.pr(s_.a(XO(P_,x)));h=B.T@b;return h@np.linalg.solve(B.T@B,h)
jc,jv=min((float((n_.pr(n_.a(w))**2).sum()+n_.ld),a,b) for a in np.arange(0,.13,.01) for b in np.arange(0,.11,.01) for n_ in[Noise(a,b)])[1:]
N0=Noise(jc,jv);b0=N0.pr(N0.a(w));D_=N0.D(w);prof=D_.max(1);kb=np.unravel_index(D_.argmax(),D_.shape);at=lambda D,i:float(D.max()-D.max(1)[abs(inc-i)<.6].max())
pi_=np.exp((D_-D_.max())/2).sum(1);pi_/=pi_.sum();qi=lambda q:np.interp(q,np.cumsum(pi_[np.argsort(inc)]),np.sort(inc)).round(1).tolist()
hB=N0.B.T@b0;coef=np.linalg.solve(N0.G,hB);ecoef=np.sqrt(np.diag(np.linalg.inv(N0.G)))
sc=np.linspace(0,2,81);ps=np.array([(2*x*np.tensordot(hB,Th,1)-x*x*N0.gg).max() for x in sc]);ok=sc[ps>ps.max()-1]
OUT["wobble"]=dict(visits=len(vis),measurements=len(w),extra_error_per_ccd=round(jc,2),extra_error_per_visit=round(jv,2),dchi2_4_free=round(float(hB@coef),1),terms_mas=coef.round(3).tolist(),terms_err=ecoef.round(3).tolist(),dchi2_2_free=round(float(D_.max()),1),best_tilt=round(float(inc[kb[0]]),1),tilt_2p5_16_50_84_97p5=qi([.025,.16,.5,.84,.975]),dchi2_against_49p9=round(at(D_,49.9),1),size_over_expected=[round(float(x),2) for x in(sc[ps.argmax()],ok.min(),ok.max())])
OUT["variants"]={nm:dict(best_tilt=round(float(inc[d.max(1).argmax()]),1),dchi2=round(float(d.max()),1),against_49p9=round(at(d,49.9),1)) for nm,d in {"no shared visit error":Noise(.075,0).D(w),"larger shared visit error":Noise(.06,.06).D(w),"with acceleration":Noise(jc,jv,np.column_stack([y*y*s,y*y*c])).D(w),"with scan-angle terms":Noise(jc,jv,np.column_stack([np.sin(2*th),np.cos(2*th),np.sin(3*th),np.cos(3*th)])).D(w)}.items()}
jk=[]
for i in ix: sv=er[i].copy();er[i]=50.;d=Noise(jc,jv).D(w);er[i]=sv;jk.append((inc[d.max(1).argmax()],d.max(),at(d,49.9)))
jk=np.array(jk);OUT["drop_one_visit"]=dict(tilt=[round(x,1) for x in(jk[:,0].min(),jk[:,0].max())],dchi2=[round(x,1) for x in(jk[:,1].min(),jk[:,1].max())],least_against_49p9=round(jk[:,2].min(),1))
freq=np.arange(1/20,1/1.2,1/1900/6);per=np.array([N0.free(1/q,0,b0) for q in freq]);res=w-X4@Th[:,kb[0],kb[1]];br=N0.pr(N0.a(res));per0=np.array([N0.free(1/q,0,br) for q in freq]);OUT["period_search"]=dict(periods=len(freq),at_orbit=round(float(N0.free(P,p[2],b0)),1),highest_before=[round(float(1/freq[per.argmax()]),4),round(float(per.max()),1)],highest_after_removal=round(float(per0.max()),1))
# 3 -------- injections
rng=np.random.default_rng(2);obs=at(D_,49.9);OUT["injection"]={}
for i0 in(50,60,78):
    q=[]
    for _ in range(3000):
        sig=X4@TH(np.array(rng.choice([-1,1])*np.cos(np.radians(i0))),np.array(rng.uniform(0,2*np.pi)));d=N0.D(sig+rng.normal(0,np.hypot(er,jc))+np.concatenate([np.full(len(i),rng.normal(0,jv)) for i in ix])[order]);q.append((inc[d.max(1).argmax()],at(d,49.9)))
    q=np.array(q);OUT["injection"][f"true {i0}"]=dict(recovered_16_50_84=np.percentile(q[:,0],[16,50,84]).round(1).tolist(),share_as_far_from_49p9=round(float((q[:,1]>=obs).mean()),4),share_tilt_at_least_observed=round(float((q[:,0]>=inc[kb[0]]).mean()),4))
# 4 -------- TESS tidal signal
h=[];Tc=2740+P*(p[2]-.5)                                   # companion in front
for S in(1,28,68,92,95):
    d=fits.open(tess(S))[1].data;f=d["PDCSAP_FLUX" if S<90 else "SAP_FLUX"].astype(float);k=(d["QUALITY"]==0)&np.isfinite(f);x=d["TIME"][k]+2457000-2455197.5;f=f[k]/np.median(f[k]);C_=[]
    for q in np.split(np.arange(len(x)),np.where(np.diff(x)>.7)[0]+1):
        if len(q)>=100:
            for i in(0,1): z=np.zeros(len(x));z[q]=((x[q]-x[q].mean())/np.ptp(x[q]))**i;C_.append(z)
    m=len(C_);use=sum(abs(z) for z in C_[::2])>0;A=np.column_stack(C_+[g(2*np.pi*j*(x-Tc)/P) for j in(1,2,3) for g in(np.cos,np.sin)]);g_=use.copy()
    for _ in range(5): q=np.linalg.lstsq(A[g_],f[g_],rcond=None)[0];r=f-A@q;g_=use&(abs(r)<4*1.48*np.median(abs(r[g_])))
    h.append(1e3*q[m:])
h=np.array(h);OUT["tess"]=dict(tidal_ppt=h[:,2].round(2).tolist(),mean_tidal=round(h[:,2].mean(),2),beaming_ppt=h[:,1].round(2).tolist())
# 5, 6 ----- spin and companion light
grid=np.exp(np.arange(n)*D)*lam[0];dv=D*cl
def mean(i): f=np.asarray(Table.read(gaia(i,"MEAN_SPECTRUM_RVS"),format="votable")[0]["flux"],float);return np.interp(grid,lam,np.where(np.isfinite(f),f,1))
def rot(v,eps=.6):
    m=int(np.ceil(v/dv))+1;o=21;x=np.arange(-m*o,m*o+1)/o*dv/v;k=np.where(abs(x)<1,2*(1-eps)*np.sqrt(np.clip(1-x*x,0,1))+.5*np.pi*eps*(1-x*x),0);b=np.add.reduceat(np.pad(k,(o//2,o-1-o//2)),np.arange(0,len(k)+o-1,o));return b/b.sum()
st=Star(gaia(ID,"EPOCH_SPECTRUM_RVS"),gaia(ID,"EPOCH_PARAMETERS_RVS_SINGLE"),P).fit();fd=mean(FDW)-1;pol=np.vander(np.linspace(-1,1,n),5);use=(grid>848)&(grid<868);vg=np.arange(6,50,1.);ch=[]
for V_ in vg:
    b=np.convolve(fd,rot(V_),"same");X=np.column_stack([pol]+[np.roll(b,q) for q in(-1,0,1)])[use];q=np.linalg.lstsq(X,st.z[use],rcond=None)[0];ch.append(((X@q-st.z[use])**2).sum())
OUT["spin"]=dict(gaia_vbroad=22.8,gaia_vbroad_err=.54,stacked_spectrum=float(vg[int(np.argmin(ch))]))
cool=mean(COOL)-1;OUT["companion_light_percent"]={nm:{f"K2={k}":[round(100*x,2) for x in st.amp(T,k)] for k in(45,60,75,90,110)} for nm,T in {"cool-star lines":cool,"cool-star lines blurred by 120 km/s":gaussian_filter1d(cool,120/dv),"lines like the F star":st.z.copy()}.items()}
# 7 -------- masses
so=pathlib.Path(tempfile.mkdtemp())/"roche.so";subprocess.run(["gcc","-O3","-ffast-math","-shared","-fPIC","-o",str(so),str(HERE/"roche.c"),"-lm"],check=True)
L=ctypes.CDLL(str(so));_d=np.ctypeslib.ndpointer(dtype=float,flags="C");_c=ctypes.c_double;L.roche.argtypes=[_c]*5+[ctypes.c_int,_d,_d,ctypes.c_int]+[_d]*5;PH=np.arange(48)/48
def c2(q,fill,i,be,ul):
    F=np.zeros((48,1));V=np.zeros(48);S=V.copy();r=np.zeros(2);L.roche(q,fill,np.radians(i),6340.,be,1,np.array([.787]),np.array([ul]),48,PH,F,V,S,r);return 2e3*((F[:,0]/F.mean()-1)*np.cos(4*np.pi*PH)).mean(),r
sma=lambda M:4.2083*(P*P*M)**(1/3);gq=np.array([.7,.9,1.1,1.35,1.7]);gf=np.array([.28,.33,.38,.44,.5]);gi=np.arange(30,91,6.);gb=np.array([.05,.12,.2]);H=np.array([[[[c2(a,b,i,be,.44)[0] for i in gi] for b in gf] for a in gq] for be in gb]);RL=np.array([c2(a,1.,60,.08,.44)[1][1] for a in gq]);HI=RG((gb,gq,gf,gi),H,bounds_error=False,fill_value=None)
rng=np.random.default_rng(5);NN=300000;M1=rng.normal(1.29,.08,NN);R1=rng.normal(1.60,.07,NN);be=rng.uniform(.05,.2,NN);cs=rng.uniform(0,.86,NN);i=np.degrees(np.arccos(cs));fm=1.0361e-7*P*rng.normal(K,ep[1],NN)**3/np.sin(np.radians(i))**3;M2=np.full(NN,1.2)
for _ in range(80): M2=(fm*(M1+M2)**2)**(1/3)
q=M1/M2;fill=R1/sma(M1+M2)/np.interp(q,gq,RL);m2=HI(np.c_[be,q,np.clip(fill,.25,.55),i]);vs=2*np.pi*R1*6.957e5/(P*86400)*np.sin(np.radians(i))
la=np.interp(cs,ci[ci>0],np.log(pi_[ci>0]+pi_[ci<0][::-1]));la=np.exp(la-la.max());ll=np.exp(-.5*((m2-h[:,2].mean())/(.08*abs(h[:,2].mean())))**2);ls=np.exp(-.5*((vs-22.8)/2)**2)
def q5(x,W): k=np.argsort(x);return np.interp([.025,.16,.5,.84,.975],np.cumsum(W[k])/W.sum(),x[k]).round(2).tolist()
OUT["companion_mass_2p5_16_50_84_97p5"]={};save={}
for nm,W in {"positions only":la,"tidal signal only":ll,"spin only":ls,"tidal signal and spin":ll*ls,"positions and tidal signal":la*ll,"everything":la*ll*ls}.items():
    OUT["companion_mass_2p5_16_50_84_97p5"][nm]=dict(mass=q5(M2,W),tilt=q5(i,W),chance_above_1p4=round(float(W[M2>1.4].sum()/W.sum()),3));save[nm]=np.histogram(M2,bins=np.arange(.85,2.3,.02),weights=W/W.sum())[0]
np.savez(DATA/"plot.npz",freq=freq,per=per,per0=per0,inc=inc,ci=ci,prof=prof,P=P,**{"h_"+k.replace(" ","_"):x for k,x in save.items()})
(HERE/"results.json").write_text(json.dumps(OUT,indent=1,default=float)+"\n");print(json.dumps(OUT,indent=1,default=float))
