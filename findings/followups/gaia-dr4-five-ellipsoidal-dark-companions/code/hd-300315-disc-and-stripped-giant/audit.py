#!/usr/bin/env python3
"""Independent audit of HD 300315 (Gaia DR4 5307730209442216192, TIC 444084089).
Usage: python3 audit.py [data_folder]     needs numpy, scipy, astropy, gcc. Downloads about 7 MB on the first run.
1 orbit  2 Ca II emission from around the companion, with control stars  3 true speeds of giant and disc, disc profile, tests on fake data  4 wobble in Gaia positions  5 brightness  6 masses"""
import sys,os,json,csv,ctypes,subprocess,tempfile,pathlib,urllib.request,warnings
import numpy as np
warnings.filterwarnings("ignore")
HERE=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
from sb2 import *
from astropy.io import fits
from scipy.interpolate import RegularGridInterpolator as RG
DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");DATA.mkdir(exist_ok=True,parents=True);ID="5307730209442216192";OUT={}
CTRL={"6790555608096181120":2.7597,"5620089711849774080":8.26197,"1788540281748282112":11.603,"2909188268223437312":8.147,"4549434388780555008":7.298,"5415458572008488320":7.174,"5530860490659487488":4.892,"5577168660545076736":11.333}
def gaia(i,kind):
    p=DATA/f"{i}_{kind}.vot"
    if not p.exists(): p.write_bytes(urllib.request.urlopen(f"https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+{i}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE={kind}&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=votable",timeout=400).read())
    return str(p)
def qlp(s):
    p=DATA/f"qlp{s}.fits";z="0000000444084089";d="/".join(z[i:i+4] for i in(0,4,8,12))
    if not p.exists(): p.write_bytes(urllib.request.urlopen(f"https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/qlp/s{s:04d}/{d}/hlsp_qlp_tess_ffi_s{s:04d}-{z}_tess_v01_llc.fits",timeout=300).read())
    return p
# 1 -------- orbit
E=Table.read(gaia(ID,"EPOCH_PARAMETERS_RVS_SINGLE"),format="votable");t=fl(E["obs_time_rv"])+fl(E["obs_time_bary_corr"])/86400e9;v=fl(E["radial_velocity"]);e=fl(E["radial_velocity_error"]);k=np.isfinite(t*v*e);t,v,e=t[k],v[k],e[k];best=None
for x in np.arange(8)/8:
    r=least_squares(lambda p:(v-p[0]-p[1]*np.sin(2*np.pi*((t-2740)/p[3]-p[2])))/e,[12,82,x,31.0969],x_scale=[1,1,.01,1e-3])
    if best is None or r.cost<best.cost:best=r
p=best.x
if p[1]<0:p[1]*=-1;p[2]+=.5
ep=np.sqrt(np.diag(np.linalg.inv(best.jac.T@best.jac)));P,K=p[3],p[1];fM=1.0361e-7*P*K**3;OUT["orbit"]=dict(P=round(P,4),K1=round(K,2),K1_err=round(ep[1],2),gamma=round(p[0],2),visits=len(v),chi2=round(2*best.cost,1),f_M=round(fM,3));Tc=2740+P*(p[2]-.5)
# 2 -------- Ca II triplet emission
grid=np.exp(np.arange(n)*D)*lam[0];CA=((850.036,.6),(854.444,1.),(866.452,.9))
def peaks(br,sp,L=CA): return sum(a*(np.exp(-.5*(((grid/l-1)*cl-sp)/br)**2)+np.exp(-.5*(((grid/l-1)*cl+sp)/br)**2))/2 for l,a in L)
s=Star(gaia(ID,"EPOCH_SPECTRUM_RVS"),gaia(ID,"EPOCH_PARAMETERS_RVS_SINGLE"),P).fit();OUT["emission"]={}
for i in[ID]+list(CTRL):
    c=s if i==ID else Star(gaia(i,"EPOCH_SPECTRUM_RVS"),gaia(i,"EPOCH_PARAMETERS_RVS_SINGLE"),CTRL[i]).fit();a,er_=c.amp(peaks(100,0),10);OUT["emission"][i]=dict(visits=c.N,strength_percent=round(100*a,1),error=round(100*er_,1),sigma=round(a/er_,1))
# 3 -------- speeds of the giant and the disc from the spectra themselves (Gaia's velocities are skewed by the disc's emission)
def fit2(F,k1,k2,W,nit=2,start=None):
    norm=(s.norm if start is None else start).copy();A=[sh(x) for x in s.gam+k1*s.s];Bb=[sh(x) for x in s.gam-k2*s.s]
    for it in range(nit):
        N=np.zeros((2*n,2*n));b=np.zeros(2*n);w=W*norm**2;chi=0
        for e in range(s.N):
            cs=[A[e],Bb[e]];we=w[e]*A[e][2]*Bb[e][2];y=F[e]/norm[e]-1;co=[c[0]+j*n+d for j,c in enumerate(cs) for d in(0,1)];va=[u for c in cs for u in(1-c[1],c[1])]
            for a in range(4):
                np.add.at(b,co[a],we*va[a]*y)
                for d in range(4): np.add.at(N,(co[a],co[d]),we*va[a]*va[d])
        for j in(0,n): N[j:j+n,j:j+n]+=10*D2.T@D2+.1*np.eye(n)
        z=cho_solve(cho_factor(N),b)
        for e in range(s.N):
            mod=1+z[A[e][0]]*(1-A[e][1])+z[A[e][0]+1]*A[e][1]+z[n+Bb[e][0]]*(1-Bb[e][1])+z[n+Bb[e][0]+1]*Bb[e][1];we=W[e]*A[e][2]*Bb[e][2]
            if not (we>0).any(): continue
            X=leg*mod[:,None];norm[e]=leg@np.linalg.solve(X.T@(X*we[:,None]),X.T@(F[e]*we));chi+=(we*(F[e]-norm[e]*mod)**2).sum()
    return chi,z,norm
GK1,GK2=np.array([70,73,76,79,82.4,85.,88]),np.array([-8,-2,4,10,16,24.])
def mini(x,y): i=int(np.clip(np.argmin(y),1,len(x)-2));q=np.polyfit(x[i-1:i+2],y[i-1:i+2],2);return float(-q[1]/2/q[0])
def speeds(F,W):
    st=fit2(F,79,8,W,5)[2];M_=np.array([[fit2(F,a,b,W,2,st)[0] for b in GK2] for a in GK1]);return [round(mini(GK1,M_.min(1)),1),round(mini(GK2,M_.min(0)),1)]
noca=(abs(lam-850.04)>1.6)&(abs(lam-854.44)>1.8)&(abs(lam-866.45)>1.8);half=lambda sel:s.W*np.isin(np.arange(s.N),sel)[:,None]
sp=dict(all_lines=speeds(s.F,s.W),calcium_left_out=speeds(s.F,s.W*noca),even_visits=speeds(s.F,half(range(0,s.N,2))),odd_visits=speeds(s.F,half(range(1,s.N,2))))
_,z_,nm_=fit2(s.F,*sp["all_lines"],s.W,5);g1,g2=z_[:n],z_[n:];rr=np.random.default_rng(1);fk={}
for a_,b_ in((78,10),(82.5,5)):
    F_=np.zeros_like(s.F)
    for e in range(s.N): i,f,_=sh(s.gam+a_*s.s[e]);j,h,_=sh(s.gam-b_*s.s[e]);F_[e]=nm_[e]*(1+g1[i]*(1-f)+g1[i+1]*f+g2[j]*(1-h)+g2[j+1]*h)+rr.normal(0,s.R[e])
    fk[f"true {a_}, {b_}"]=speeds(np.where(s.W>0,F_,0),s.W)
K1c,eK1=float(np.mean([sp["all_lines"][0],sp["calcium_left_out"][0]])),max(1.,float(np.std([x[0] for x in sp.values()])));K2c,eK2=float(np.mean([sp["all_lines"][1],sp["calcium_left_out"][1]])),max(3.,float(np.std([x[1] for x in sp.values()])))
fM=1.0361e-7*P*K1c**3;OUT["speeds_km_s"]=dict(columns="giant, disc",**sp,recovered_from_fake_data=fk,adopted=dict(giant=[round(K1c,1),round(eK1,1)],disc=[round(K2c,1),round(eK2,1)]),f_M=round(fM,2),f_M_with_gaia_velocities=round(1.0361e-7*P*K**3,2))
# raw spectra, nothing separated: light on the side away from the giant, at the two extremes of the orbit
win=((lam>847.6)&(lam<848.6))|((lam>856.5)&(lam<858.3))|((lam>862.8)&(lam<863.8))|((lam>868.2)&(lam<868.8));NF=np.zeros_like(s.F)
for e in range(s.N): k=win&(s.W[e]>0);NF[e]=s.F[e]/np.polyval(np.polyfit(lam[k]-858,s.F[e][k],1,w=np.sqrt(s.W[e][k])),lam-858)
OUT["raw_excess_percent"]={}
for nm,sel,sgn in(("giant receding, gas at -160 to -80 km/s",np.where(s.s>.75)[0],-1),("giant approaching, gas at +80 to +160 km/s",np.where(s.s<-.75)[0],1)):
    o=[]
    for l,_ in CA:
        x=(lam/l-1)*cl-s.gam;k=(x*sgn>80)&(x*sgn<160);w_=s.W[sel][:,k];o.append([round(100*(float((NF[sel][:,k]*w_).sum()/w_.sum())-1),1),round(100*float(w_.sum()**-.5),1)])
    OUT["raw_excess_percent"][nm]=o
# light lost and gained in the giant's own frame: the line wings must be the same at both extremes if only the giant has lines
def mean_(sel): w_=s.W[sel];return (NF[sel]*w_).sum(0)/np.maximum(w_.sum(0),1e-9),1/np.sqrt(np.maximum(w_.sum(0),1e-9))
R_s,B_s=np.where(s.s>.75)[0],np.where(s.s<-.75)[0];fR,eR=mean_(R_s);fB,eB=mean_(B_s);v1R,v1B=s.gam+K1c*s.s[R_s].mean(),s.gam+K1c*s.s[B_s].mean();df=np.interp(lam*(1+v1R/cl),lam,fR)-np.interp(lam*(1+v1B/cl),lam,fB);de=np.hypot(eR,eB);k=(lam>848)&(lam<868)
OUT["wing_asymmetry"]=dict(chi2=round(float((df[k]**2/de[k]**2).sum())),pixels=int(k.sum()),columns="receding minus approaching, % of continuum, at -240..-160 and +160..+240 km/s from the giant",**{str(l):[round(100*float(df[abs((lam/l-1)*cl-x)<40].mean()),1) for x in(-200,200)] for l,_ in CA})
# emission strength and profile at the corrected speeds; profile repeated for giant speeds 1 km/s either side
s.fit(v1=s.gam+K1c*s.s);a_,e_=s.amp(peaks(100,0),K2c);OUT["emission_at_corrected_speed"]=dict(strength_percent=round(100*a_,1),error=round(100*e_,1),sigma=round(a_/e_,1))
vv=np.arange(-500,501,20)
def prof_(z):
    q=np.array([[z[n:][abs((grid/l-1)*cl-x)<15].mean() if (abs((grid/l-1)*cl-x)<15).any() else np.nan for x in vv] for l,_ in CA]);return q-np.nanmean(q[:,(abs(vv)>300)&(abs(vv)<420)],1)[:,None]
prof=prof_(fit2(s.F,K1c,K2c,s.W,5)[1]);OUT["profile"]=dict(columns="for each line: mean at +-(80..140), mean within +-40 km/s, % of starlight")
for nm,k1,W_ in(("adopted",K1c,s.W),("giant 1 km/s slower",K1c-1,s.W),("giant 1 km/s faster",K1c+1,s.W),("even visits",K1c,half(range(0,s.N,2))),("odd visits",K1c,half(range(1,s.N,2)))):
    q=prof_(fit2(s.F,k1,K2c,W_,5)[1]);OUT["profile"][nm]=[[round(100*float(np.nanmean(x[(abs(vv)>=80)&(abs(vv)<=140)])),1),round(100*float(np.nanmean(x[abs(vv)<=40])),1)] for x in q]
with open(HERE/"disc_profile.csv","w",newline="") as f:
    w_=csv.writer(f);w_.writerow(["velocity_km_s"]+[f"CaII_{l}nm_percent" for l,_ in CA]);w_.writerows([[int(x)]+[round(100*float(q),2) for q in prof[:,j]] for j,x in enumerate(vv)])
# can the method invent two peaks? fake data
def shape(z): x=(grid/854.444-1)*cl;y=z[n:];y=y-y[(abs(x)>300)&(abs(x)<420)].mean();return [round(100*float(y[abs(x-v_)<20].mean()),1) for v_ in(-200,-100,0,100,200)]
OUT["fake_disc_tests"]=dict(columns="emission % at -200, -100, 0, 100, 200 km/s",real=shape(z_))
for nm,co in(("no emission",np.zeros(n)),("single peak",.15*peaks(110,0)),("two peaks",.3*peaks(80,105))):
    F_=np.zeros_like(s.F)
    for e in range(s.N): i,f,_=sh(s.gam+K1c*s.s[e]);j,h,_=sh(s.gam-K2c*s.s[e]);F_[e]=nm_[e]*(1+g1[i]*(1-f)+g1[i+1]*f+co[j]*(1-h)+co[j+1]*h)+rr.normal(0,s.R[e])
    OUT["fake_disc_tests"][nm]=shape(fit2(np.where(s.W>0,F_,0),K1c,K2c,s.W,4)[1])
# 4 -------- wobble
o=[]
for r in Table.read(gaia(ID,"EPOCH_ASTROMETRY"),format="votable"):
    g=lambda k:np.ma.filled(np.ma.asarray(r[k],dtype=float),np.nan).ravel()
    tt,w,er,th=map(g,("obs_time_tcb","centroid_pos_al","centroid_pos_error_al","scan_pos_angle"));u=np.ma.filled(np.ma.asarray(r["used_by_agis_al"]),False).astype(bool).ravel()
    if len(w)==0 or not(len(tt)==len(er)==len(th)==len(u)==len(w)): continue
    for j in range(len(w)):
        if u[j] and np.isfinite(tt[j]*w[j]*er[j]*th[j]) and er[j]>0: o.append(((tt[j]+float(r["obs_time_bary_corr"]))/86400e9,w[j],er[j],np.deg2rad(th[j]),float(r["parallax_factor_al"]),int(r["transit_id"])))
tt,w,er,th,pf,tr=np.array(o).T;vis=np.unique(tr);ix=[np.where(tr==q)[0] for q in vis];S_,C_=np.sin(th),np.cos(th);y=(tt-2739.375)/365.25;X0=np.column_stack([S_,C_,y*S_,y*C_,pf]);A1=K1c*P*86400/2/np.pi/1.495978707e8
def XO(P_,x): f=2*np.pi*((tt-2740)/P_-x);return np.column_stack([S_*np.sin(f),S_*np.cos(f),C_*np.sin(f),C_*np.cos(f)])
class Noise:
    def __init__(q,jc,jv,ex=None):
        q.L=[np.linalg.inv(np.linalg.cholesky(np.diag(er[i]**2+jc**2)+jv**2)) for i in ix];q.ld=-2*sum(np.log(np.diag(l)).sum() for l in q.L);q.Q=np.linalg.qr(q.a(X0 if ex is None else np.column_stack([X0,ex])))[0]
    def a(q,m): return np.concatenate([l@m[i] for l,i in zip(q.L,ix)])
    def pr(q,v): return v-q.Q@(q.Q.T@v)
def ml(ex=None): return min((float((z.pr(z.a(w))**2).sum()+z.ld),a,b) for a in np.arange(0,.1,.01) for b in np.arange(0,.12,.01) for z in[Noise(a,b,ex)])
m0,m1=ml(),ml(XO(P,p[2]));N0=Noise(*m0[1:]);b0=N0.pr(N0.a(w));per=1/np.linspace(1/400,1/5,6000);pw=[]
for q in per: B_=N0.pr(N0.a(XO(q,0)));h=B_.T@b0;pw.append(h@np.linalg.solve(B_.T@B_,h))
pw=np.array(pw);N1=Noise(*m1[1:]);b1=N1.pr(N1.a(w));B1=N1.pr(N1.a(XO(P,p[2])));G1=B1.T@B1;h1=B1.T@b1;ci=np.linspace(-.995,.995,160);Om=np.linspace(0,2*np.pi,144,endpoint=False);CI,OM=np.meshgrid(ci,Om,indexing="ij");inc=np.degrees(np.arccos(abs(ci)))
def wob(plx): a=A1*plx/np.sqrt(1-CI**2);T=np.array([a*np.sin(OM),a*CI*np.cos(OM),a*np.cos(OM),-a*CI*np.sin(OM)]);return np.tensordot(h1,T,1),np.einsum("iab,ij,jab->ab",T,G1,T)
def qn(x,W,q=(.025,.5,.975)): k=np.argsort(x);return [round(float(a),2) for a in np.interp(q,np.cumsum(W[k])/W.sum(),x[k])]
dk={}
for plx in(.443,.50): a_,b_=wob(plx);W=np.exp((2*a_-b_-(2*a_-b_).max())/2).sum(1);dk[f"parallax {plx}"]=qn(inc,W)
OUT["wobble"]=dict(visits=len(vis),measurements=len(w),noise_without_orbit=[round(x,2) for x in m0[1:]],noise_with_orbit=[round(x,2) for x in m1[1:]],gain_in_2lnL=round(m0[0]-m1[0],1),best_period_from_positions_alone=round(float(per[pw.argmax()]),2),tilt_if_companion_gives_no_light=dk)
# 5 -------- brightness
PH=Table.read(gaia(ID,"EPOCH_PHOTOMETRY"),format="votable");OUT["gaia_brightness"]={}
for b in("g","bp","rp"):
    x=fl(PH[b+"_obs_time"]);m_=fl(PH[b+"_mag"]);k=np.isfinite(x*m_);x,m_=x[k],m_[k];H_=np.column_stack([np.ones(len(x))]+[g(2*np.pi*j*(x-Tc)/P) for j in(1,2,3,4) for g in(np.cos,np.sin)]);f_=10**(-.4*(m_-np.median(m_)));q=np.linalg.lstsq(H_,f_,rcond=None)[0];r=f_-H_@q;er_=np.sqrt(np.diag(np.linalg.inv(H_.T@H_))*r.var());rr=[]
    for Lp in np.exp(np.linspace(np.log(60),np.log(4000),1500)): X=np.column_stack([H_,np.cos(2*np.pi*x/Lp),np.sin(2*np.pi*x/Lp)]);q2=np.linalg.lstsq(X,f_,rcond=None)[0];rr.append((((f_-X@q2)**2).sum(),Lp,np.hypot(*q2[-2:])))
    OUT["gaia_brightness"][b]=dict(tidal_ppt=round(1e3*q[3]/q[0],1),err=round(1e3*er_[3],1),scatter_ppt=round(1e3*r.std(),1),strongest_long_cycle=[round(min(rr)[1]),round(1e3*min(rr)[2],1)])
c2t=[]
for S in(9,36,63,90):
    d=fits.open(qlp(S))[1].data;f=d["SAP_FLUX"].astype(float);k=(d["QUALITY"]==0)&np.isfinite(f);x=d["TIME"][k]+2457000-2455197.5;f=f[k]/np.median(f[k]);A=np.column_stack([np.ones(len(x))]+[g(2*np.pi*j*(x-Tc)/P) for j in(1,2) for g in(np.cos,np.sin)]);q=np.linalg.lstsq(A,f,rcond=None)[0];c2t.append(1e3*q[3]/q[0])
OUT["tess_tidal_ppt"]=np.round(c2t,1).tolist()
# 6 -------- masses
so=pathlib.Path(tempfile.mkdtemp())/"roche.so";subprocess.run(["gcc","-O3","-ffast-math","-shared","-fPIC","-o",str(so),str(HERE/"roche.c"),"-lm"],check=True)
L=ctypes.CDLL(str(so));_d=np.ctypeslib.ndpointer(dtype=float,flags="C");_c=ctypes.c_double;L.roche.argtypes=[_c]*5+[ctypes.c_int,_d,_d,ctypes.c_int]+[_d]*5;F48=np.arange(48)/48
def rch(q,f,i,be): F=np.zeros((48,1));V=np.zeros(48);S=V.copy();r=np.zeros(2);L.roche(q,f,np.radians(i),6600.,be,1,np.array([.622]),np.array([.53]),48,F48,F,V,S,r);return 2e3*((F[:,0]/F.mean()-1)*np.cos(4*np.pi*F48)).mean(),r[0]
Q=np.array([.03,.05,.08,.12,.17,.23,.3,.4,.6,.9]);FL=np.array([.5,.6,.7,.8,.87,.94,1.]);I=np.arange(30,91,6.);B=np.array([.05,.15,.25]);R_=np.array([[[[rch(q,f,i,be) for i in I] for f in FL] for q in Q] for be in B]);HI=RG((B,np.log(Q),FL,I),R_[...,0]);RA=RG((np.log(Q),FL),R_[0,:,:,0,1])
rng=np.random.default_rng(4);M=1200000;q=np.exp(rng.uniform(np.log(.031),np.log(.89),M));ff=rng.uniform(.5,1,M);cs=rng.uniform(0,np.cos(np.radians(30.1)),M);i=np.degrees(np.arccos(cs));be=rng.uniform(.05,.25,M);lt=rng.uniform(0,.6,M);plx=rng.uniform(.443,.50,M);si=np.sin(np.radians(i))
Kd=rng.normal(K1c,eK1,M);M2=1.0361e-7*P*Kd**3*(1+q)**2/si**3;M1=q*M2;R1=RA(np.c_[np.log(q),ff])*4.2083*(P*P*(M1+M2))**(1/3);vs=2*np.pi*R1*6.957e5/(P*86400)*si;c2=HI(np.c_[be,np.log(q),ff,i])*(1-lt);sz=1-lt*(1+q)
la=np.full(M,-1e9);pg=np.linspace(.443,.50,7);sg=np.linspace(-.2,1,49);tab=np.empty((7,49,80));cp=ci[80:]
for a,x in enumerate(pg):
    h_,g_=wob(x)
    for b,z in enumerate(sg): t_=np.exp(np.clip((2*z*h_-z*z*g_)/2-150,-600,300)).sum(1);tab[a,b]=np.log(t_[80:]+t_[:80][::-1]+1e-300)
la=RG((pg,sg,cp),tab,bounds_error=False,fill_value=None)(np.c_[plx,np.clip(sz,-.2,1),np.clip(cs,cp[0],cp[-1])]);la-=la.max()
Rb=17.34/1.9986/plx*np.sqrt(1-lt);lr=-.5*(np.maximum(np.maximum(.76*Rb-R1,R1-1.03*Rb),0)/1.)**2          # radius from brightness; 0.76 is for the hotter RVS temperature
t_l=-.5*((c2-OUT["gaia_brightness"]["g"]["tidal_ppt"])/4)**2;t_s=-.5*((vs-21.55)/4)**2;dat=t_l+t_s+lr;dk2=-.5*((q*Kd-K2c)/eK2)**2;OUT["masses_95pc"]={};sv={}
for nm,W in {"without the disc speed":np.exp(dat+la),"with the disc speed":np.exp(dat+la+dk2),"with the disc speed, companion light under 5%":np.exp(dat+la+dk2)*(lt<.05),"all but the spin":np.exp(t_l+lr+la+dk2),"all but the tidal signal":np.exp(t_s+lr+la+dk2),"all but the radius":np.exp(t_l+t_s+la+dk2),"all but the wobble":np.exp(dat+dk2),"disc speed, wobble and velocities only":np.exp(la+dk2)}.items():
    OUT["masses_95pc"][nm]=dict(giant=qn(M1,W),companion=qn(M2,W),tilt=qn(i,W),lobe_filling=qn(ff,W),companion_light_fraction=qn(lt,W),radius=qn(R1,W),chance_companion_above_3=round(float(W[M2>3].sum()/W.sum()),2),chance_companion_above_5=round(float(W[M2>5.09].sum()/W.sum()),3),chance_giant_above_3=float(f"{W[M1>3].sum()/W.sum():.1e}"),samples=int(W.sum()**2/(W**2).sum()));sv[nm]=rng.choice(M,3000,p=W/W.sum())
k=sv["with the disc speed"];np.savez(DATA/"plot.npz",vv=vv,prof=prof,per=per,pw=pw,M1=M1[k],M2=M2[k],P=P)
(HERE/"results.json").write_text(json.dumps(OUT,indent=1,default=float)+"\n");print(json.dumps(OUT,indent=1,default=float))
