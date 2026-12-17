#!/usr/bin/env python3
"""Independent audit of 31 tidally distorted giants (Project VULTUR list), with a closer look at TIC 210071950 and TIC 79909350.
Usage: python3 audit.py [data_folder]     needs numpy, scipy, astropy, gcc. Downloads about 25 MB on the first run (20-40 min: the Gaia server is slow); then about 4 min.
1 tidal signals of all 31 stars in Gaia  2 TESS sectors of TIC 210071950  3 search for gas and second stars in 9 systems and 7 control binaries
4 TIC 210071950: speeds, gas profile and gas speed, fake data, wobble, masses   5 TIC 79909350 and two weaker cases: stress tests of the second star"""
import sys,os,csv,json,ctypes,subprocess,tempfile,pathlib,urllib.request,warnings
import numpy as np
warnings.filterwarnings("ignore")
HERE=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
from sb2 import *
from astropy.io import fits
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.interpolate import RegularGridInterpolator as RG
DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");DATA.mkdir(exist_ok=True,parents=True);OUT={};LED=HERE.parents[4]/"findings/code/vultur-tidal-dark-companion-candidates/ledger.csv"
TOP,HID,HINT="5867731646316305536","5833927367482437120",("505042597305538944","4055067366503517952");ALSO=("5643252161241163392","2009208966914852096","6132401829045472256","3155317755733917952","5909427944741017984")
CTRL={"423427738955239936":105.099,"844176650958726144":46.881,"486148348965519360":51.772,"1272856855736663040":30.8,"450207237998808064":37.113,"5345306191114022272":24.802,"6790555608096181120":2.7597}
REAL={"1783437478347254272":4524,"4497029912259185664":4642,"4867605119390144640":4959,"381669249398576896":5218,"3779486081343943296":5559,"1236539883590875392":5869,"2620911059745700992":6261,"1217195037356631680":6631,"5563082778424141184":6879,"5657953658189672448":7360}
def get(u,p,t=500):
    if not p.exists(): p.write_bytes(urllib.request.urlopen(u,timeout=t).read())
    return str(p)
gaia=lambda i,k:get(f"https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+{i}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE={k}&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=votable",DATA/f"{i}_{k}.vot")
def qlp(tic,s): z=f"{tic:016d}";d="/".join(z[i:i+4] for i in(0,4,8,12));return get(f"https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HLSP/qlp/s{s:04d}/{d}/hlsp_qlp_tess_ffi_s{s:04d}-{z}_tess_v01_llc.fits",DATA/f"qlp_{tic}_{s}.fits")
L=list(csv.DictReader(open(LED if LED.exists() else DATA/"ledger.csv")));PER={r["source_id"]:float(r["P_d"]) for r in L};star=lambda i,P:Star(gaia(i,"EPOCH_SPECTRUM_RVS"),gaia(i,"EPOCH_PARAMETERS_RVS_SINGLE"),P)
# 1 -------- tidal signals
def harm(i,P,b,Tc=0,nh=2,clip=5):
    H=Table.read(gaia(i,"EPOCH_PHOTOMETRY"),format="votable");x,m=fl(H[b+"_obs_time"]),fl(H[b+"_mag"]);k=np.isfinite(x*m);x,m=x[k],m[k];f=10**(-.4*(m-np.median(m)));A=np.column_stack([np.ones(len(x))]+[g(2*np.pi*j*(x-Tc)/P) for j in range(1,nh+1) for g in(np.cos,np.sin)]);k=np.ones(len(x),bool)
    for _ in range(5): q=np.linalg.lstsq(A[k],f[k],rcond=None)[0];r=f-A@q;k=abs(r)<clip*1.48*np.median(abs(r[k]))
    return q,np.sqrt(np.diag(np.linalg.inv(A[k].T@A[k]))*r[k].var()),x,m,k
rows=[]
for r in L:
    q,e,x,m,k=harm(r["source_id"],PER[r["source_id"]],"g");a=1e3*np.hypot(*q[3:5])/q[0];er=1e3*float(np.hypot(*e[3:5]))/2**.5;pub=float(r["a2_sap_ppm"])/1e3;rows.append([r["source_id"],r["tic"],r["P_d"],round(pub,1),round(a,1),round(er,1),round(pub/a,2),len(x)])
with open(HERE/"tidal_signals.csv","w",newline="") as f: w_=csv.writer(f);w_.writerow(["gaia_dr4_id","tic","period_d","published_tess_ppt","gaia_g_ppt","gaia_error_ppt","published_over_gaia","gaia_points"]);w_.writerows(rows)
oth=[r for r in rows if r[0]!=TOP];rt=[r[6] for r in oth];OUT["tidal_signals"]=dict(top=dict(zip(("published_ppt","gaia_ppt","error","ratio"),[r for r in rows if r[0]==TOP][0][3:7])),others=len(oth),weakest_gaia_detection_sigma=round(min(r[4]/r[5] for r in oth),1),ratio_median=round(float(np.median(rt)),2),ratio_range=[min(rt),max(rt)])
# 2 -------- TIC 210071950: orbit, Gaia light curve, TESS sectors
def orbit(i,P):
    E=Table.read(gaia(i,"EPOCH_PARAMETERS_RVS_SINGLE"),format="votable");t=fl(E["obs_time_rv"])+np.nan_to_num(fl(E["obs_time_bary_corr"]))/86400e9;v=fl(E["radial_velocity"]);e=fl(E["radial_velocity_error"]);k=np.isfinite(t*v*e);t,v,e=t[k],v[k],e[k];best=None
    for x in np.arange(8)/8:
        r=least_squares(lambda p:(v-p[0]-p[1]*np.sin(2*np.pi*((t-2740)/p[3]-p[2])))/e,[np.median(v),np.ptp(v)/2,x,P],x_scale=[1,1,.01,1e-2])
        if best is None or r.cost<best.cost:best=r
    p=best.x
    if p[1]<0:p[1]*=-1;p[2]+=.5
    return p,2*best.cost,len(v)
p,c2,nv=orbit(TOP,PER[TOP]);P,K,x0=p[3],p[1],p[2];Tc=2740+P*(x0-.5);T_={b:harm(TOP,P,b,Tc,4,4) for b in("g","bp","rp")};OUT["TIC_210071950"]=dict(P=round(P,3),K1_gaia_velocities=round(K,1),visits=nv,chi2=round(c2,1),gaia_tidal_ppt={b:[round(1e3*T_[b][0][3]/T_[b][0][0],1),round(1e3*T_[b][1][3],1)] for b in T_},gaia_full_range_mag=round(float(np.ptp(T_["g"][3])),3));O=OUT["TIC_210071950"]
qg=T_["g"][0];model=lambda x:np.column_stack([np.ones(len(x))]+[g(2*np.pi*j*(x-Tc)/P) for j in(1,2,3,4) for g in(np.cos,np.sin)])@qg/qg[0];O["tess_sectors"]={};tess={}
for s in(11,38,99,100,101,102):
    d=fits.open(qlp(210071950,s))[1].data;f=d["SAP_FLUX"].astype(float);k=(d["QUALITY"]==0)&np.isfinite(f);x,f=d["TIME"][k]+2457000-2455197.5,f[k];tess[s]=(x,f);A=np.column_stack([np.ones(len(x)),model(x)-1]);k=np.ones(len(x),bool)
    for _ in range(4): q=np.linalg.lstsq(A[k],f[k],rcond=None)[0];r=f-A@q;k=abs(r)<4*1.48*np.median(abs(r[k]))
    O["tess_sectors"][s]=dict(size_relative_to_gaia_shape=round(float(q[1]),1),correlation_with_gaia_shape=round(float(np.corrcoef(model(x)[k],f[k])[0,1]),2),lowest_and_highest_flux=np.percentile(f,[.5,99.5]).round(2).tolist())
# 3 -------- gas and second-star search
grid=np.exp(np.arange(n)*D)*lam[0];dv=D*cl;pol=np.vander(np.linspace(-1,1,n),4);CA=((850.036,.6),(854.444,1.),(866.452,.9));gas=lambda br:sum(a*np.exp(-.5*((grid/l-1)*cl/br)**2) for l,a in CA)
def real(i):
    y=np.asarray(Table.read(gaia(i,"MEAN_SPECTRUM_RVS"),format="votable")[0]["flux"],float);y=np.interp(grid,lam,np.where(np.isfinite(y),y,1));b=(grid>847)&(grid<869);k=b
    for _ in range(12): c=pol@np.linalg.lstsq(pol[k],y[k],rcond=None)[0];r=y/c-1;q=max(1.48*np.median(abs(r[k]-np.median(r[k]))),.004);k=b&(r>-q)&(r<3*q)
    return y/c-1
G5=real("3779486081343943296");KG=np.arange(-30,91,5.)
def scan(s,tp,W=None,F=None,v1=None):
    s.fit(W=W,F=F,v1=v1);g=np.array([s.amp(tp,k) for k in KG]);sg=g[:,0]/g[:,1];j=int(sg.argmax());return dict(sigma=round(float(sg[j]),1),speed=float(KG[j]),light=round(float(g[j,0]),3))
fast=lambda s:s.W*(abs(s.s)>.6)[:,None];OUT["search"]={};ST={}
for i in(TOP,HID,*HINT,*ALSO,*CTRL):
    s=ST[i]=star(i,CTRL.get(i) or PER[i]);OUT["search"][i]=dict(kind="control" if i in CTRL else "list",visits=s.N,signal_to_noise=round(float(np.median((s.F/s.R)[s.W>0])),1),gas=scan(s,gas(160)),second_star=scan(s,G5),second_star_fast_visits=scan(s,G5,fast(s)))
# 4 -------- TIC 210071950 from its spectra
def mat(vs):
    I,J,X=[],[],[]
    for a,u in enumerate(vs): i,f,ok=sh(u);q=np.where(ok)[0];I+=[a*n+q]*2;J+=[i[q],i[q]+1];X+=[1-f[q],f[q]]
    return sp.csr_matrix((np.concatenate(X),(np.concatenate(I),np.concatenate(J))),shape=(len(vs)*n,n))
RE=sp.block_diag([10*sp.csr_matrix(D2.T@D2)+.1*sp.eye(n)]*2)
def pair(s,k1,k2,F,W,vis=None,nm=None,nit=3):
    vis=np.arange(s.N) if vis is None else vis;A=sp.hstack([mat(s.gam+k1*s.s[vis]),mat(s.gam-k2*s.s[vis])]).tocsr();F,w0=F[vis],W[vis];nm=np.array([leg@np.linalg.lstsq(leg[w>0],f[w>0],rcond=None)[0] for f,w in zip(F,w0)]) if nm is None else nm
    for _ in range(nit):
        w=(w0*nm**2).ravel();z=splu((A.T@sp.diags(w)@A+RE).tocsc()).solve(A.T@(w*(F/nm-1).ravel()));m=1+(A@z).reshape(F.shape);nm=np.linalg.solve(np.einsum("ep,pa,pb->eab",w0*m*m,leg,leg),np.einsum("ep,pa->ea",w0*m*F,leg)[...,None])[...,0]@leg.T
    return float((w0*(F-nm*m)**2).sum()+z@(RE@z)),z,nm
def mini(x,y): i=int(np.clip(np.argmin(y),1,len(x)-2));q=np.polyfit(x[i-1:i+2],y[i-1:i+2],2);return float(-q[1]/2/q[0]) if q[0]>0 else float(x[np.argmin(y)])
st=ST[TOP]
def k1of(F,W,vis=None): vis=np.arange(st.N) if vis is None else np.asarray(vis);vis=vis[(W[vis]>0).sum(1)>40];nm=pair(st,74,12,F,W,vis,nit=8)[2];g=np.arange(64,92,2.);return round(mini(g,[min(pair(st,a,b,F,W,vis,nm)[0] for b in(0,12,24,36)) for a in g]),1)
noca=(abs(lam-850.04)>1.6)&(abs(lam-854.44)>1.8)&(abs(lam-866.45)>1.8);ev,od=range(0,st.N,2),range(1,st.N,2);sp1={"all":k1of(st.F,st.W),"without calcium lines":k1of(st.F,st.W*noca),"even visits":k1of(st.F,st.W,ev),"odd visits":k1of(st.F,st.W,od),"without calcium, even":k1of(st.F,st.W*noca,ev),"without calcium, odd":k1of(st.F,st.W*noca,od)}
_,z0,nm0=pair(st,72.5,15,st.F,st.W,nit=12);rng=np.random.default_rng(1)
def sh_(z,u): i,f,_=sh(u);return z[i]*(1-f)+z[i+1]*f
def fake(a,b,co): return np.where(st.W>0,nm0*(1+np.array([sh_(z0[:n],st.gam+a*st.s[e])+sh_(co,st.gam-b*st.s[e]) for e in range(st.N)]))+rng.normal(0,1,st.F.shape)*st.R,0)
fk={f"true {a}":k1of(fake(a,15,z0[n:]),st.W) for a in(72.5,80.4)};K1c,eK1=72.5,1.2
def prof(z,l): x=(grid/l-1)*cl;y=z[n:];y=y-y[(abs(x)>320)&(abs(x)<450)].mean();return [round(100*float(y[abs(x-u)<15].mean()),1) for u in vv]
vv=np.arange(-300,301,25);PF={l:prof(z0,l) for l,_ in CA};w3=np.array([.6,1,.9]);tri=lambda q:dict(left_peak=round(float(np.mean(q[7:10])),1),middle=round(float(np.mean(q[11:14])),1),right_peak=round(float(np.mean(q[15:18])),1))
with open(HERE/"gas_profile.csv","w",newline="") as f: w_=csv.writer(f);w_.writerow(["speed_km_s"]+[f"CaII_{l}nm_percent" for l in PF]);w_.writerows([[int(u)]+[PF[l][j] for l in PF] for j,u in enumerate(vv)])
tests={};bump=lambda br,q:sum(a*(np.exp(-.5*(((grid/l-1)*cl-q)/br)**2)+np.exp(-.5*(((grid/l-1)*cl+q)/br)**2))/2 for l,a in CA)
for nm,co in(("no gas",np.zeros(n)),("one peak",.22*bump(120,0)),("two peaks",.4*bump(60,95))): tests[nm]=tri(prof(pair(st,K1c,15,fake(K1c,15,co),st.W,nit=8)[1],854.444))
half={nm:tri(prof(pair(st,K1c,15,st.F,st.W,np.array(v),nit=8)[1],854.444)) for nm,v in(("even",ev),("odd",od))}
O.update(giant_speed=sp1,giant_speed_fake_data=fk,giant_speed_adopted=[K1c,eK1],gas_percent_of_starlight={str(l):tri(PF[l]) for l in PF},gas_854nm_halves=half,gas_854nm_fake_data=tests,f_M_from_spectra=round(1.0361e-7*P*K1c**3,2),f_M_published=1.587)
# what speed does the gas have? bell-shaped and flat-topped profiles, all visits and the fast ones; loss = fit quality lost (sigma squared) if the gas stood still, or moved at 15 km/s against the visible star
flat=lambda w_,e_:sum(a*.5*(np.tanh(((grid/l-1)*cl+w_)/e_)-np.tanh(((grid/l-1)*cl-w_)/e_)) for l,a in CA);GS=np.arange(-80,121,5.);O["gas_speed_tests"]={}
for nm,tp in(("bell 110",gas(110)),("flat 140",flat(140,50)),("flat 160",flat(160,60))):
    for lb,w0 in(("all visits",st.W),("fast visits",fast(st))):
        st.fit(W=w0,v1=st.gam+K1c*st.s);g=np.array([st.amp(tp,k) for k in GS]);x2=(g[:,0]/g[:,1])**2*np.sign(g[:,0]);l_=x2.max()-np.interp([0,15],GS,x2);O["gas_speed_tests"][nm+", "+lb]=dict(best_speed=float(GS[x2.argmax()]),sigma=round(float(x2.max()**.5),1),loss_if_still=round(float(l_[0])),loss_if_15=round(float(l_[1])))
O["gas_854nm_if_gas_moves_at"]={k:tri(prof(pair(st,K1c,k,st.F,st.W,nit=8)[1],854.444)) for k in(0,15,45,90,120)}
a_,b_=[],[]
for e in range(st.N):
    k=st.W[e]>0;x=lam*(1+(st.gam+K1c*st.s[e])/cl);c=np.polyval(np.polyfit(lam[k]-858,st.F[e][k],1),lam-858);a_.append(np.interp(x,lam[k],(st.F[e]/c)[k]));b_.append(np.interp(x,lam[k],st.W[e][k]))
ms=(np.array(a_)*b_).sum(0)/np.sum(b_,0);O["calcium_line_centres"]={"this star":[round(float(ms[np.argmin(abs(lam-l))]/np.median(ms)),2) for l,_ in CA],**{f"real star, {REAL[j]} K":[round(float(1+real(j)[np.argmin(abs(grid-l))]),2) for l,_ in CA] for j in("1217195037356631680","5563082778424141184","5657953658189672448")}}
for s_ in tess: O["tess_sectors"][s_]["share_of_points_below_4_percent"]=round(float((tess[s_][1]<.04).mean()),3)
# which real stars resemble the visible star (calcium lines left out; small shifts, rotation and line depth free)
def rot(v,eps=.6):
    if v==0: return np.ones(1)
    m=int(np.ceil(v/dv))+1;o=21;x=np.arange(-m*o,m*o+1)/o*dv/v;k=np.where(abs(x)<1,2*(1-eps)*np.sqrt(np.clip(1-x*x,0,1))+.5*np.pi*eps*(1-x*x),0);b=np.add.reduceat(np.pad(k,(o//2,o-1-o//2)),np.arange(0,len(k)+o-1,o));return b/b.sum()
mk=(grid>847.5)&(grid<868.5)&np.all([abs(grid-l)>1.4 for l,_ in CA],0);P6=np.vander(np.linspace(-1,1,n),7);tm={}
for j,T in REAL.items(): tp=real(j);tm[str(T)]=min(float((((lambda X:X@np.linalg.lstsq(X,z0[:n][mk],rcond=None)[0])(np.column_stack([P6,np.roll(np.convolve(tp,rot(v_),"same"),d)])[mk])-z0[:n][mk])**2).sum()) for v_ in range(0,61,6) for d in(-1,0,1))
O["visible_star_mismatch_by_temperature"]={k:round(v/min(tm.values()),2) for k,v in tm.items()}
o=[]
for r in Table.read(gaia(TOP,"EPOCH_ASTROMETRY"),format="votable"):
    g=lambda k:np.ma.filled(np.ma.asarray(r[k],dtype=float),np.nan).ravel();tt,w,er,th=map(g,("obs_time_tcb","centroid_pos_al","centroid_pos_error_al","scan_pos_angle"));u=np.ma.filled(np.ma.asarray(r["used_by_agis_al"]),False).astype(bool).ravel()
    if len(w)==0 or not(len(tt)==len(er)==len(th)==len(u)==len(w)): continue
    o+=[((tt[j]+float(r["obs_time_bary_corr"]))/86400e9,w[j],er[j],np.deg2rad(th[j]),float(r["parallax_factor_al"]),int(r["transit_id"])) for j in range(len(w)) if u[j] and np.isfinite(tt[j]*w[j]*er[j]*th[j]) and er[j]>0]
tt,w,er,th,pf,tr=np.array(o).T;vis=np.unique(tr);ix=[np.where(tr==q)[0] for q in vis];S_,C_=np.sin(th),np.cos(th);y=(tt-2739.375)/365.25;X0=np.column_stack([S_,C_,y*S_,y*C_,pf])
def XO(P_,x): f=2*np.pi*((tt-2740)/P_-x);return np.column_stack([S_*np.sin(f),S_*np.cos(f),C_*np.sin(f),C_*np.cos(f)])
class Noise:
    def __init__(q,jc,jv,ex=None): q.L=[np.linalg.inv(np.linalg.cholesky(np.diag(er[i]**2+jc**2)+jv**2)) for i in ix];q.ld=-2*sum(np.log(np.diag(l)).sum() for l in q.L);q.Q=np.linalg.qr(q.a(X0 if ex is None else np.column_stack([X0,ex])))[0]
    def a(q,m): return np.concatenate([l@m[i] for l,i in zip(q.L,ix)])
    def pr(q,v): return v-q.Q@(q.Q.T@v)
ml=lambda ex=None:min((float((z.pr(z.a(w))**2).sum()+z.ld),a,b) for a in np.arange(0,.16,.02) for b in np.arange(0,.2,.02) for z in[Noise(a,b,ex)])
m0,m1=ml(),ml(XO(P,x0));N0=Noise(*m0[1:]);b0=N0.pr(N0.a(w));per=1/np.linspace(1/2000,1/8,5000);pw=[]
for q in per: B_=N0.pr(N0.a(XO(q,0)));h=B_.T@b0;pw.append(h@np.linalg.solve(B_.T@B_,h))
pw=np.array(pw);far=abs(1/per-1/P)>.0008;N1=Noise(*m1[1:]);b1=N1.pr(N1.a(w));B1=N1.pr(N1.a(XO(P,x0)));G1=B1.T@B1;h1=B1.T@b1
O["wobble"]=dict(visits=len(vis),gain_in_2lnL=round(m0[0]-m1[0],1),best_period_from_positions_alone=round(float(per[pw.argmax()]),2),its_gain=round(float(pw.max()),1),next_best=[round(float(per[far][pw[far].argmax()]),1),round(float(pw[far].max()),1)])
so=pathlib.Path(tempfile.mkdtemp())/"roche.so";subprocess.run(["gcc","-O3","-ffast-math","-shared","-fPIC","-o",str(so),str(HERE/"roche.c"),"-lm"],check=True)
Lc=ctypes.CDLL(str(so));_d=np.ctypeslib.ndpointer(dtype=float,flags="C");_c=ctypes.c_double;Lc.roche.argtypes=[_c]*5+[ctypes.c_int,_d,_d,ctypes.c_int]+[_d]*5;F48=np.arange(48)/48
def rch(q,f,i,be): F=np.zeros((48,1));V=np.zeros(48);S=V.copy();r=np.zeros(2);Lc.roche(q,f,np.radians(i),6700.,be,1,np.array([.622]),np.array([.55]),48,F48,F,V,S,r);return 2e3*((F[:,0]/F.mean()-1)*np.cos(4*np.pi*F48)).mean(),r[0]
Q=np.array([.03,.05,.08,.12,.17,.23,.3,.4,.6,.9,1.3]);FL=np.array([.4,.5,.6,.7,.8,.87,.94,1.]);I=np.array([8,14,20,26,32,38,44,50,56,62,68,74,80,90.]);BE=np.array([.05,.15,.25]);R_=np.array([[[[rch(q,f,i,be) for i in I] for f in FL] for q in Q] for be in BE]);HI=RG((BE,np.log(Q),FL,I),R_[...,0]);RA=RG((np.log(Q),FL),R_[0,:,:,0,1])
O["largest_possible_tidal_signal_ppt"]=round(-float(R_[...,0].min()))
ci=np.linspace(-.995,.995,160);Om=np.linspace(0,2*np.pi,144,endpoint=False);CI,OM=np.meshgrid(ci,Om,indexing="ij");plr=(.50,.56);A1=K1c*P*86400/2/np.pi/1.495978707e8;pg=np.linspace(*plr,4);sg=np.linspace(-.6,1,65);tab=np.empty((4,65,80));cp=ci[80:]
for a,x in enumerate(pg):
    al=A1*x/np.sqrt(1-CI**2);Tt=np.array([al*np.sin(OM),al*CI*np.cos(OM),al*np.cos(OM),-al*CI*np.sin(OM)]);h_=np.tensordot(h1,Tt,1);g_=np.einsum("iab,ij,jab->ab",Tt,G1,Tt)
    for b,z in enumerate(sg): t_=np.exp(np.clip((2*z*h_-z*z*g_)/2-30,-600,300)).sum(1);tab[a,b]=np.log(t_[80:]+t_[:80][::-1]+1e-300)
LA=RG((pg,sg,cp),tab,bounds_error=False,fill_value=None);c2g=O["gaia_tidal_ppt"]["g"][0];sv=None
def masses(use="kwtr",dark=False,K1=(K1c,eK1),R0=(17,22),runs=5,M=1000000,keep=False):
    Z=[]
    for sd in range(runs):
        g=np.random.default_rng(sd);q=np.exp(g.uniform(np.log(.031),np.log(1.29),M));ff=g.uniform(.4,1,M);cs=g.uniform(0,np.cos(np.radians(8.1)),M);i=np.degrees(np.arccos(cs));be=g.uniform(.05,.25,M);lt=np.zeros(M) if dark else g.uniform(0,.7,M);plx=g.uniform(*plr,M);si=np.sqrt(1-cs**2);k1=g.normal(*K1,M)
        M2=1.0361e-7*P*k1**3*(1+q)**2/si**3;M1=q*M2;R1=RA(np.c_[np.log(q),ff])*4.2083*(P*P*(M1+M2))**(1/3);l=np.where(M2>60,-1e3,0.)
        if "w" in use: l+=LA(np.c_[plx,np.clip(1-lt*(1+q),-.6,1),np.clip(cs,cp[0],cp[-1])])
        if "r" in use: l-=.5*((R1/(g.uniform(*R0,M)*.527/plx*np.sqrt(1-lt))-1)/.05)**2              # Ks = 8.23; 17-22 solar radii covers 5,800-7,400 K
        if "t" in use: l-=.5*((HI(np.c_[be,np.log(q),ff,i])*(1-lt)-c2g)/4)**2
        if "k" in use: l-=.5*((q*k1-17)/15)**2
        k=l>l.max()-16;Z.append(np.array([M1,M2,i,lt,R1,ff,l])[:,k])
    Z=np.hstack(Z);pp=np.exp(Z[-1]-Z[-1].max());qn=lambda v:[round(float(x),2) for x in np.interp([.025,.5,.975],np.cumsum(pp[np.argsort(v)])/pp.sum(),np.sort(v))]
    if keep: global sv;sv=Z[:2,g.choice(len(pp),3000,p=pp/pp.sum())]
    return dict(visible_star=qn(Z[0]),companion=qn(Z[1]),tilt=qn(Z[2]),companion_light=qn(Z[3]),radius=qn(Z[4]),lobe_filling=qn(Z[5]),best_2lnL=round(2*float(Z[-1].max()),1),samples=int(pp.sum()**2/(pp**2).sum()))
O["masses_95pc"]={"everything":masses(keep=True),"if the companion gave no light":masses(dark=True),"without the wobble":masses("ktr"),"without the tidal signal":masses("kwr"),"without the radius":masses("kwt"),"with the published speed":masses(K1=(80.4,1.4))}
# 5 -------- stress tests of second stars
OUT["second_star_tests"]={}
for i in(HID,*HINT):
    s=ST[i];N=s.N;on=lambda v:s.W*np.isin(np.arange(N),list(v))[:,None];k1=[];gk=np.arange(s.K1-6,s.K1+6.1,1)
    for a in gk: s.fit(v1=s.gam+a*s.s);k1.append((s.w*(s.F/s.norm-1-s.gi)**2).sum()-max(float(np.divide(*s.amp(G5,k)))**2 for k in(10,20,30,40)))
    Kc=mini(gk,k1);v1=s.gam+Kc*s.s;o=dict(giant_speed=round(Kc,1));W={"all":None,"giant moving fast only":fast(s),"without calcium lines":s.W*noca,"even visits":on(range(0,N,2)),"odd visits":on(range(1,N,2)),"first half":on(range(N//2)),"second half":on(range(N//2,N)),"847-855.6 nm only":s.W*(lam<855.6),"855.6-869 nm only":s.W*(lam>855.6)};o["subsets"]={a:scan(s,G5,b,None,v1) for a,b in W.items()}
    o["real_star_match"]={str(T):{k:v for k,v in scan(s,real(j),None,None,v1).items() if k!="speed"} for j,T in REAL.items()};bs=[scan(s,G5,s.W*np.bincount(rng.integers(0,N,N),minlength=N)[:,None],None,v1) for _ in range(60)];o["resampled"]=dict(speed=[round(float(np.mean([b["speed"] for b in bs])),1),round(float(np.std([b["speed"] for b in bs])),1)],light=[round(float(np.mean([b["light"] for b in bs])),3),round(float(np.std([b["light"] for b in bs])),3)],weakest_sigma=min(b["sigma"] for b in bs))
    s.fit(v1=v1);z1,nm1=s.z.copy(),s.norm.copy();fk_=lambda vary,l:np.where(s.W>0,nm1*(1+np.array([(1+vary*(1-2*s.s[e]**2))*(1-l)*sh_(z1,v1[e])+l*sh_(G5,s.gam-20*s.s[e]) for e in range(N)]))+rng.normal(0,1,s.F.shape)*s.R,0);o["fake_data"]={a:{b:scan(s,G5,w0,f_,v1) for b,w0 in(("all",None),("fast",fast(s)))} for a,f_ in(("giant alone",fk_(0,0)),("giant alone, lines 10% deeper and shallower around the orbit",fk_(.1,0)),("second star with 10%",fk_(0,.1)))}
    k2,e2=o["resampled"]["speed"];q=np.clip(np.random.default_rng(0).normal(k2,e2,100000)/Kc,.02,3);f_=1.0361e-7*PER[i]*Kc**3;o["least_companion_mass"]=np.percentile(f_*(1+q)**2,[2.5,50,97.5]).round(2).tolist();OUT["second_star_tests"][i]=o
# do the second-star signals sit at the right place? scan over speed and over a wrong centre velocity (offset) for every star; then leave visits out for TIC 79909350
G4=real("1783437478347254272");OUT["offset_test"]={}
for i,s in ST.items():
    v1=s.gam+OUT["second_star_tests"][i]["giant_speed"]*s.s if i in OUT["second_star_tests"] else s.v1;s.fit(v1=v1);M_=np.array([[np.divide(*s.amp(G4,k,v0=s.gam+d)) for k in KG] for d in range(-60,61,10)]);a,b=np.unravel_index(M_.argmax(),M_.shape);OUT["offset_test"][i]=dict(sigma_at_right_centre=round(float(M_[6].max()),1),best_sigma_anywhere=round(float(M_.max()),1),at_offset=int(-60+10*a),at_speed=float(KG[b]))
s=ST[HID];o=OUT["second_star_tests"][HID];v1=s.gam+o["giant_speed"]*s.s;s.fit(v1=v1);x2=np.array([np.divide(*s.amp(G4,k)) for k in KG]);o["loss_if_second_light_stood_still"]=round(float(x2.max()**2-np.interp(0,KG,x2)**2),1);ap=np.where(s.s<-.6)[0]
def lo(d): W_=s.W.copy();W_[d]=0;return scan(s,G4,W_,None,v1)
o["approaching_visits"]=len(ap);o["without_each_approaching_visit"]=[lo(d) for d in ap];o["without_all_approaching_visits"]=lo(ap);z=[lo(d) for d in range(s.N)];o["leave_one_out"]=dict(weakest_sigma=min(q["sigma"] for q in z),speeds=[min(q["speed"] for q in z),max(q["speed"] for q in z)])
x,m=T_["g"][2],T_["g"][3];np.savez(DATA/"plot.npz",gx=((x-Tc)/P)%1,gf=10**(-.4*(m-np.median(m))),tx=((np.r_[tess[101][0]]-Tc)/P)%1,tf=tess[101][1],ox=((tess[38][0]-Tc)/P)%1,of=tess[38][1],vv=vv,prof=np.array([PF[l] for l in PF]),M1=sv[0],M2=sv[1],per=per,pw=pw,grid=grid,G5=G5,P=P,Tc=Tc,x0=x0)
(HERE/"results.json").write_text(json.dumps(OUT,indent=1,default=float)+"\n");print(json.dumps(OUT,indent=1,default=float))
