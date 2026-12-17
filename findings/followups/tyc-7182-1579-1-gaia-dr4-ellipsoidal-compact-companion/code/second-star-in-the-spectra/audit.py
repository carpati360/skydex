#!/usr/bin/env python3
"""Independent audit of TYC 7182-1579-1 (Gaia DR4 5422232525706184192).
Usage: python3 audit.py [data_folder]     needs numpy, scipy, astropy, gcc. Downloads about 14 MB on the first run (about 40 min: the Gaia server is slow); then about 4 min.
1 orbit  2 second star's lines, with control binaries  3 speeds of both stars  4 which real stars match  5 fake-data tests  6 wobble in Gaia positions  7 brightness  8 ultraviolet budget  9 masses"""
import sys,os,io,csv,json,time,ctypes,subprocess,tempfile,pathlib,urllib.request,urllib.parse,warnings
import numpy as np
warnings.filterwarnings("ignore")
HERE=pathlib.Path(__file__).resolve().parent;sys.path.insert(0,str(HERE))
from sb2 import *
import scipy.sparse as sp
from scipy.sparse.linalg import splu
from scipy.interpolate import RegularGridInterpolator as RG
DATA=pathlib.Path(sys.argv[1] if len(sys.argv)>1 else "data");DATA.mkdir(exist_ok=True,parents=True);ID="5422232525706184192";OUT={}
FAINT={"6790555608096181120":2.7597,"5620089711849774080":8.26197,"1788540281748282112":11.603,"2909188268223437312":8.147,"4549434388780555008":7.298,"5415458572008488320":7.174,"5530860490659487488":4.892,"5577168660545076736":11.333}
GIANT={"423427738955239936":105.099,"844176650958726144":46.881,"486148348965519360":51.772,"1272856855736663040":30.800,"450207237998808064":37.113,"5345306191114022272":24.802}   # bright red giants in circular orbits, sharper data than the target
REAL={"1783437478347254272":4524,"6259839624749536000":4549,"4497029912259185664":4642,"4867605119390144640":4959,"483366069151842176":5133,"381669249398576896":5218,"3779486081343943296":5559,"1307714501073677696":5561,"1236539883590875392":5869,"2620911059745700992":6261,"1217195037356631680":6631,"5563082778424141184":6879,"5657953658189672448":7360}   # sharp-lined single stars, Gaia GSP-Spec temperature
def gaia(i,kind):
    p=DATA/f"{i}_{kind}.vot"
    if not p.exists(): p.write_bytes(urllib.request.urlopen(f"https://gea.esac.esa.int/data-server/data?ID=Gaia+DR4+{i}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE={kind}&DATA_STRUCTURE=DATAMODEL_GAIA&FORMAT=votable",timeout=500).read())
    return str(p)
star=lambda i,P:Star(gaia(i,"EPOCH_SPECTRUM_RVS"),gaia(i,"EPOCH_PARAMETERS_RVS_SINGLE"),P)
# 1 -------- orbit from Gaia's velocities
E=Table.read(gaia(ID,"EPOCH_PARAMETERS_RVS_SINGLE"),format="votable");t=fl(E["obs_time_rv"])+fl(E["obs_time_bary_corr"])/86400e9;v=fl(E["radial_velocity"]);e=fl(E["radial_velocity_error"]);best=None
for x in np.arange(8)/8:
    r=least_squares(lambda p:(v-p[0]-p[1]*np.sin(2*np.pi*((t-2740)/p[3]-p[2])))/e,[8,64,x,41.986],x_scale=[1,1,.01,1e-2])
    if best is None or r.cost<best.cost:best=r
p=best.x
if p[1]<0:p[1]*=-1;p[2]+=.5
ep=np.sqrt(np.diag(np.linalg.inv(best.jac.T@best.jac))*2*best.cost/(len(v)-4));P,K,x0=p[3],p[1],p[2];Tc=2740+P*(x0-.5);vb=fl(E["vbroad"])[np.array(E["vbroad_validity_flag"]).astype(bool)]
OUT["orbit"]=dict(P=round(P,4),P_err=round(ep[3],4),K1_gaia_velocities=round(K,2),K1_err=round(ep[1],2),visits=len(v),chi2=round(2*best.cost,1),line_width=round(float(np.median(vb)),1),valid_line_widths=len(vb))
# 2 -------- second set of lines: giant free, second star = template at gamma - K2*s
grid=np.exp(np.arange(n)*D)*lam[0];dv=D*cl;pol=np.vander(np.linspace(-1,1,n),4)
def real(i):
    y=np.asarray(Table.read(gaia(i,"MEAN_SPECTRUM_RVS"),format="votable")[0]["flux"],float);y=np.interp(grid,lam,np.where(np.isfinite(y),y,1));b=(grid>847)&(grid<869);k=b
    for _ in range(12): c=pol@np.linalg.lstsq(pol[k],y[k],rcond=None)[0];r=y/c-1;q=max(1.48*np.median(abs(r[k]-np.median(r[k]))),.004);k=b&(r>-q)&(r<3*q)
    return y/c-1
def rot(v,eps=.6):
    if v==0: return np.ones(1)
    m=int(np.ceil(v/dv))+1;o=21;x=np.arange(-m*o,m*o+1)/o*dv/v;k=np.where(abs(x)<1,2*(1-eps)*np.sqrt(np.clip(1-x*x,0,1))+.5*np.pi*eps*(1-x*x),0);b=np.add.reduceat(np.pad(k,(o//2,o-1-o//2)),np.arange(0,len(k)+o-1,o));return b/b.sum()
G5=real("3779486081343943296");KG=np.arange(-30,81,5.);V=np.arange(-300,301,15)
def scan(s,W=None,tp=None,F=None,v1=None):
    s.fit(W=W,F=F,v1=v1);T=s.z.copy() if tp is None else tp;g=np.array([s.amp(T,k) for k in KG]);sg=g[:,0]/g[:,1];j=int(np.clip(sg.argmax(),1,len(KG)-2));h=np.sign(sg)*sg**2;q=np.polyfit(KG[j-1:j+2],h[j-1:j+2],2);k=float(np.clip(-q[1]/2/q[0],KG[0],KG[-1])) if q[0]<0 else float(KG[sg.argmax()])
    return dict(sigma=round(float(sg.max()),1),K2=round(k,1),light=round(float(np.interp(k,KG,g[:,0])),3))
st=star(ID,P);only=lambda sel,s=st:s.W*np.isin(np.arange(s.N),list(sel))[:,None];OUT["second_star"]={};rows=[]
for i,pp in {ID:P,**GIANT,**FAINT}.items():
    s=st if i==ID else star(i,pp);o=dict(kind="target" if i==ID else "bright giant" if i in GIANT else "faint or other",visits=s.N,signal_to_noise=round(float(np.median((s.F/s.R)[s.W>0])),1),K1=round(s.K1,1));o["all visits"]=scan(s)
    T=s.z.copy();o["giant moving fast only"]=scan(s,only(np.where(abs(s.s)>.6)[0],s),T);s.fit();rows.append([i]+[round(float(np.divide(*s.amp(T,20,v0=s.gam+x))),2) for x in V]);OUT["second_star"][i]=o
with open(HERE/"second_star_map.csv","w",newline="") as f: w_=csv.writer(f);w_.writerow(["gaia_dr4_id"]+[f"dv_{x}_km_s" for x in V]);w_.writerows(rows)
# 3 -------- speeds. Giant: both spectra free. Second star: template matching in subsets and resampled visits
def mat(vs):
    I,J,X=[],[],[]
    for a,u in enumerate(vs): i,f,ok=sh(u);q=np.where(ok)[0];I+=[a*n+q]*2;J+=[i[q],i[q]+1];X+=[1-f[q],f[q]]
    return sp.csr_matrix((np.concatenate(X),(np.concatenate(I),np.concatenate(J))),shape=(len(vs)*n,n))
RE=sp.block_diag([10*sp.csr_matrix(D2.T@D2)+.1*sp.eye(n)]*2)
def pair(k1,k2,F,W,vis,nm=None,nit=3):
    A=sp.hstack([mat(st.gam+k1*st.s[vis]),mat(st.gam-k2*st.s[vis])]).tocsr();F,W=F[vis],W[vis].copy();nm=np.array([leg@np.linalg.lstsq(leg[w>0],f[w>0],rcond=None)[0]*1.08 for f,w in zip(F,W)]) if nm is None else nm
    for _ in range(nit):
        w=(W*nm**2).ravel();z=splu((A.T@sp.diags(w)@A+RE).tocsc()).solve(A.T@(w*(F/nm-1).ravel()));m=1+(A@z).reshape(F.shape);nm=np.linalg.solve(np.einsum("ep,pa,pb->eab",W*m*m,leg,leg),np.einsum("ep,pa->ea",W*m*F,leg)[...,None])[...,0]@leg.T
    return float((W*(F-nm*m)**2).sum()+z@(RE@z)),z,nm
def giant_speed(F,W):
    vis=np.where((W>0).sum(1)>60)[0];nm=pair(65,18,F,W,vis,nit=6)[2];a=np.arange(62,69.1,1.);c=[pair(x,18,F,W,vis,nm)[0] for x in a];j=int(np.clip(np.argmin(c),1,len(a)-2));q=np.polyfit(a[j-1:j+2],c[j-1:j+2],2);return round(float(-q[1]/2/q[0]),2)
noca=(abs(lam-850.04)>1.6)&(abs(lam-854.44)>1.8)&(abs(lam-866.45)>1.8);N=st.N;sets={"all":st.W,"without calcium lines":st.W*noca,"even visits":only(range(0,N,2)),"odd visits":only(range(1,N,2)),"first half":only(range(N//2)),"second half":only(range(N//2,N))}
OUT["giant_speed"]={k:giant_speed(st.F,w) for k,w in sets.items()};K1c=round(float(np.mean([OUT["giant_speed"]["all"],OUT["giant_speed"]["without calcium lines"]])),1);eK1=max(.5,float(np.std(list(OUT["giant_speed"].values()))));v1=st.gam+K1c*st.s;OUT["giant_speed_adopted"]=[K1c,round(eK1,1)]
st.fit(v1=v1);T0=st.z.copy();sets.update({f"{a}-{b} nm only":st.W*((lam>a)&(lam<b)) for a,b in((847,853),(853,858),(858,863),(863,869))});OUT["second_star_subsets"]={k:scan(st,w,T0,v1=v1) for k,w in sets.items()}
rng=np.random.default_rng(0);B=[scan(st,st.W*np.bincount(rng.integers(0,N,N),minlength=N)[:,None],T0,v1=v1) for _ in range(100)];bk=np.array([b["K2"] for b in B]);OUT["second_star_resampled"]=dict(K2_mean=round(bk.mean(),1),K2_sd=round(bk.std(),1),K2_95pc=np.percentile(bk,[2.5,97.5]).round(1).tolist(),weakest_sigma=min(b["sigma"] for b in B));K2c,eK2=17.,6.  # covers the full set and the fast-visit set
# could the light come from a third star that stands still? compare the best speed with 0 km/s
def still(W): st.fit(W=W,v1=v1);g=[np.divide(*st.amp(G5,k)) for k in KG];return round(float(np.interp(0,KG,g)),1),round(float(max(g)),1),round(float(max(g)**2-np.interp(0,KG,g)**2),1)
OUT["third_star_standing_still"]=dict(columns="sigma at 0 km/s, sigma at best speed, formal loss in chi2",all_visits=still(st.W),giant_moving_fast_only=still(only(np.where(abs(st.s)>.6)[0])),share_of_resamplings_below_5_km_s=round(float((bk<5).mean()),3))
# 4 -------- which real stars match the second set of lines
OUT["real_star_match"]={};st.fit(v1=v1)
for i,Te in REAL.items():
    tp=real(i);b=max((lambda a:(a[0]/a[1],a[0],br,k2))(st.amp(np.convolve(tp,rot(br),"same"),k2)) for br in(0,10,20,30,45,60,80,100,130) for k2 in(5,10,15,20,25,30));OUT["real_star_match"][str(Te)]=dict(gaia_dr4=i,sigma=round(float(b[0]),2),light=round(float(b[1]),3),extra_blur_km_s=b[2],K2=b[3])
OUT["blur_test_5559K"]={str(br):round(max(float(np.divide(*st.amp(np.convolve(G5,rot(br),"same"),k))) for k in(5,10,15,20,25,30)),2) for br in(0,15,30,45,60,80,100,130)}
# 5 -------- fake data
_,z_,nm_=pair(K1c,K2c,st.F,st.W,np.arange(N),nit=8);g1=z_[:n]
def sh_(z,u): i,f,_=sh(u);return z[i]*(1-f)+z[i+1]*f
def fake(light,k2=17,tp=G5,vary=0): return np.where(st.W>0,nm_*(1+np.array([(1+vary*(1-2*st.s[e]**2))*(1-light)*sh_(g1,v1[e])+light*sh_(tp,st.gam-k2*st.s[e]) for e in range(N)]))+rng.normal(0,1,st.F.shape)*st.R,0)
fast=only(np.where(abs(st.s)>.6)[0]);OUT["fake_data"]={}
for nm,a in {"giant alone":(0,),"giant alone, lines 10% deeper and shallower around the orbit":(0,17,G5,.1),"giant + 5559 K star with 5% of the light, 17 km/s":(.05,),"giant + 5559 K star with 10%, 17 km/s":(.10,),"giant + 5559 K star with 10%, 8 km/s":(.10,8)}.items():
    f_=fake(*a);OUT["fake_data"][nm]={"all visits":scan(st,None,G5,f_,v1),"giant moving fast only":scan(st,fast,G5,f_,v1)}
OUT["same_search_real_data_5559K_template"]={"all visits":scan(st,None,G5,None,v1),"giant moving fast only":scan(st,fast,G5,None,v1)}
# 6 -------- wobble
o=[]
for r in Table.read(gaia(ID,"EPOCH_ASTROMETRY"),format="votable"):
    g=lambda k:np.ma.filled(np.ma.asarray(r[k],dtype=float),np.nan).ravel()
    tt,w,er,th=map(g,("obs_time_tcb","centroid_pos_al","centroid_pos_error_al","scan_pos_angle"));u=np.ma.filled(np.ma.asarray(r["used_by_agis_al"]),False).astype(bool).ravel()
    if len(w)==0 or not(len(tt)==len(er)==len(th)==len(u)==len(w)): continue
    for j in range(len(w)):
        if u[j] and np.isfinite(tt[j]*w[j]*er[j]*th[j]) and er[j]>0: o.append(((tt[j]+float(r["obs_time_bary_corr"]))/86400e9,w[j],er[j],np.deg2rad(th[j]),float(r["parallax_factor_al"]),int(r["transit_id"])))
tt,w,er,th,pf,tr=np.array(o).T;vis=np.unique(tr);ix=[np.where(tr==q)[0] for q in vis];S_,C_=np.sin(th),np.cos(th);y=(tt-2739.375)/365.25;X0=np.column_stack([S_,C_,y*S_,y*C_,pf])
def XO(P_,x): f=2*np.pi*((tt-2740)/P_-x);return np.column_stack([S_*np.sin(f),S_*np.cos(f),C_*np.sin(f),C_*np.cos(f)])
class Noise:
    def __init__(q,jc,jv,ex=None):
        q.L=[np.linalg.inv(np.linalg.cholesky(np.diag(er[i]**2+jc**2)+jv**2)) for i in ix];q.ld=-2*sum(np.log(np.diag(l)).sum() for l in q.L);q.Q=np.linalg.qr(q.a(X0 if ex is None else np.column_stack([X0,ex])))[0]
    def a(q,m): return np.concatenate([l@m[i] for l,i in zip(q.L,ix)])
    def pr(q,v): return v-q.Q@(q.Q.T@v)
def ml(ex=None): return min((float((z.pr(z.a(w))**2).sum()+z.ld),a,b) for a in np.arange(0,.16,.01) for b in np.arange(0,.16,.01) for z in[Noise(a,b,ex)])
m0,m1=ml(),ml(XO(P,x0));N0=Noise(*m0[1:]);b0=N0.pr(N0.a(w));per=1/np.linspace(1/600,1/5,5000);pw=[]
for q in per: B_=N0.pr(N0.a(XO(q,0)));h=B_.T@b0;pw.append(h@np.linalg.solve(B_.T@B_,h))
pw=np.array(pw);N1=Noise(*m1[1:]);b1=N1.pr(N1.a(w));B1=N1.pr(N1.a(XO(P,x0)));G1=B1.T@B1;h1=B1.T@b1;XX=np.column_stack([X0,XO(P,x0)]);A_=N1.a(XX);q=np.linalg.lstsq(A_,N1.a(w),rcond=None)[0];Cq=np.linalg.inv(A_.T@A_)
def ti(q): M=np.array([[q[0],q[1]],[q[2],q[3]]]);u=(M**2).sum()/2;d=np.linalg.det(M);a=np.sqrt(u+np.sqrt(max(u*u-d*d,0)));return a,np.degrees(np.arccos(np.clip(abs(d)/a/a,0,1)))
dr=np.array([ti(z) for z in rng.multivariate_normal(q[5:],Cq[5:,5:],20000)]);aw=K1c*P*86400/2/np.pi/1.495978707e8
far=abs(1/per-1/P)>.0008;OUT["wobble"]=dict(visits=len(vis),measurements=len(w),gain_in_2lnL=round(m0[0]-m1[0],1),best_period_from_positions_alone=round(float(per[pw.argmax()]),2),its_gain=round(float(pw.max()),1),next_best=[round(float(per[far][pw[far].argmax()]),2),round(float(pw[far].max()),1)],parallax_with_orbit=[round(q[4],3),round(Cq[4,4]**.5,3)],size_mas=np.percentile(dr[:,0],[2.5,50,97.5]).round(3).tolist(),tilt_deg=np.percentile(dr[:,1],[2.5,50,97.5]).round(1).tolist(),giant_orbit_au_times_sin_tilt=round(aw,4))
ci=np.linspace(-.995,.995,160);Om=np.linspace(0,2*np.pi,144,endpoint=False);CI,OM=np.meshgrid(ci,Om,indexing="ij")
# 7 -------- brightness
PH=Table.read(gaia(ID,"EPOCH_PHOTOMETRY"),format="votable");OUT["tidal_signal_ppt"]={}
for b in("g","bp","rp"):
    x=fl(PH[b+"_obs_time"]);m_=fl(PH[b+"_mag"]);k=np.isfinite(x*m_);x,m_=x[k],m_[k];f_=10**(-.4*(m_-np.median(m_)));H_=np.column_stack([np.ones(len(x))]+[g(2*np.pi*j*(x-Tc)/P) for j in(1,2,3,4) for g in(np.cos,np.sin)]);k=np.ones(len(x),bool)
    for _ in range(4): q=np.linalg.lstsq(H_[k],f_[k],rcond=None)[0];r=f_-H_@q;k=abs(r)<4*1.48*np.median(abs(r[k]))
    OUT["tidal_signal_ppt"][b]=[round(1e3*q[3]/q[0],1),round(1e3*float(np.sqrt(np.linalg.inv(H_[k].T@H_[k])[3,3]*r[k].var())),1)]
c2g=OUT["tidal_signal_ppt"]["g"][0];bb,rr_=OUT["tidal_signal_ppt"]["bp"],OUT["tidal_signal_ppt"]["rp"];OUT["tidal_blue_over_red"]=[round(bb[0]/rr_[0],3),round(abs(bb[0]/rr_[0])*float(np.hypot(bb[1]/bb[0],rr_[1]/rr_[0])),3)]
so=pathlib.Path(tempfile.mkdtemp())/"roche.so";subprocess.run(["gcc","-O3","-ffast-math","-shared","-fPIC","-o",str(so),str(HERE/"roche.c"),"-lm"],check=True)
L=ctypes.CDLL(str(so));_d=np.ctypeslib.ndpointer(dtype=float,flags="C");_c=ctypes.c_double;L.roche.argtypes=[_c]*5+[ctypes.c_int,_d,_d,ctypes.c_int]+[_d]*5;F48=np.arange(48)/48
def rch(q,f,i,be): F=np.zeros((48,3));V_=np.zeros(48);S=V_.copy();r=np.zeros(2);L.roche(q,f,np.radians(i),4600.,be,3,np.array([.622,.511,.777]),np.array([.70,.83,.58]),48,F48,F,V_,S,r);return np.r_[2e3*((F/F.mean(0)-1)*np.cos(4*np.pi*F48)[:,None]).mean(0),r[0]]
Q=np.array([.03,.05,.08,.12,.17,.23,.3,.4,.6,.9]);FL=np.array([.5,.6,.7,.8,.87,.94,1.]);I=np.arange(30,91,6.);BE=np.array([.05,.15,.25]);R_=np.array([[[[rch(q,f,i,be) for i in I] for f in FL] for q in Q] for be in BE]);HI=RG((BE,np.log(Q),FL,I),R_[...,0]);RA=RG((np.log(Q),FL),R_[0,:,:,0,3])
m_=np.array([rch(.17,.78,70,be) for be in(.05,.1,.15,.2,.25)]);OUT["tidal_blue_over_red_model_giant_alone"]=[round(float((m_[:,1]/m_[:,2]).min()),2),round(float((m_[:,1]/m_[:,2]).max()),2)]
# 8 -------- ultraviolet: NUV - G of real, little-reddened stars against temperature
p_=DATA/"uv_calibration.csv"
if not p_.exists():
    d=urllib.parse.urlencode(dict(REQUEST="doQuery",LANG="ADQL",FORMAT="csv",PHASE="RUN",QUERY="SELECT TOP 4000 g.source_id,g.phot_g_mean_mag,a.teff_gspspec_calib,a.logg_gspspec_calib,u.nuvmag FROM gaiadr4.gaia_source AS g JOIN gaiadr4.ap_rvs AS a ON a.source_id=g.source_id JOIN external.galex_ais AS u ON 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',u.raj2000,u.dej2000,0.0008)) WHERE g.phot_g_mean_mag>10.5 AND g.phot_g_mean_mag<12.3 AND g.b>55 AND a.teff_gspspec_calib>4300 AND a.teff_gspspec_calib<8000 AND a.mh_gspspec_calib>-0.4 AND a.mh_gspspec_calib<0.1")).encode();u_=urllib.request.urlopen("https://gea.esac.esa.int/tap-server/tap/async",data=d,timeout=120).geturl()
    while urllib.request.urlopen(u_+"/phase",timeout=60).read().decode().strip() in("QUEUED","EXECUTING","PENDING"): time.sleep(6)
    p_.write_bytes(urllib.request.urlopen(u_+"/results/result",timeout=200).read())
U=np.array([[float(r["phot_g_mean_mag"]),float(r["teff_gspspec_calib"]),float(r["logg_gspspec_calib"]),float(r["nuvmag"])] for r in csv.DictReader(open(p_)) if r["nuvmag"] not in("","null")]);U=U[U[:,3]>15.2];col=U[:,3]-U[:,0];gi=(U[:,2]<=3)&(U[:,1]>4400)&(U[:,1]<5000)
tb=[[int(a+100),round(float(np.median(col[k])),2)] for a in np.arange(5000,6700,200) for k in[(U[:,2]>3)&(U[:,1]>a)&(U[:,1]<a+200)] if k.sum()>8];c0=7.54-.086*7.2+.257;gcol={"4400-4700 K":round(float(np.median(col[gi&(U[:,1]<4700)])),2),"4700-5000 K":round(float(np.median(col[gi&(U[:,1]>4700)])),2)};res={}
for a,g in gcol.items():
    for f in(.08,.115,.15): c=-2.5*np.log10((10**(-.4*c0)-(1-f)*10**(-.4*g))/f);res[f"giant {a}, second star {f:.1%}"]=dict(second_star_NUV_minus_G=round(float(c),2),temperature=int(np.interp(c,[x[1] for x in tb][::-1],[x[0] for x in tb][::-1])))
mg=11.053-.257+5*np.log10(.658/100)-2.5*np.log10(.11);lu=10**(.4*(4.74-(mg-.07)));OUT["second_star_if_5700_K_and_11_percent"]=dict(absolute_G=round(float(mg),2),luminosity=round(float(lu),1),radius=round(float(lu**.5*(5772/5700)**2),1))
OUT["ultraviolet"]=dict(stars_used=len(U),observed_NUV_minus_G=7.54,corrected_for_dust=round(c0,2),single_giants=gcol,other_stars=tb,second_star_if_it_supplies_the_excess=res)
# 9 -------- masses
A1=K1c*P*86400/2/np.pi/1.495978707e8;plr=(.64,.72);pg=np.linspace(*plr,5);sg=np.linspace(-.2,1,49);tab=np.empty((5,49,80));cp=ci[80:]
for a,x in enumerate(pg):
    al=A1*x/np.sqrt(1-CI**2);T_=np.array([al*np.sin(OM),al*CI*np.cos(OM),al*np.cos(OM),-al*CI*np.sin(OM)]);h_=np.tensordot(h1,T_,1);g_=np.einsum("iab,ij,jab->ab",T_,G1,T_)
    for b,z in enumerate(sg): t_=np.exp(np.clip((2*z*h_-z*z*g_)/2-60,-600,300)).sum(1);tab[a,b]=np.log(t_[80:]+t_[:80][::-1]+1e-300)
LA=RG((pg,sg,cp),tab,bounds_error=False,fill_value=None);sv=None
def masses(use="kstrw",dark=False,light=None,runs=4,M=1000000,keep=False):
    Z=[]
    for sd in range(runs):
        g=np.random.default_rng(sd);q=np.exp(g.uniform(np.log(.031),np.log(.89),M));ff=g.uniform(.5,1,M);cs=g.uniform(0,np.cos(np.radians(40)),M);i=np.degrees(np.arccos(cs));be=g.uniform(.05,.25,M);lt=np.zeros(M) if dark else g.uniform(0,.4,M);plx=g.uniform(*plr,M);si=np.sqrt(1-cs**2);k1=g.normal(K1c,eK1,M)
        M2=1.0361e-7*P*k1**3*(1+q)**2/si**3;M1=q*M2;a=4.2083*(P*P*(M1+M2))**(1/3);R1=RA(np.c_[np.log(q),ff])*a;vs=2*np.pi*R1*6.957e5/(P*86400)*si;l=np.zeros(M)
        if "w" in use: l+=LA(np.c_[plx,np.clip(1-lt*(1+q),-.2,1),np.clip(cs,cp[0],cp[-1])])     # size of the wobble of the combined light
        if "r" in use: l-=.5*((R1-13.4*.65/plx*np.sqrt(1-.6*lt)*g.normal(1,.03,M))/.5)**2          # radius from Ks = 8.71 and 4600 K, shrunk for the second star's light
        if "t" in use: l-=.5*((HI(np.c_[be,np.log(q),ff,i])*(1-lt)-c2g)/4)**2
        if "s" in use: l-=.5*((vs-15)/1.5)**2                                                        # Gaia line width 16, less a few km/s of ordinary broadening
        if "k" in use: l-=.5*((q*k1-K2c)/eK2)**2
        if light: l-=.5*((lt-light[0])/light[1])**2
        k=l>l.max()-16;Z.append(np.array([M1,M2,i,lt,R1,ff,q*k1,(R1+3.3)/a-cs,l])[:,k])
    Z=np.hstack(Z);p=np.exp(Z[-1]-Z[-1].max());qn=lambda v,d=2:[round(float(x),d) for x in np.interp([.025,.5,.975],np.cumsum(p[np.argsort(v)])/p.sum(),np.sort(v))]
    if keep: global sv;j=g.choice(len(p),3000,p=p/p.sum());sv=Z[:2,j]
    return dict(giant=qn(Z[0]),companion=qn(Z[1]),tilt=qn(Z[2],1),companion_light=qn(Z[3],3),giant_radius=qn(Z[4],1),lobe_filling=qn(Z[5]),K2=qn(Z[6],1),chance_of_eclipses=round(float(p[Z[7]>0].sum()/p.sum()),2),best_2lnL=round(2*float(Z[-1].max()),1),samples=int(p.sum()**2/(p**2).sum()))
OUT["f_M"]=dict(from_spectra=round(1.0361e-7*P*K1c**3,3),from_gaia_velocities=round(1.0361e-7*P*K**3,3))
OUT["masses_95pc"]={"everything":masses(keep=True),"everything, second star's light 8-14% as in the spectra":masses(light=(.11,.03)),"if the companion were dark":masses(dark=True),"without the second star's speed":masses("strw"),"without the wobble":masses("kstr"),"without the tidal signal":masses("ksrw"),"without the spin":masses("ktrw"),"without the radius":masses("kstw"),"wobble, spin, tidal signal and radius, dark":masses("strw",dark=True)}
fr=np.array([r[1:] for r in rows],float);_,zz,_=pair(K1c,K2c,st.F,st.W,np.arange(N),nit=8)
np.savez(DATA/"plot.npz",V=V,map=fr,ids=np.array([r[0] for r in rows]),per=per,pw=pw,M1=sv[0],M2=sv[1],grid=grid,G5=G5)
(HERE/"results.json").write_text(json.dumps(OUT,indent=1,default=float)+"\n");print(json.dumps(OUT,indent=1,default=float))
