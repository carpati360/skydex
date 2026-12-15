"""Recompute every headline number from the tables next to this file. Needs numpy and scipy only, no downloads."""
import csv,os
import numpy as np
from scipy.stats import chi2,mannwhitneyu,hypergeom
H=os.path.dirname(os.path.abspath(__file__));rd=lambda f:list(csv.DictReader(open(os.path.join(H,f))))
C,K,J,V=rd("catalog.csv"),rd("controls.csv"),rd("injections.csv"),rd("velocities.csv")
fl=lambda k,g:np.array([float(r["orbit_f"]) for r in K if r["group"]==g])
D=fl(K,"D");thr=np.percentile(D,99.8);print("threshold F = %.1f from %d distant RR Lyrae"%(thr,len(D)))
print("ordinary stars above threshold: %d of %d"%((fl(K,"S")>thr).sum(),len(fl(K,"S"))))
b=[(float(r["orbit_f"]),float(r["orbit_period_d"])/float(r["dr4_period_d"])) for r in K if r["group"]=="B"]
print("known binaries: above threshold %d of %d, period within 10%%: %d"%(sum(x>thr for x,_ in b),len(b),sum(abs(q-1)<=.1 for _,q in b)))
T=[r for r in C if r["orbit_f"]];print("targets %d, fitted %d, on the RR Lyrae line %d"%(len(C),len(T),sum(r["on_rrl_line"]=="1" for r in T)))
up=[r for r in T if float(r["orbit_f"])>thr]
for r in up: print("  F %.1f %s P %.0f d wobble %.2f mas fov %s scan %s rrl-line %s"%(float(r["orbit_f"]),r["gaia_dr4_id"],float(r["orbit_period_d"]),float(r["wobble_mas"]),r["pass_fov"],r["pass_scan"],r["on_rrl_line"]))
det=[r for r in up if r["pass_fov"]==r["pass_scan"]==r["on_rrl_line"]=="1"]
j=[int(r["found"]) for r in J if float(r["m2_msun"])>=.4 and r["period_bin_d"] in("500-1000","1000-2000","2000-4000")];c=np.mean(j);N=sum(r["on_rrl_line"]=="1" for r in T)
print("completeness (M2>=0.4 Msun, 500-4000 d) %.3f from %d injections"%(c,len(j)))
for n in(len(det),4): print("  %d stars: rate %.2f%%, 95%% upper limit %.2f%%"%(n,100*n/N/c,100*chi2.ppf(.95,2*(n+1))/2/N/c))
M=[r for r in C if r["mode068"]!=""];k=[r for r in M if r["mode068"]=="1"];ids={r["gaia_dr4_id"] for r in det}
print("first-overtone stars with TESS %d, with 0.68 signal %d, companion stars among them %d"%(len(M),len(k),sum(r["gaia_dr4_id"] in ids for r in k)))
print("  control bands:",{x:sum(int(r[x]) for r in M) for x in("band0575","band0625","band0725","band0775")})
print("  chance that both have it %.4f; using the published 15%% rate %.3f"%(hypergeom.sf(1,len(M),len(k),2),.15**2))
a=[float(r["orbit_f"]) for r in k if r["gaia_dr4_id"] not in ids];b=[float(r["orbit_f"]) for r in M if r["mode068"]=="0"]
print("  other 0.68 stars: %d, highest F %.1f; Mann-Whitney p = %.3f"%(len(a),max(a),mannwhitneyu(a,b,alternative="greater").pvalue))
for i in sorted({r["gaia_dr4_id"] for r in V}):
    v=np.array([[float(r[x]) for x in("rv_minus_mean_and_pulsation_kms","err_kms","predicted_from_positions_kms","fitted_scale")] for r in V if r["gaia_dr4_id"]==i]);print("velocities",i,"visits",len(v),"scale %.2f"%v[0,3],"median err %.1f"%np.median(v[:,1]),"chi2 with orbit %.1f"%(((v[:,0]-v[0,3]*v[:,2])/v[:,1])**2).sum())
