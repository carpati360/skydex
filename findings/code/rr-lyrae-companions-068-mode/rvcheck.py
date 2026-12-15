from rvtest import *
i="2052128918706818944";d,X,s=prep(load(f"data/ep_targets/{i}.vot"));K=kep(d,X,scan(d,X,s)[1]);t,v,e=rv(i);P0=float(I[i]["p1_o"])
B=np.column_stack([np.ones_like(t)]+[f(2*np.pi*k*t/P0) for k in(1,2) for f in(np.sin,np.cos)])/e[:,None]
Q,_=np.linalg.qr(B);r=v/e;r=r-Q@(Q.T@r);o=pred(K,t);rng=np.random.default_rng(2)
def g(O):
    o=O/e;o=o-(o@Q)@Q.T;return (o@r)**2/(o*o).sum(-1)
g0=g(o[None])[0];n=sum((g(np.array([rng.permutation(o) for _ in range(5000)]))>=g0).sum() for _ in range(20))
print("dchi2",g0,"reduced chi2 without orbit",(r@r)/(len(t)-5),"permutation p",(n+1)/100001)
for h in(0,1):
    k=np.arange(len(t))%2==h;A=np.column_stack([B*e[:,None],o])[k];b=lsq(A,v[k],1/e[k]);print("half",h,"scale",b[-1])
print("linear drift only dchi2",g(t[None])[0])
