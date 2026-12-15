"""Protocol check (c): full Keplerian fit, linear in Thiele-Innes + null terms, nonlinear in (P,e,phase)."""
from fit import *
from scipy.optimize import least_squares
def col(d,p,e,m0):
    M=2*np.pi*d["t"]/p+m0;E=M+e*np.sin(M)
    for _ in range(40): E-=(E-e*np.sin(E)-M)/(1-e*np.cos(E))
    X,Y=np.cos(E)-e,np.sqrt(1-e*e)*np.sin(E);s,c=np.sin(d["th"]),np.cos(d["th"])
    return np.column_stack([X*s,X*c,Y*s,Y*c])
def kep(d,X,p0):
    # the jitter is re-fitted with the orbit in the model; two passes
    s=jit(np.column_stack([X,col(d,p0,0,0)]),d["w"],d["e"])
    for k in range(2):
        W=1/np.hypot(d["e"],s)
        def res(q):
            A=np.column_stack([X,col(d,np.exp(q[0]),np.clip(q[1],0,.95),q[2])]);return (d["w"]-A@lsq(A,d["w"],W))*W
        best=None
        for pf in((.9,1,1.1) if p0<1500 else (.7,.85,1,1.3)):
            for e0 in(.05,.3,.6,.8):
                for m in np.arange(0,2*np.pi,np.pi/3):
                    q=least_squares(res,[np.log(p0*pf),e0,m],bounds=([np.log(50),0,-10],[np.log(15000),.95,17]),max_nfev=40)
                    if best is None or q.cost<best.cost: best=q
        q=best.x;A=np.column_stack([X,col(d,np.exp(q[0]),q[1],q[2])]);s=jit(A,d["w"],d["e"])
    b=lsq(A,d["w"],W);c=np.linalg.pinv(best.jac.T@best.jac)
    return dict(P=np.exp(q[0]),eP=np.exp(q[0])*c[0,0]**.5,e=q[1],ee=c[1,1]**.5,a0=a0(b[-4:]),plx=b[4],jit=s,chi2=2*best.cost,n=len(d["t"]),b=b,q=q)
