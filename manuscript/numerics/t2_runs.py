import numpy as np,sys,json
from scipy.special import ive
from scipy.optimize import brentq
from su2 import *
import os
L=int(os.environ.get("LL","8")); O=(0,0,0,0)
def site_add(x,mu,k): y=list(x); y[mu]=(y[mu]+k)%L; return tuple(y)
def freeze_site(lat,x,except_links=()):
    for mu in range(4):
        for (m,y) in [(mu,x),(mu,site_add(x,mu,-1))]:
            if (m,y) in except_links: continue
            lat.frozen[(m,)+y]=True; lat.U[(slice(None),m)+y]=np.array([1.,0,0,0])
def binerr(a,nb=20):
    a=np.asarray(a); b=a[:len(a)//nb*nb].reshape(nb,-1).mean(1); return b.mean(), b.std()/np.sqrt(nb)
X=np.array([0,0,0,1.0])
def forces(lat,beta,mu,x):
    St=lat.staple(mu)[(slice(None),)+x]; Ul=lat.U[(slice(None),mu)+x]
    W=qmul(Ul.reshape(4,1),St.reshape(4,1)).ravel()          # U_l * staple sum
    Hs=-beta*qmul(X.reshape(4,1),W.reshape(4,1)).ravel()[0]  # -beta * 1/2 ReTr(X W)
    Hss=beta*W[0]                                            # X^2=-1
    return Hs,Hss
def run_sumrule(beta,pinned,ntherm=200,nmeas=2500,seed=0):
    rng=np.random.default_rng(seed); lat=Lattice(L,beta,rng)
    lat.frozen[(0,)+O]=True; lat.U[(slice(None),0)+O]=np.array([1.,0,0,0])
    if pinned:
        freeze_site(lat,O,except_links=[(0,O)]); q=site_add(O,0,1); freeze_site(lat,q,except_links=[(0,O)])
    for i in range(ntherm): lat.sweep()
    hs=[];hss=[]
    for i in range(nmeas):
        lat.sweep(); a,b=forces(lat,beta,0,O); hs.append(a); hss.append(b)
    hs=np.array(hs);hss=np.array(hss)
    Ehss=binerr(hss); var=hs.var()
    # jackknife-ish error on A'' via bins
    nb=20; n=len(hs)//nb; Ab=[hss[k*n:(k+1)*n].mean()-hs[k*n:(k+1)*n].var() for k in range(nb)]
    return dict(beta=beta,pinned=pinned,EHss=Ehss[0],VarHs=var,Ehs=hs.mean(),App=np.mean(Ab),App_err=np.std(Ab)/np.sqrt(nb))
def kappa_from(m):  # E[a0]=I2(k)/I1(k)
    if m<=1e-6: return 0.0
    if m>=1-1e-9: return float("inf")
    return brentq(lambda k: ive(2,k)/ive(1,k)-m,1e-8,1e5)
def run_stiff(beta,r,ntherm=200,nmeas=2500,seed=0):
    rng=np.random.default_rng(seed); lat=Lattice(L,beta,rng)
    q=site_add(O,0,r); first=(0,O); last=(0,site_add(q,0,-1))
    freeze_site(lat,O,except_links=[first]); freeze_site(lat,q,except_links=[last])
    for i in range(ntherm): lat.sweep()
    a0=[]
    for i in range(nmeas):
        lat.sweep(); w=np.array([1.,0,0,0]).reshape(4,1)
        y=O
        for k in range(r): w=qmul(w,lat.U[(slice(None),0)+y].reshape(4,1)); y=site_add(y,0,1)
        a0.append(w[0,0])
    m,e=binerr(a0)
    return dict(beta=beta,r=r,Ea0=m,err=e,kappa=kappa_from(m),k_lo=kappa_from(max(m-e,1e-9)),k_hi=kappa_from(m+e))
if __name__=="__main__":
    job=sys.argv[1]; out=[]
    if job=="sum":
        for beta in [2.0,2.3,2.5]:
            for pinned in [False,True]:
                out.append(run_sumrule(beta,pinned)); print(out[-1],flush=True)
    else:
        beta=float(sys.argv[2])
        for r in [1,2,3,4]:
            out.append(run_stiff(beta,r)); print(out[-1],flush=True)
    json.dump(out,open(f"res_{job}_{sys.argv[2] if len(sys.argv)>2 else ''}.json","w"))
