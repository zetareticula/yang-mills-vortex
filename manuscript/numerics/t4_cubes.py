import numpy as np,sys,os,json
from scipy.special import ive
from scipy.optimize import brentq
from su2 import *
L=8
def add(x,mu,k): y=list(x); y[mu]=(y[mu]+k)%L; return tuple(y)
def freeze_cube(lat,c):
    # freeze all links of the unit hypercube with corner c, at their current (equilibrium) values
    import itertools
    for e in itertools.product([0,1],repeat=4):
        x=tuple((c[i]+e[i])%L for i in range(4))
        for mu in range(4):
            if e[mu]==0: lat.frozen[(mu,)+x]=True
def kappa(m):
    if m<=1e-9: return 0.0
    return brentq(lambda k: ive(2,k)/ive(1,k)-m,1e-9,1e5)
def run(beta,r,seed,ntherm=300,nmeas=2500):
    rng=np.random.default_rng(seed); lat=Lattice(L,beta,rng)
    for i in range(ntherm): lat.sweep()
    A=(0,0,0,0); B=add(A,0,r)          # cubes [0,1]^4 and [r,r+1]x[0,1]^3
    freeze_cube(lat,A); freeze_cube(lat,B)
    for i in range(100): lat.sweep()
    start=add(A,0,1); ws=[]
    for i in range(nmeas):
        lat.sweep(); w=np.array([1.,0,0,0]).reshape(4,1); y=start
        for k in range(r-1): w=qmul(w,lat.U[(slice(None),0)+y].reshape(4,1)); y=add(y,0,1)
        ws.append(w[:,0])
    ws=np.array(ws)
    a,b_,c,d=ws.T
    R=np.stack([[a*a+b_*b_-c*c-d*d,2*(b_*c-a*d),2*(b_*d+a*c)],
                [2*(b_*c+a*d),a*a-b_*b_+c*c-d*d,2*(c*d-a*b_)],
                [2*(b_*d-a*c),2*(c*d+a*b_),a*a-b_*b_-c*c+d*d]])  # adjoint SO(3), center-blind
    R=np.moveaxis(R,2,0); nb=25; Rb=R.reshape(nb,-1,3,3).mean(1)
    ER=Rb.mean(0); sv=np.linalg.svd(ER,compute_uv=False)
    # noise floor: same statistic on independently sign-flipped block means (Haar null)
    rng=np.random.default_rng(seed+99); nulls=[]
    for t in range(200):
        sg=rng.choice([-1,1],size=(nb,1,1)); nulls.append(np.linalg.svd(((Rb-ER)*sg).mean(0),compute_uv=False).mean())
    w0=ws.mean(0)
    return dict(beta=beta,r=r,seed=seed,path=r-1,adj_sv=[round(float(x),4) for x in sv],adj_mean=float(sv.mean()),null95=float(np.quantile(nulls,0.95)),fund_norm=float(np.linalg.norm(w0)))
if __name__=="__main__":
    beta=float(sys.argv[1]); out=[]
    for r in [2,3,4,5]:
        for seed in [11,12]:
            out.append(run(beta,r,seed)); print(out[-1],flush=True)
    json.dump(out,open(f"cubes_{beta}.json","w"))
