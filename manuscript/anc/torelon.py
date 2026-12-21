"""Torelon (unit electric flux) energy on T x L^3, SU(2) Wilson action.
Delta(a,L) = min_{e!=0}(E_e-E_0) = torelon mass, from zero-momentum correlators of
APE-smeared Polyakov loops along x3, correlated in Euclidean time x0."""
import sys, json, time, numpy as np
from su2 import Lattice, qmul, qdag
class ALat(Lattice):
    def __init__(s,shape,beta,rng):
        s.L=None; s.shape=shape; s.beta=beta; s.rng=rng
        s.U=np.zeros((4,4)+shape); s.U[0,:]=1.0
        s.frozen=np.zeros((4,)+shape,bool)
        idx=np.indices(shape).sum(0)%2; s.par=[idx==0,idx==1]
    def staple(s,mu):
        U=s.U; St=np.zeros((4,)+s.shape); Um=U[:,mu]
        for nu in range(4):
            if nu==mu: continue
            Un=U[:,nu]
            up=qmul(qmul(s.sh(Un,mu,1),qdag(s.sh(Um,nu,1))),qdag(Un))
            Unm=s.sh(Un,nu,-1)
            dn=qmul(qmul(qdag(s.sh(Unm,mu,1)),qdag(s.sh(Um,nu,-1))),Unm)
            St+=up+dn
        return St
def ape(U,sh,alpha=0.5,n=10):
    V=U.copy()
    for _ in range(n):
        W=V.copy()
        for mu in (1,2,3):
            st=np.zeros_like(V[:,mu])
            for nu in (1,2,3):
                if nu==mu: continue
                Un=V[:,nu]; Um=V[:,mu]
                st+=qmul(qmul(Un,sh(Um,nu,1)),qdag(sh(Un,mu,1)))
                Unm=sh(Un,nu,-1)
                st+=qmul(qmul(qdag(Unm),sh(Um,nu,-1)),sh(Unm,mu,1))
            X=(1-alpha)*V[:,mu]+alpha/4*st
            W[:,mu]=X/np.sqrt((X**2).sum(0))
        V=W
    return V
def polyakov3(V,sh):
    n=V.shape[-1]; P=V[:,3].copy(); cur=V[:,3]
    for k in range(1,n):
        cur=sh(V[:,3],3,k); P=qmul(P,cur)
    return P[0][...,0]          # 1/2 Tr, shape (T,L,L) indexed by (x0,x1,x2) at x3=0
def run(beta,L,T,ntherm,nmeas,seed,smear):
    rng=np.random.default_rng(seed); lat=ALat((T,L,L,L),beta,rng)
    for _ in range(ntherm):
        lat.sweep(); lat.or_sweep(); lat.or_sweep(); lat.renorm()
    corrs=[];plaqs=[]
    for m in range(nmeas):
        lat.sweep(); lat.or_sweep(); lat.or_sweep(); lat.renorm()
        V=ape(lat.U,lat.sh,0.5,smear)
        P=polyakov3(V,lat.sh).sum(axis=(1,2))       # zero momentum, shape (T,)
        c=np.array([np.mean(P*np.roll(P,-t)) for t in range(T//2+1)])
        corrs.append(c); plaqs.append(lat.plaq())
    return np.array(corrs),np.array(plaqs)
if __name__=="__main__":
    beta=float(sys.argv[1]);L=int(sys.argv[2]);T=int(sys.argv[3]);ntherm=int(sys.argv[4]);nmeas=int(sys.argv[5]);smear=int(sys.argv[6]) if len(sys.argv)>6 else 10; seed=int(sys.argv[7]) if len(sys.argv)>7 else None
    t0=time.time(); C,pl=run(beta,L,T,ntherm,nmeas,seed if seed is not None else 1234+int(100*beta),smear)
    json.dump(dict(beta=beta,L=L,T=T,ntherm=ntherm,nmeas=nmeas,smear=smear,C=C.tolist(),plaq=pl.tolist(),secs=time.time()-t0),open(f"tor_{beta}_{L}_{T}"+(f"_s{seed}" if seed is not None else "")+".json","w"))
    print("done",beta,L,T,"secs",round(time.time()-t0,1),"plaq",pl.mean())
