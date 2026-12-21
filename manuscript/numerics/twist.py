import numpy as np,sys,json,time
from su2 import *
class TwistLattice(Lattice):
    """SU(2) Wilson with plaquettes of the 't Hooft sheet P* (plane (0,1), x0=x1=0, all x2,x3) at coupling beta*(1-2*lam)."""
    def __init__(s,L,beta,rng,lam):
        super().__init__(L,beta,rng); s.lam=lam
        s.W=np.ones((4,4)+(L,)*4)
        s.W[0,1,0,0,:,:]=1-2*lam; s.W[1,0,0,0,:,:]=1-2*lam
    def staple(s,mu):
        U=s.U; St=np.zeros((4,)+(s.L,)*4); Um=U[:,mu]
        for nu in range(4):
            if nu==mu: continue
            Un=U[:,nu]; w=s.W[mu,nu]
            up=qmul(qmul(s.sh(Un,mu,1),qdag(s.sh(Um,nu,1))),qdag(Un))
            Unm=s.sh(Un,nu,-1)
            dn=qmul(qmul(qdag(s.sh(Unm,mu,1)),qdag(s.sh(Um,nu,-1))),Unm)
            St+=w*up+np.roll(w,1,axis=nu)*dn
        return St
    def Dobs(s):
        # dS/dlam = 2 beta sum_{P*} 1/2 tr U_p, plaquettes in plane (0,1) based at x0=x1=0
        U=s.U; P=qmul(qmul(U[:,0],s.sh(U[:,1],0,1)),qmul(qdag(s.sh(U[:,0],1,1)),qdag(U[:,1])))
        return 2*s.beta*P[0][0,0,:,:].sum()
def run(beta,L,lams,seed,ntherm,nmeas):
    out=[]
    for lam in lams:
        rng=np.random.default_rng(seed+int(1e4*lam)); lat=TwistLattice(L,beta,rng,lam)
        for i in range(ntherm): lat.sweep(); [lat.or_sweep() for _ in range(2)]; lat.renorm()
        D=[]
        for i in range(nmeas): lat.sweep(); [lat.or_sweep() for _ in range(2)]; lat.renorm(); D.append(lat.Dobs())
        D=np.array(D); nb=20; b=D[:len(D)//nb*nb].reshape(nb,-1).mean(1)
        out.append(dict(lam=float(lam),D=float(b.mean()),err=float(b.std()/np.sqrt(nb))))
        print(dict(beta=beta,L=L,**out[-1]),flush=True)
    return out
if __name__=="__main__":
    beta=float(sys.argv[1]); L=int(sys.argv[2]); part=int(sys.argv[3]); nparts=int(sys.argv[4])
    ntherm=int(sys.argv[5]); nmeas=int(sys.argv[6])
    x,w=np.polynomial.legendre.leggauss(10); lams=(x+1)/2
    mine=[l for i,l in enumerate(lams) if i%nparts==part]
    res=run(beta,L,mine,1000,ntherm,nmeas)
    json.dump(res,open(f"tw_{beta}_{L}_{part}.json","w"))
