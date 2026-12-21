import numpy as np
# SU(2) as quaternions q=(a0,a1,a2,a3), U=a0+i a.sigma ; 1/2 Re tr U = a0
def qmul(p,q):
    a0,a1,a2,a3=p; b0,b1,b2,b3=q
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,
                     a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1,
                     a0*b3+a1*b2-a2*b1+a3*b0])
def qdag(p): return np.stack([p[0],-p[1],-p[2],-p[3]])
class Lattice:
    def __init__(s,L,beta,rng):
        s.L=L; s.beta=beta; s.rng=rng
        s.U=np.zeros((4,4)+(L,)*4); s.U[0,:]=1.0   # U[q, mu, x0..x3]
        s.frozen=np.zeros((4,)+(L,)*4,bool)
        idx=np.indices((L,)*4).sum(0)%2; s.par=[idx==0,idx==1]
    def sh(s,A,mu,k):  # A(x+k*mu)
        return np.roll(A,-k,axis=1+mu)
    def staple(s,mu):
        U=s.U; St=np.zeros((4,)+(s.L,)*4)
        Um=U[:,mu]
        for nu in range(4):
            if nu==mu: continue
            Un=U[:,nu]
            # U_nu(x+mu) U_mu(x+nu)^dag U_nu(x)^dag
            up=qmul(qmul(s.sh(Un,mu,1),qdag(s.sh(Um,nu,1))),qdag(Un))
            # U_nu(x+mu-nu)^dag U_mu(x-nu)^dag U_nu(x-nu)
            Unm=s.sh(Un,nu,-1)
            dn=qmul(qmul(qdag(s.sh(Unm,mu,1)),qdag(s.sh(Um,nu,-1))),Unm)
            St+=up+dn
        return St   # weight exp(beta/2 Re tr(U_mu(x) St))
    def sample_x0(s,bk):
        # density ∝ exp(bk x0) sqrt(1-x0^2) on [-1,1]  (Kennedy-Pendleton style rejection, vectorized)
        out=np.empty_like(bk); todo=np.ones(bk.shape,bool)
        while todo.any():
            b=bk[todo]; n=b.size
            r1,r2,r3,r4=s.rng.random((4,n))
            lam2=-(np.log(1-r1)+np.cos(2*np.pi*r2)**2*np.log(1-r3))/(2*b)
            acc=r4**2<=1-lam2
            x0=1-2*lam2
            ok=acc&(x0>=-1)
            vals=out[todo]; vals[ok]=x0[ok]; out[todo]=vals
            t=np.where(todo)[0] if False else None
            sub=todo.copy(); sub[todo]=~ok; todo=sub
        return out
    def heatbath_mu_par(s,mu,p):
        St=s.staple(mu)
        k=np.sqrt((St**2).sum(0))
        mask=s.par[p]&~s.frozen[mu]
        kk=k[mask]; V=St[:,mask]/kk     # V in SU(2)
        x0=s.sample_x0(s.beta*kk)
        n=x0.size; r=np.sqrt(np.maximum(1-x0**2,0))
        u=s.rng.normal(size=(3,n)); u/=np.linalg.norm(u,axis=0)
        X=np.vstack([x0,r*u])
        new=qmul(X,qdag(V))           # U = X V^dag  => 1/2 Re tr(U V) = x0
        s.U[:,mu][:,mask]=new
    def sweep(s):
        for mu in range(4):
            for p in (0,1): s.heatbath_mu_par(mu,p)
    def plaq(s):
        tot=0;c=0
        for mu in range(4):
            for nu in range(mu+1,4):
                P=qmul(qmul(s.U[:,mu],s.sh(s.U[:,nu],mu,1)),qmul(qdag(s.sh(s.U[:,mu],nu,1)),qdag(s.U[:,nu])))
                tot+=P[0].mean();c+=1
        return tot/c

def _or_mu_par(s,mu,p):
    St=s.staple(mu); k=np.sqrt((St**2).sum(0))
    mask=s.par[p]&~s.frozen[mu]
    V=St[:,mask]/k[mask]; U=s.U[:,mu][:,mask]
    s.U[:,mu][:,mask]=qmul(qmul(qdag(V),qdag(U)),qdag(V))   # preserves 1/2 Re tr(U V)
def _or_sweep(s):
    for mu in range(4):
        for p in (0,1): _or_mu_par(s,mu,p)
Lattice.or_sweep=_or_sweep
def _renorm(s):
    n=np.sqrt((s.U**2).sum(0)); s.U/=n
Lattice.renorm=_renorm
