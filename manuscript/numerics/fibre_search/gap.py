import numpy as np, sys
from fibre import *
from scipy.optimize import minimize
from scipy.linalg import null_space
N=int(sys.argv[1]); rng=np.random.default_rng(int(sys.argv[2]))
B=su_basis(N); nG=len(B)
def hess_and_D(F,u):
    m=len(F.S)*nG; h=1e-4
    def Eu(x): return F.energy_u(F.unpack(x,u))
    def Pix(x): 
        M=F.Pi(F.A(F.unpack(x,u)))@np.linalg.inv(F.Pi(F.A(u)))
        K=(M-M.conj().T)/2; return np.array([-np.trace(K@b).real for b in B])
    H=np.zeros((m,m)); e=np.eye(m)
    for i in range(m):
        for j in range(i,m):
            v=(Eu(h*(e[i]+e[j]))-Eu(h*(e[i]-e[j]))-Eu(h*(e[j]-e[i]))+Eu(-h*(e[i]+e[j])))/(4*h*h)
            H[i,j]=H[j,i]=v
    D=np.array([(Pix(h*e[i])-Pix(-h*e[i]))/(2*h) for i in range(m)]).T
    return H,D
for eps in (0.0,0.02,0.05,0.08,0.12,0.2):
  for t in range(2):
    F=Fibre(N,eps,rng)
    best=None
    for s in range(3):
        u0=[haar(N,rng) if eps>0.15 else expm(0.1*sum(rng.normal()*b for b in B)) for _ in F.S]
        x=minimize(lambda x:F.energy_u(F.unpack(x,u0)),np.zeros(len(F.S)*nG),method='BFGS').x
        u=F.unpack(x,u0);Ev=F.energy_u(u)
        if best is None or Ev<best[0]: best=(Ev,u)
    u=best[1]; H,D=hess_and_D(F,u); K=null_space(D)
    lam=np.linalg.eigvalsh(K.T@H@K).min()
    good=-F.good_u(u)+1/(4*N)
    print(f'eps={eps:.2f} N*lam_min={N*lam:.3f} (flat value 4) dist/delta_N={good/(1/(4*N)):.2f}',flush=True)
