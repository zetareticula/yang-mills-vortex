import numpy as np, sys
from fibre import *
def solve(F,V,u0,maxiter=400):
    n=len(F.S)*F.nG
    f=lambda x: F.energy_u(F.unpack(x,u0))
    c=lambda x: F.cons_u(F.unpack(x,u0),V)
    g=lambda x: F.good_u(F.unpack(x,u0))
    r=minimize(f,np.zeros(n),method='SLSQP',constraints=[{'type':'eq','fun':c},{'type':'ineq','fun':g},{'type':'ineq','fun':lambda x: np.trace(F.Pi(F.A(F.unpack(x,u0)))@V.conj().T).real-F.N/2}],options={'maxiter':maxiter,'ftol':1e-12})
    u=F.unpack(r.x,u0)
    return u,F.energy_u(u),np.abs(c(r.x)).max(),g(r.x),r.success
N=int(sys.argv[1]); eps=float(sys.argv[2]); sig=float(sys.argv[3]); seed=int(sys.argv[4]); ntr=int(sys.argv[5])
rng=np.random.default_rng(seed)
F=Fibre(N,(None if eps<0 else eps),rng)
V=np.eye(N,dtype=complex) if eps==0 else None
if V is None:
    # reference fibre: through the best of a few unconstrained minimizations
    best=None
    for t in range(6):
        u0=[haar(N,rng) for _ in F.S]
        x=minimize(lambda x:F.energy_u(F.unpack(x,u0)),np.zeros(len(F.S)*F.nG),method='BFGS').x
        u=F.unpack(x,u0);E=F.energy_u(u)
        if best is None or E<best[0]: best=(E,u)
    V=F.Pi(F.A(best[1])); print("unconstrained min E",best[0],"good",F.good_u(best[1]))
res=[]
for t in range(ntr):
    u0=[expm(0.25*sum(rng.normal()*b for b in F.B)) for _ in F.S]
    for i in rng.choice(19,size=int(sig),replace=False): u0[i]=haar(N,rng)
    if eps!=0: u0=[best[1][i]@u0[i] for i in range(len(F.S))]
    u,E,cr,gd,ok=solve(F,V,u0)
    z=np.trace(F.Pi(F.A(u))@V.conj().T).real/N; dev=max(np.linalg.norm(F.P[i]@u[i]@F.Q[i]-F.Pi(F.A(u))) for i in range(19)); res.append((E,cr,gd,ok)); print(f"{t:3d} E={E:.5f} cons={cr:.1e} good={gd:+.3f} trPiV/N={z:+.3f} maxdev={dev:.3f} ok={ok}",flush=True)
