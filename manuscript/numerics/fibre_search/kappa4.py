import numpy as np
from scipy.optimize import minimize
exec(open('mc2.py').read().split('rng=np.random.default_rng(1)')[0])
for N in (2,3):
    Bs=basis(N); nb=len(Bs)
    P=np.eye(n)-np.ones((n,n))/n
    def toX(c):
        C=c.reshape(n,nb); C=P@C; nrm=np.sqrt((C**2).sum()); C=C/nrm
        return [sum(C[r,k]*Bs[k] for k in range(nb)) for r in range(n)]
    f=lambda c: -abs(E4(toX(c),N,M1,e1,a1,[list(range(n))],t=0.01))
    best=0; rng=np.random.default_rng(0)
    for s in range(6):
        r=minimize(f,rng.normal(size=n*nb),method='Powell',options={'maxiter':4000,'xtol':1e-4,'ftol':1e-6})
        best=max(best,-r.fun)
    print('N',N,'kappa4 (unit sphere sup, numerical lower estimate)',round(best,4))
