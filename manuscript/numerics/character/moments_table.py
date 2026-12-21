# Derived quantities from the Monte Carlo moments printed by second_moments.py (values copied from its output, batch standard errors <= 1e-3).
import numpy as np
D={(19,2):dict(rho=.21614,t1=.16080,t2=.16078,u2=.16080,s1=1.10637,s2=-.89363),(19,3):dict(rho=.17959,t1=.23093,t2=.13687,u2=.30997,s1=.67627,s2=-.40127),
   (19,4):dict(rho=.18031,t1=.43177,t2=.16085,u2=.57555,s1=.58482,s2=-.11385),(7,2):dict(rho=.35732,t1=.45071,t2=.45098,u2=.45071,s1=1.29250,s2=-.70750),
   (7,3):dict(rho=.31254,t1=.75378,t2=.48918,u2=.86550,s1=1.39900,s2=-.47621),(7,4):dict(rho=.30787,t1=1.32204,t2=.55584,u2=1.58790,s1=1.68561,s2=-.21145)}
for (n,N),d in D.items():
    A=np.array([[N*N,N],[N,N*N]],float); a,c=np.linalg.solve(A,[d['t1'],d['t2']]); a0,c0=np.linalg.solve(A,[d['s1'],d['s2']]); g=d['u2']/(N*N-1)
    print(n,N,'rho %.4f rho2 %.4f | gamma %.4f (%.2f rho2) alpha %.4f | a+c %.4f a-c %.4f | same-path asym %.4f'%(d['rho'],d['rho']**2,g,g/d['rho']**2,-g/N,a+c,a-c,a0-c0))
