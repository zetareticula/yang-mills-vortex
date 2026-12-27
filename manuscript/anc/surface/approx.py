# Approximate equivariance, exact Z2 test on an open 3x3-plaquette sheet: links are spins. S = -sum_p K_p s_p - sum_l eps_l w_l
# Theorem: |<w(C)>| <= exp(kappa|C| - min_r (lambda A(C+r) + theta |r|)). Also GKS lower bound prod tanh(eps).
import numpy as np, itertools
from mpmath import mp, mpf, exp as mexp, log as mlog
from math import exp,log,tanh
mp.dps=60
R=2;T=3; LK=[(x,y,'h') for x in range(R) for y in range(T+1)]+[(x,y,'v') for x in range(R+1) for y in range(T)]; n=len(LK); ix={l:i for i,l in enumerate(LK)}
P=[(ix[(x,y,'h')],ix[(x,y+1,'h')],ix[(x,y,'v')],ix[(x+1,y,'v')]) for x in range(R) for y in range(T)]
print("links",n); sp=1-2*((np.arange(1<<n)[None,:]>>np.arange(n)[:,None])&1).astype(np.int8)
pl=np.array([sp[list(p)].prod(0) for p in P]); W=pl.prod(0); C=[i for i in range(n) if sum(i in p for p in P)==1]
# minimal cost over r: enumerate which plaquettes are filled (subset F), r = C + dF
sub=[]
for F in range(1<<len(P)):
    c=np.zeros(n,int)
    for a in range(len(P)):
        if F>>a&1:
            for i in P[a]: c[i]^=1
    r=c.copy(); r[C]^=1; sub.append((bin(F).count('1'),int(r.sum())))
rng=np.random.default_rng(1); g=[];low=[]
for t in range(40):
    b=10**rng.uniform(-5,-1.8); ep=10**rng.uniform(-6,-1.8); sg=(t%2==0)
    K=b*(np.ones(len(P)) if sg else rng.uniform(-1,1,len(P))); E=ep*(np.ones(n) if sg else rng.uniform(-1,1,n))
    H=K@pl+E@sp; 
    # high precision sum by grouping: use exact products
    ek=[(mexp(mpf(float(k))),mexp(-mpf(float(k)))) for k in K]; ee=[(mexp(mpf(float(k))),mexp(-mpf(float(k)))) for k in E]
    from collections import Counter
    if sg:
        key=Counter(zip(((pl>0).sum(0)).tolist(),((sp>0).sum(0)).tolist(),W.tolist())); Z=N=mpf(0)
        for (a,c,w),m in key.items():
            q=m*mexp(mpf(float(b))*(2*a-len(P))+mpf(float(ep))*(2*c-n)); Z+=q; N+=w*q
        val=float(mlog(abs(N/Z))); low.append(val-len(C)*log(tanh(ep)))
    else: continue
    best=1e9
    for k in np.linspace(.02,1,30):
        for lam in np.linspace(0,14,57):
            for th in np.linspace(0,14,57):
                d=2*b*exp(4*k+lam)+ep*exp(k+th)
                if d<2 and k>=d*(1+exp(d)): best=min(best,k*len(C)-min(lam*A+th*r for A,r in sub))
    g.append(val-min(best,0))
print("cases",len(g),"max log<W>-log bound",max(g),"min of log<W>-GKS lower bound",min(low))
