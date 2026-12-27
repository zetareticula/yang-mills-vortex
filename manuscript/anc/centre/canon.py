# Exact check (80 digits) of the canonical area theorem. Plaquette spins on an open 3x4 region; action = random loop terms c_j * prod_{p in S_j} s_p.
import numpy as np, itertools
from mpmath import mp, mpf, exp as mexp, log as mlog
from math import exp
mp.dps=80
rng=np.random.default_rng(5); R,T=3,4; P=list(itertools.product(range(R),range(T))); n=R*T; idx=np.arange(1<<n); sp=np.array([1-2*((idx>>i)&1) for i in range(n)])
def links(S):
    c={}
    for x,y in S:
        for l in ((x,y,'h'),(x,y+1,'h'),(x,y,'v'),(x+1,y,'v')): c[l]=c.get(l,0)^1
    return tuple(sorted(l for l in c if c[l]))
C=len(links(P)); W0=np.prod(sp,0); gaps=[]; nv=0
for trial in range(120):
    b=10**rng.uniform(-6,-1.7); terms={}
    for p in P: terms[(p,)]=b*rng.uniform(-1,1)
    for x in range(R):
        for y in range(T):
            for S in ([(x,y),(x+1,y)],[(x,y),(x,y+1)],[(x,y),(x+1,y),(x,y+1),(x+1,y+1)]):
                if all(q in P for q in S) and rng.random()<.6: terms[tuple(S)]=(3*b)**len(S)*rng.uniform(-1,1)
    if trial%4==0: terms={k:abs(v) for k,v in terms.items()}
    ks=[(np.prod(sp[[P.index(p) for p in S]],0),mpf(float(c))) for S,c in terms.items()]
    num=mpf(0);Z=mpf(0)
    E=[(mexp(c),mexp(-c),s) for s,c in ks]
    for i in range(1<<n):
        w=mpf(1)
        for ep,em,s in E: w*=ep if s[i]>0 else em
        Z+=w; num+=w*int(W0[i])
    lw=float(mlog(abs(num/Z))); best=0
    J=[(links(S),len(S),abs(c)) for S,c in terms.items()]
    for k in np.linspace(.02,1.2,40):
        for lam in np.linspace(.1,16,120):
            D={}
            for j,a,c in J:
                for l in j: D[l]=D.get(l,0)+c*exp(k*len(j)+lam*a)
            dl=max(D.values())
            if dl<3 and k>=dl*(1+exp(dl)): best=min(best,k*C-lam*n)
    nv+=best<0; gaps.append(lw-best)
print("cases",len(gaps),"bound below 1 in",nv,"max log|W| - log bound",max(gaps),"min",min(gaps))
