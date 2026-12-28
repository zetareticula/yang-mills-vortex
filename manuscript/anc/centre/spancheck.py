"""Exact tests (not proofs) of the charged spanning theorem and of (C1). Z_2 links on a path of S sites in K slabs,
uniform reference, random slab-neutral polymers."""
import numpy as np, itertools, math
rng=np.random.default_rng(5); S,K=5,2; n=S*K
W=np.array(list(itertools.product([1,-1],repeat=n)),dtype=float); id=lambda x,j:j*S+x
def solve(d): # largest kappa condition: kappa>=d(1+e^d)
    return d*(1+math.exp(d))
bad=worst=c1=0; cases=0
for trial in range(300):
    pol=[]
    for _ in range(rng.integers(3,9)):
        sup=[];sp=0
        for j in range(K):
            if rng.random()<.6:
                a,b=sorted(rng.choice(S,2,replace=False)); sup+=[id(a,j),id(b,j)]; sp+=b-a
        if sup: pol.append((sup,sp,rng.normal()*10**rng.uniform(-3,-.8)))
    V=sum((c*W[:,s].prod(1) for s,_,c in pol),np.zeros(len(W))); w=np.exp(-V)
    x,y=0,S-1; F=[W[:,id(x,j)]*W[:,id(y,j)] for j in range(K)]; R=S-1
    G=abs((w*np.prod(F,0)).sum()/w.sum())
    best=1.0
    for lam in np.linspace(0,6,40):
        for kap in np.linspace(.01,1.2,40):
            d=max([sum(abs(c)*math.exp(kap*len(s)+lam*sp) for s,sp,c in pol if l in s) for l in range(n)])
            if d<5 and kap>=solve(d): best=min(best,math.exp(2*kap*K-lam*R*K))
    if G>best*(1+1e-12): bad+=1
    if best<1: cases+=1; worst=max(worst,G/best)
    d0=max([sum(abs(c) for s,sp,c in pol if l in s) for l in range(n)])
    J=rng.normal(size=K)*3; src=np.exp(sum(J[j]*F[j] for j in range(K)))
    c1=max(c1,abs(math.log((w*src).sum()/w.sum())-math.log(src.mean()))/(4*d0*K))
print('cases with bound<1:',cases,'violations:',bad,'worst ratio',worst,'| C1: worst |log diff|/(4 delta K) =',c1)
