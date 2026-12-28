"""Exact test (not a proof) of |log Z_g(J)-log Z_0(J)| <= |supp F| K eps/(1-alpha), correlated reference, real J.
Z_2 spins, S sites, K slabs; reference = in-slab couplings, V = random slab-neutral polymers."""
import numpy as np, itertools, math
rng=np.random.default_rng(3); S,K=5,2; n=S*K; id=lambda x,j:j*S+x
W=np.array(list(itertools.product([1,-1],repeat=n)),dtype=float); worst=0; used=0; big=0
for tr in range(4000):
    ref=[([id(x,j),id(x+1,j)],rng.normal()*10**rng.uniform(-2,0)) for j in range(K) for x in range(S-1)]
    V=[]
    for _ in range(rng.integers(1,7)):
        s=[]
        for j in range(K):
            if rng.random()<.7: s+=[id(int(a),j) for a in rng.choice(S,2,replace=False)]
        if s: V.append((s,rng.normal()*10**rng.uniform(-3,-.5)))
    alpha=max(sum((len(s)-1)*abs(c) for s,c in ref+V if l in s) for l in range(n))
    if alpha>=1 or not V: continue
    used+=1; eps=max(sum(2*abs(c) for s,c in V if l in s) for l in range(n))
    H=lambda L:sum(c*W[:,s].prod(1) for s,c in L)
    w0=np.exp(-H(ref)); wg=w0*np.exp(-H(V)); F=[W[:,id(0,j)]*W[:,id(S-1,j)] for j in range(K)]
    J=rng.normal(size=K)*10**rng.uniform(-1,1); src=np.exp(sum(a*f for a,f in zip(J,F)))
    D=abs(math.log((wg*src).sum()/wg.sum())-math.log((w0*src).sum()/w0.sum()))
    r=D/(2*K*eps/(1-alpha)); worst=max(worst,r)
print('cases with alpha<1:',used,'worst ratio',worst)
