"""Exact test (not a proof): |E prod F_j| <= P_p(x_j <-> y_j in every slab) <= exp(kappa*2K - lambda*R*K).
Z_2 spins on a path of S sites in K slabs. In-slab nearest-neighbour couplings of order one (a correlated reference)
plus random polymers that join slabs; every term is neutral in every slab."""
import numpy as np, itertools, math
rng=np.random.default_rng(8); S,K=4,2; n=S*K; id=lambda x,j:j*S+x
W=np.array(list(itertools.product([1,-1],repeat=n)),dtype=float)
def conn(tr,x,y):
    c={x}; ch=True
    while ch:
        ch=False
        for t in tr:
            if c&t and not t<=c: c|=t; ch=True
    return y in c
v1=v2=0; w1=0; ntest=0
for trial in range(400):
    pol=[]; b=10**rng.uniform(-2.3,.2)
    for j in range(K):
        for x in range(S-1): pol.append(({j:{x,x+1}},rng.normal()*b))
    for _ in range(rng.integers(1,5)):
        d={}
        for j in range(K):
            if rng.random()<.8: d[j]=set(int(i) for i in rng.choice(S,2,replace=False))
        if d: pol.append((d,rng.normal()*10**rng.uniform(-2.5,0)))
    V=sum(c*W[:,[id(x,j) for j,t in d.items() for x in t]].prod(1) for d,c in pol); w=np.exp(-V)
    F=np.prod([W[:,id(0,j)]*W[:,id(S-1,j)] for j in range(K)],0); G=abs((w*F).sum()/w.sum())
    p=[1-math.exp(-2*abs(c)) for _,c in pol]; P=0
    for om in itertools.product([0,1],repeat=len(pol)):
        pr=1
        for o,q in zip(om,p): pr*=q if o else 1-q
        if pr>0 and all(conn([d[j] for (d,_),o in zip(pol,om) if o and j in d],0,S-1) for j in range(K)): P+=pr
    if G>P*(1+1e-10): v1+=1
    w1=max(w1,G/P)
    best=1.
    for lam in np.linspace(0,5,41):
        for kap in np.linspace(.01,1.5,50):
            r=max(sum(q*(math.exp(kap*(sum(map(len,d.values()))-1)+lam*sum(max(t)-min(t) for t in d.values()))-1) for (d,_),q in zip(pol,p) if j in d and x in d[j]) for x in range(S) for j in range(K))
            if kap>=r: best=min(best,math.exp(2*K*kap-lam*(S-1)*K))
    if best<1:
        ntest+=1
        if P>best*(1+1e-10): v2+=1
print('percolation bound violated:',v1,'largest ratio',w1,'| exponential bound < 1 in',ntest,'cases, violated:',v2)
