"""Theorem w:thm:coarsecurv on random coarse data: (ii) with the explicit gauge of the proof, (i) against random and explicit gauges."""
import itertools
from sun import *
def test(N,ev,ep,n):
    a=b=0
    for _ in range(n):
        D={s:[(d,t) for d in range(4) for t in(1,-1) if (d,t)!=((0,1) if s==0 else (0,-1))] for s in(0,1)}  # b points along +0 at x, -0 at x'
        ref={(s,e):haar(N) for s in D for e in D[s]}                      # tilde V', oriented away from s
        rnd=lambda eps:haar(N) if eps is None else near(N,eps*rng.random())
        M={}
        for s in D:
            for e,f in itertools.combinations(D[s],2):
                if e[0]!=f[0]:M[s,e,f]=ref[s,e].conj().T@rnd(ep)@ref[s,f]  # so that W_P(V') is close to 1
        g0={s:haar(N) for s in D};v={k:g0[k[0]]@rnd(ev)@ref[k] for k in ref}
        W=lambda u,k:u[k[0],k[1]]@M[k]@u[k[0],k[2]].conj().T
        kap=max(hs(W(v,k)-np.eye(N)) for k in M);kp=max(hs(W(ref,k)-np.eye(N)) for k in M)
        h={k:v[k]@ref[k].conj().T for k in ref};star={0:(0,-1),1:(0,1)};g={s:h[s,star[s]].conj().T for s in D}
        mis=lambda g:max(dist(g[k[0]]@v[k],ref[k]) for k in ref)
        c=mis(g)
        if kap+kp<2*np.sin(np.pi/N):assert c<=np.pi/2*(kap+kp)+1e-9;a+=1
        for G in [g]+[{s:haar(N) for s in D} for _ in range(3)]+[{s:near(N,.3)@g[s] for s in D} for _ in range(3)]:
            assert mis(G)>=.5*(kap-kp)-1e-9;b+=1
    return a,b
for N in(2,3):
    for ev,ep in((.05,.05),(.4,.1),(1.5,.5),(None,.3),(None,None)):print('N=%d fluctuation %s/%s: (ii) tested %d times, (i) %d times'%((N,ev,ep)+test(N,ev,ep,60)))
