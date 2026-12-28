"""Private links, tubes per plaquette, the 14 neighbouring bonds and their designated links, the tube lemma, the chord lemma."""
import itertools
from collections import Counter,defaultdict
import numpy as np
from stencil import *
from sun import *
for L in(3,4,6,7):
    c=Counter();t=Counter()
    for mu in range(4):
        for r in offsets(mu):
            for x,d,_ in path(mu,r,L):c[(mod(x,L),d)]+=1
        T=[p for s in tube(mu,L) for p in s];assert len(set(T))==18*L
        for x,a,b in T:t[(mod(x,L),a,b)]+=1
    for mu in range(4):
        for r in offsets(mu):
            for k in range(1,L-1):
                x,d=line_link(mu,r,k);assert c[(mod(x,L),d)]==1
    assert max(t.values())==2
    print('L=%d: interior links private; at most 2 tubes per plaquette'%L)
for L in(6,7):
    for mu in range(4):
        sup=lambda nu,x:{(y,d) for r in offsets(nu) for y,d,_ in path(nu,r,L,x)}
        S=sup(mu,(0,)*4);nb=[]
        lo=[-3]*4;hi=[3]*4;lo[mu]=-2;hi[mu]=L+2
        def inI(l):
            y,d=l;z=step(y,d,1)
            if any(y[i]<lo[i] or z[i]>hi[i] for i in range(4)):return False
            return not any(i!=d and y[i] in(lo[i],hi[i]) for i in range(4))
        meetI=0
        for q in itertools.product((-2,-1,0,1,2),repeat=4):
            x=tuple(L*c for c in q)
            for nu in range(4):
                if (x,nu)==((0,)*4,mu):continue
                T=sup(nu,x)
                if S&T:nb.append((x,nu))
                if any(inI(line_link(nu,r,k,x)) for r in offsets(nu) for k in range(L)):
                    meetI+=1
                    k=1 if all(lo[i]<=x[i]<=hi[i] for i in range(4)) else L-2
                    assert all(inI(line_link(nu,r,k,x)) for r in offsets(nu)) and 1<=k<=L-2
        assert len(nb)==14 and meetI==14
    print('L=%d: exactly 14 neighbouring bonds; their designated links are interior to Q_b and private'%L)
def hol(U,p,N):
    g=np.eye(N)
    for x,d,s in p:g=g@(U[(x,d)] if s>0 else U[(x,d)].conj().T)
    return g
worst=0
for N in(2,3):
    for L in(3,4):
        for eps in(.02,.3,None):
            for _ in range(6):
                U=defaultdict(lambda:haar(N) if eps is None else near(N,eps));g={r:hol(U,path(0,r,L),N) for r in offsets(0)}
                A=sum(g.values())/19;M=max(hs(hol(U,plaq_links(p),N)-np.eye(N)) for s in tube(0,L) for p in s)
                q=hs(A-g[(0,)*4])/(30*L/19*M);worst=max(worst,q);assert q<=1
print('tube lemma: largest ratio left/right %.3f'%worst)
for N in(2,3,5):
    for _ in range(4000):
        U,V=haar(N),haar(N)
        if rng.random()<.6:V=near(N,rng.random()*2)@U
        c=hs(U-V);d=dist(U,V);assert c<=d+1e-9
        if c<2*np.sin(np.pi/N):assert d<=np.pi/2*c+1e-9
w=np.exp(2j*np.pi/3)*np.eye(3);assert abs(hs(w-np.eye(3))-3)<1e-12 and abs(dist(w,np.eye(3))-np.pi*(8/3)**.5)<1e-9
print('chord lemma: N=2,3,5 and the SU(3) example verified')
