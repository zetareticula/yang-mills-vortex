# Do two 3-plaquette strips (from the 36 four-bond classes) exist that (a) share exactly one coarse bond b through DIFFERENT paths,
# (b) share no non-private link and no plaquette?  Then E[X1 X2|W] - E[X1|W]E[X2|W] is carried by the pair moment E[R_r (x) R_r'].
import sys, itertools, pickle
import exact19 as X
from exact19 import *
maxr=int(sys.argv[1]); X.set_maxr(maxr)
base=[(x,a,b) for x in itertools.product(range(3),repeat=4) for a in range(4) for b in range(a+1,4)]
sols=X.search(3,[p for p in base if X.pcount(p)[1]>0])
def canon(T):
    best=None
    for p in T:
        sh=tuple(-3*(c//3) for c in p[0]); K=tuple(sorted((add(q[0],sh),q[1],q[2]) for q in T))
        if best is None or K<best: best=K
    return best
cls=sorted({canon(T) for T in sols})
def info(T):
    priv=set(); npriv=set(); bonds=set()
    for p in T:
        for l in plaq_links(*p):
            if X.is_private(*l): priv.add(l); x0,r=X.owner(*l); bonds.add((x0,l[1]))
            else: npriv.add(l)
    return priv,npriv,bonds
four=[T for T in cls if len(info(T)[2])==4]
print('four-bond strip classes',len(four))
def shift(T,v): return tuple((add(p[0],v),p[1],p[2]) for p in T)
I=[info(T) for T in four]
found=0; ex=None; share_same=0
rng=range(-2,3)
shifts=[tuple(3*k for k in v) for v in itertools.product(rng,repeat=4)]
cache={}
for i,T in enumerate(four):
    pi,ni,bi=I[i]
    for j,T2 in enumerate(four):
        for v in shifts:
            if (i,j,v)==(i,i,(0,0,0,0)): continue
            T2s=shift(T2,v); p2,n2,b2=info(T2s)
            if set(T)&set(T2s) or (ni&n2): continue
            common=bi&b2
            if len(common)!=1: continue
            if pi&p2: share_same+=1; continue   # same private link would be R_r with the same path
            found+=1
            if ex is None: ex=(T,T2s,common)
print('pairs of strips sharing exactly one coarse bond via different paths, no common plaquette or non-private link:',found,'| same-path sharing excluded:',share_same)
print('example:',ex)
