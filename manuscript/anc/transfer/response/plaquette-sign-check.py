import numpy as np
from math import *
# (1) |<s_p>_K| <= <s_p>_{|K|}: Z2 gauge on periodic 2x2x2 -> 24 links too many; use open 1x1x2 stack of cubes: random signs and sizes
import itertools
pts=[(x,y,z) for x in(0,1) for y in(0,1) for z in(0,1,2)];L={}
for p in pts:
    for m in range(3):
        q=list(p);q[m]+=1
        if tuple(q) in pts:L[(p,m)]=len(L)
P=[]
for p in pts:
    for m,n in((0,1),(0,2),(1,2)):
        a=list(p);a[m]+=1;b=list(p);b[n]+=1;k=[(p,m),(tuple(a),n),(tuple(b),m),(p,n)]
        if all(t in L for t in k):P.append([L[t] for t in k])
nl=len(L);v=set()
s=1-2*((np.arange(2**nl,dtype=np.int64)[:,None]>>np.arange(nl))&1).astype(np.int8)
pl=np.stack([s[:,k].prod(1) for k in P],1);pl,c=np.unique(pl,axis=0,return_counts=True)
r=np.random.default_rng(3);bad=0;mn=9;fr=0
for _ in range(2000):
    K=r.exponential(1,len(P));z=r.choice([1,-1],len(P))
    w0=c*np.exp(pl@K);w1=c*np.exp(pl@(K*z));e0=(w0@pl)/w0.sum();e1=(w1@pl)/w1.sum()
    d=(e0-z*e1).min();mn=min(mn,d);bad+=d<-1e-12
print('links',nl,'plaquettes',len(P),'2000 random sign patterns, violations',bad,'min difference %.2e'%mn)
# (2) pressure normalisation: ideal gas p=c T^4 -> D=2VL f; free massless scalar-like c
c0=.3;T=1.;V=8/T**3;p=lambda T:c0*T**4
D=2*V*p(T)/T-V*p(T/2)/(T/2);print('direct D',D,' with 1/16:',16*(p(T)/T**4-p(T/2)/(T/2)**4/16),' without 1/16:',16*(p(T)/T**4-p(T/2)/(T/2)**4))
# (3) sandwich
c=expm1(1/45);X=c/(1+sqrt(1-c*c));print('D<=1/45 => p/T^4 <= %.7f = 1/%.2f ; 1/720=%.7f'%(log1p(X)/8,8/log1p(X),1/720))
