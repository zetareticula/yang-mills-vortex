"""Exact and arithmetic checks for Sections 20.51-20.53 (release r32). Tests, not proofs.
1. two-geometry identity (Theorem rg:id) by enumeration, 2D Ising-type actions on 2x4 and 4x4 tori
2. reflection-positivity inequality for rectangles (Lemma oa:rp) by enumeration, Z2 gauge theory on a 4x4 torus in d=2,
   random couplings are NOT used: the lemma needs a reflection-symmetric weight
3. constants of Theorem cl:dob and Lemma oa:const
4. counterexample family of Section 20.53 and the marginal criterion (Theorem cl:marg) in it"""
import numpy as np, itertools
from math import *
def confs(n):
    k=np.arange(2**n,dtype=np.int64);return 1-2*((k[:,None]>>np.arange(n))&1).astype(np.int8)
# 1 --------------------------------------------------------------
def terms(a,b,s):
    f=s.reshape(-1,a,b).astype(float)
    n1=(f*np.roll(f,1,1)).sum((1,2))+(f*np.roll(f,1,2)).sum((1,2))
    n2=(f*np.roll(np.roll(f,1,1),1,2)).sum((1,2))
    return n1,n2
S1=terms(2,4,confs(8));S2=terms(4,4,confs(16))   # |T2| = 2|T1|
def lz(w): m=w.max();return m+log(np.exp(w-m).mean())
def mean(w,o): p=np.exp(w-w.max());return (p*o).sum()/p.sum()
x,gw=np.polynomial.legendre.leggauss(24);t=(x+1)/2;gw=gw/2;worst=0
rng=np.random.default_rng(3)
for _ in range(20):
    k,k2,d,d2=rng.uniform(-.5,.5,4)
    act=lambda T,s:(k+s*d)*T[0]+(k2+s*d2)*T[1]          # = -S_t
    D=lambda s:2*lz(act(S1,s))-lz(act(S2,s))
    De=lambda T:-(d*T[0]+d2*T[1])
    r=sum(g*(mean(act(S2,s),De(S2))-2*mean(act(S1,s),De(S1))) for s,g in zip(t,gw))
    worst=max(worst,abs(D(1)-D(0)-r))
    e=2*log(mean(act(S1,0),np.exp(-De(S1))))+mean(act(S2,0),De(S2))
    assert D(1)<=D(0)+e+1e-9                             # one-sided comparison (Theorem rg:thm)
assert worst<1e-9;print('1. identity: max error %.1e; one-sided bound holds in 20 cases'%worst)
# 2 --------------------------------------------------------------
# d=2 Z2 gauge on a torus: plaquette variables are independent except for product = 1
s=confs(16);s=s[s.prod(1)==1].reshape(-1,4,4);bad=0;n=0
for b in(.05,.3,.8,1.5):
    w=b*s.sum((1,2)).astype(float);p=np.exp(w-w.max());p/=p.sum()
    W=lambda R,T:float((p*s[:,:R,:T].prod((1,2))).sum())
    for T in range(1,5):
        for R in range(1,4):
            n+=1;bad+=W(R,T)**2>W(R-1,T)*W(R+1,T)+1e-12 or W(R,T)<0
print('2. rectangles: %d violations in %d cases'%(bad,n));assert bad==0
# 3 --------------------------------------------------------------
assert 4*16+2*4*8==128 and 16*8*4*2==1024
for L in range(8,4000):
    r=L//4;R=(L-1)//2;assert R-r>=L/4-1 and r>=L/4-1 and 2*R+1<=L
m=log(45/43);assert .67*m*m>=.0013
for N in(2,3,5,10,50):
    k=11+2/3*log(120*N*N);U=k/2-2*log(8);assert U-(k/2-5.5)>=1.34-1e-9
print('3. constants: ok; log(45/43) = %.5f, 0.67 log^2 = %.6f'%(m,.67*m*m))
# 4 --------------------------------------------------------------
for cb in(.9,1.,1.2):
    D=[exp(-.3*2**(j*(1-cb)))/43 for j in range(400)]
    # beta*_k from L_* = xi log(45/43) <= 2^k (continuous L): beta*_k = (k log2 - log log(45/43))/c ; b=1
    c=cb;bs=[(j*log(2)-log(m))/c for j in range(400)];de=[j*log(2)-(bs[j]-bs[0]) for j in range(400)]
    print('4. cb=%.1f: D_0=%.5f sum|incr|=%.5f D_end=%.5f (1/45=%.5f)  deficit after 399 steps=%.2f'%(cb,D[0],sum(abs(np.diff(D))),D[-1],1/45,de[-1]))
