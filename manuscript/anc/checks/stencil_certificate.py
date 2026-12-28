"""Exact certificate for the appendix "Certificate for the 19-path stencil", L=3..9: overlaps, the matrix B, minors, multiplicities."""
from fractions import Fraction as F
from collections import Counter
import itertools
from stencil import *
B=[[82,34,46,50],[34,82,66,70],[46,66,82,82],[50,70,82,82]]
def det(M):
    M=[[F(x) for x in r] for r in M];d=F(1);n=len(M)
    for i in range(n):
        p=next((k for k in range(i,n) if M[k][i]),None)
        if p is None:return F(0)
        if p!=i:M[i],M[p]=M[p],M[i];d=-d
        d*=M[i][i]
        for k in range(i+1,n):
            f=M[k][i]/M[i][i]
            for j in range(i,n):M[k][j]-=f*M[i][j]
    return d
minors=lambda M:[det([r[:k] for r in M[:k]]) for k in range(1,5)]
a=minors([[F(B[i][j])+(F(3,5) if i==j else 0) for j in range(4)] for i in range(4)]);b=minors([[(260 if i==j else 0)-B[i][j] for j in range(4)] for i in range(4)])
assert a==[F(413,5),F(141669,25),F(17491897,125),F(11059561,625)],a
assert b==[178,30528,4075520,4988928],b
e=lambda d,s=1:tuple(s if i==d else 0 for i in range(4))
for L in range(3,10):
    m=[Counter() for _ in range(4)];am=[Counter() for _ in range(4)]
    for mu in range(4):
        n=0
        for r in offsets(mu):
            for x,d,s in path(mu,r,L): m[mu][(x,d)]+=s; am[mu][(x,d)]+=1; n+=1
        assert n==19*L+60 and sum(v*v for v in am[mu].values())==19*L+164
    for mu,nu in itertools.product(range(4),repeat=2):
        for R in itertools.product((-2,-1,0,1,2),repeat=4):
            c=sum(v*m[nu].get((tuple(p-L*q for p,q in zip(x,R)),d),0) for (x,d),v in m[mu].items())
            # expected: 19 L delta + coefficient of e^{ikR} in z_mu B conj(z_nu)
            w=19*L*(mu==nu and R==(0,)*4)
            for (P,s) in (((0,)*4,1),(e(mu),-1),(e(nu,-1),-1),(add(e(mu),e(nu,-1)),1)):
                w+=s*B[mu][nu]*(P==R)
            assert c==w,(L,mu,nu,R,c,w)
    tot=Counter()
    for mu in range(4):
        for (x,d),v in am[mu].items(): tot[(mod(x,L),d)]+=v
    assert max(tot.values())==31
print('stencil certificate: all statements verified exactly for L=3..9')
