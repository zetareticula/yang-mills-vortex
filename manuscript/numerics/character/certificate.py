#!/usr/bin/env python3
"""Reproducible certificate for Theorem 5.185(iv) (Contribution 69), exact windowless model.
Usage: python3 certificate.py [MAXR]   (MAXR=2: 19-path map; MAXR=1: symmetric 7-path variant)
Steps: (1) enumerate all triples of plaquettes satisfying N1 (every non-private link multiplicity !=1, some private link),
(2) reduce mod translations by 3Z^4, (3) split by number of bonds carrying private links (1 or 4),
(4) symbolic Haar gluing of each class (strips_symbolic.evaluate), (5) tabulate per plane, (6) hash the sorted canonical list."""
import sys, itertools, hashlib
from collections import Counter
import exact19 as X
from exact19 import *
import strips_symbolic as S
maxr=int(sys.argv[1]) if len(sys.argv)>1 else 2
X.set_maxr(maxr)
base=[(x,a,b) for x in itertools.product(range(3),repeat=4) for a in range(4) for b in range(a+1,4)]
withpriv=[p for p in base if X.pcount(p)[1]>0]
sols=X.search(3,withpriv)
def bonds_of(T):
    B=set()
    for p in T:
        for (y,mu) in plaq_links(*p):
            if X.is_private(y,mu): x0,r=X.owner(y,mu); B.add((x0,mu))
    return B
def canon(T):
    best=None
    for p in T:
        sh=tuple(-3*(c//3) for c in p[0]); K=tuple(sorted((add(q[0],sh),q[1],q[2]) for q in T))
        if best is None or K<best: best=K
    return best
cls={}
for T in sols: cls[canon(T)]=T
one=[k for k,T in cls.items() if len(bonds_of(T))==1]; four=[k for k,T in cls.items() if len(bonds_of(T))==4]
print('MAXR',maxr,'| N1-admissible triple sets (rooted in base cell):',len(sols),'| translation classes:',len(cls))
print('one-bond classes:',len(one),' four-bond classes:',len(four))
# symbolic gluing: every class must evaluate (all Haar letters pair up)
ok=0; nonzero_four=0; per_plane=Counter()
for k in cls:
    p,w=S.evaluate(list(k))
    if p is None: print('UNPAIRED class',k); continue
    ok+=1
    if k in four: nonzero_four+=1; per_plane[(k[0][1],k[0][2])]+=1
print('classes whose Haar letters all pair (symbolic gluing succeeds):',ok)
print('four-bond classes per plane:',sorted(per_plane.items()))
print('plane multiplicities (sorted):',sorted(per_plane.values()))
h=hashlib.sha256(repr(sorted(four)).encode()).hexdigest(); h1=hashlib.sha256(repr(sorted(one)).encode()).hexdigest()
print('sha256(four-bond classes):',h); print('sha256(one-bond classes):',h1)
