# Exact dependency degree Delta of the plaquette graph: p ~ q iff Var(p) and Var(q) intersect, where
# Var(p) = non-private links of the substituted word of p  U  {bonds having a private link in p}.
import itertools
import sys
import exact19 as X
from exact19 import *
X.set_maxr(int(sys.argv[1]))
def bond_of(y,mu):
    x0,r=owner(y,mu); return (x0,mu)
def var_links(p): return set(pcount(p)[0].keys())
def var_bonds(p): return {bond_of(*l) for l in plaq_links(*p) if is_private(*l)}
def bond_private_links(bd):
    x0,mu=bd; out=[]
    tr=[n for n in range(4) if n!=mu]
    for t in itertools.product((-1,0,1),repeat=3):
        if sum(map(abs,t))<=X.MAXR:
            y=list(x0); y[mu]+=1
            for i,n in enumerate(tr): y[n]+=t[i]
            l=(tuple(y),mu); assert is_private(*l) and bond_of(*l)==bd; out.append(l)
    return out
base=[(x,a,b) for x in itertools.product(range(L),repeat=4) for a in range(4) for b in range(a+1,4)]
best=0; hist={}
for p in base:
    N=set()
    for m in var_links(p): N.update(cover(m))
    for bd in var_bonds(p):
        for l in bond_private_links(bd): N.update(planes_through(l))
    N.discard(p)
    # symmetric check on a sample not needed (relation is symmetric by definition) -- but cover(m) must be complete
    hist[len(N)]=hist.get(len(N),0)+1; best=max(best,len(N))
print('max degree Delta =',best); print(sorted(hist.items())[-8:])
# also: max number of plaquettes containing a private link of a given bond
pb=set()
bd=((0,0,0,0),0)
for l in bond_private_links(bd): pb.update(planes_through(l))
print('plaquettes containing a private link of one bond:',len(pb))
