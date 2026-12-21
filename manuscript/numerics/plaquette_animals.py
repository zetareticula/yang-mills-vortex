import itertools
n=5
def sh(x,i):
    y=list(x); y[i]=(y[i]+1)%n; return tuple(y)
sites=list(itertools.product(range(n),repeat=4))
plaqs=[(x,mu,nu) for x in sites for mu in range(4) for nu in range(mu+1,4)]
def links(p):
    x,mu,nu=p; a=x; b=sh(x,mu); c=sh(x,nu)
    return [(a,mu),(c,mu),(a,nu),(b,nu)]
l2p={}
for i,p in enumerate(plaqs):
    for l in links(p): l2p.setdefault(l,set()).add(i)
nb=[set() for _ in plaqs]
for ps in l2p.values():
    for i in ps: nb[i]|=ps-{i}
level={frozenset([0])}
counts=[1]
for k in range(2,5):
    new=set()
    for S in level:
        nbrs=set().union(*[nb[v] for v in S])-S
        for w in nbrs: new.add(S|{w})
    level=new; counts.append(len(level))
print(counts)
