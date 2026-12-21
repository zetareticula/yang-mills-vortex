# Exact (translation-invariant, no finite window) model of the L=3, 19-path map on Z^4.
# link = (y, mu): the link from y to y+e_mu.  Private links, ownership, path supports, substituted word counts,
# and a complete depth-first search for sets T of plaquettes satisfying the NECESSARY condition for
# E[prod chi(U_p) | Q] to be non-zero:  every non-private link has multiplicity >= 2 (or 0) after substituting
# u = P^{-1} g Q^{-1} for the private links, and at least one private link occurs.
import itertools, sys
from collections import defaultdict, Counter
from functools import lru_cache
L=3
def E(m,s=1): v=[0]*4; v[m]=s; return tuple(v)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
RES={0:0,1:1,2:-1}
MAXR=2   # 2: the 19-path map of the paper; 1: the symmetric 7-path variant (|r|_1 <= 1)
def set_maxr(m):
    global MAXR; MAXR=m
    for f in (subst,pcount,planes_through,cover): f.cache_clear()
def is_private(y,mu):
    if y[mu]%3!=1: return False
    return sum(1 for n in range(4) if n!=mu and RES[y[n]%3]!=0)<=MAXR
def owner(y,mu):
    """base point x0 and offset r (dict nu->{-1,0,1}) of the unique path whose private link is (y,mu)"""
    r={n:RES[y[n]%3] for n in range(4) if n!=mu}
    x0=tuple((y[n]-r[n]) if n!=mu else y[n]-1 for n in range(4))
    return x0,r
def path_links(x0,mu,r):
    """ordered list of links (with orientation sign) of gamma_{b,r}; steps along nu<rho in increasing order"""
    tr=[n for n in range(4) if n!=mu]
    mv=[(n,r[n]) for n in tr if r[n]!=0]
    x=x0; out=[]
    def st(x,m,s):
        if s>0: return ((x,m),add(x,E(m)))
        y=add(x,E(m,-1)); return ((y,m),y)
    for m,s in mv: l,x=st(x,m,s); out.append(l)
    for k in range(L): l,x=st(x,mu,1); out.append(l)
    for m,s in reversed(mv): l,x=st(x,m,-s); out.append(l)
    return out
@lru_cache(None)
def subst(y,mu):
    """non-private links in the word replacing private link (y,mu): path minus the private link"""
    x0,r=owner(y,mu)
    pl=path_links(x0,mu,r)
    assert (y,mu) in pl and pl.count((y,mu))==1
    return tuple(l for l in pl if l!=(y,mu))
def plaq_links(x,a,b): return [(x,a),(add(x,E(a)),b),(add(x,E(b)),a),(x,b)]
@lru_cache(None)
def pcount(p):
    x,a,b=p; c=Counter(); npriv=0
    for (y,mu) in plaq_links(x,a,b):
        if is_private(y,mu):
            npriv+=1
            for l in subst(y,mu): c[l]+=1
        else: c[(y,mu)]+=1
    return c,npriv
# inverse: plaquettes whose substituted word contains a given non-private link m
@lru_cache(None)
def planes_through(m):
    (y,mu)=m; out=[]
    for n in range(4):
        if n==mu: continue
        for sg in (0,1):
            # plaquette in plane (mu,n) containing link m: base x = y or y - e_n
            x=y if sg==0 else add(y,E(n,-1))
            a,b=(mu,n) if mu<n else (n,mu)
            out.append((x,a,b))
    return out
@lru_cache(None)
def covering(m):
    """plaquettes p with m in pcount(p) support"""
    (y,mu)=m; S=set(planes_through(m))
    # explicit
    # via substitution: private links u whose path contains m
    for nu in range(4):
        for d in itertools.product(range(-5,6),repeat=4):
            pass
    return None
# build covering via private links: for every private link u near m with m in subst(u)
@lru_cache(None)
def cover(m):
    (y,mu)=m; S=set(planes_through(m))
    for nu in range(4):
        # path of direction nu bond contains m => private link within distance 4 of y
        for d in itertools.product(range(-5,6),repeat=4):
            z=add(y,d)
            if is_private(z,nu) and m in subst(z,nu):
                # plaquettes containing link (z,nu)
                S.update(planes_through((z,nu)))
    return tuple(S)
def search(maxsize, starts, verbose=False):
    sols=set()
    def rec(S,cnt,npriv):
        viol=[m for m,v in cnt.items() if v==1 and not is_private(*m)]
        if not viol:
            if npriv>0: sols.add(frozenset(S))
            return
        if len(S)>=maxsize: return
        # branch on the violated link with fewest candidates
        best=None
        for m in viol:
            cs=[q for q in cover(m) if q not in S]
            if best is None or len(cs)<len(best): best=cs
            if len(best)==0: return
        for q in best:
            c2=Counter(cnt); c,np_=pcount(q)
            for l,v in c.items(): c2[l]+=v
            rec(S+[q],c2,npriv+np_)
    for p in starts:
        c,np_=pcount(p); rec([p],Counter(c),np_)
    return sols
if __name__=='__main__':
    maxsize=int(sys.argv[1])
    base=[(x,a,b) for x in itertools.product(range(L),repeat=4) for a in range(4) for b in range(a+1,4)]
    withpriv=[p for p in base if pcount(p)[1]>0]
    print('base plaquette classes with a private link:',len(withpriv),'of',len(base))
    sols=search(maxsize,withpriv)
    bysz=Counter(len(s) for s in sols)
    print('size ->  number of (non-translation-reduced) solutions found:',dict(bysz))
    import pickle; pickle.dump(sols,open('/tmp/w/sols%d.pkl'%maxsize,'wb'))
