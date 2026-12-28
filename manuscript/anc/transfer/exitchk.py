# brute force: Z_2 links on a 2-d 2x3 open patch, random (Z)-interactions, two copies.
import itertools,random,math
random.seed(5)
W,H=3,2
V=[(x,y) for x in range(W+1) for y in range(H+1)]
lid={};
for x,y in V:
    if x<W: lid[(x,y,0)]=len(lid)
    if y<H: lid[(x,y,1)]=len(lid)
P=[frozenset((lid[(x,y,0)],lid[(x+1,y,1)],lid[(x,y+1,0)],lid[(x,y,1)])) for x in range(W) for y in range(H)]
n=len(lid)
# gauge invariant => work with plaquette signs s_p (free iid on an open patch); terms are functions of plaquette signs
m=len(P)
def test():
    fam=[]
    for A in [(0,),(1,),(2,),(3,),(4,),(5,),(0,1),(2,3),(4,5),(1,3),(0,2),(2,4)]:
        tab={s:random.uniform(0,.5)*random.random() for s in itertools.product((1,-1),repeat=len(A))}
        fam.append((A,tab))
    conf=list(itertools.product((1,-1),repeat=m))
    def S(s): return sum(t[tuple(s[a] for a in A)] for A,t in fam)
    w=[math.exp(-S(s)) for s in conf]; Z=sum(w)
    E=lambda f:sum(a*f(s) for a,s in zip(w,conf))/Z
    a,b=0,5  # sources: plaquette loops at the two ends
    F=lambda s:s[a]; Gf=lambda s:s[b]
    cov=abs(E(lambda s:F(s)*Gf(s))-E(F)*E(Gf))
    # percolation in link language, p2=1-exp(-2 osc)
    links=[frozenset().union(*[P[i] for i in A]) for A,_ in fam]
    osc=[max(t.values())-min(t.values()) for _,t in fam]
    p2=[1-math.exp(-2*o) for o in osc]; p1=[1-math.exp(-o) for o in osc]
    # plaquettes in K_X
    KX=[[i for i in range(m) if P[i]<=L] for L in links]
    pr=0; pf=0
    for G in itertools.product((0,1),repeat=len(fam)):
        q=1;q1=1
        for g,p,pp in zip(G,p2,p1): q*=p if g else 1-p; q1*=pp if g else 1-pp
        def clus(J):
            C=set(J);ch=True
            while ch:
                ch=False
                for g,L in zip(G,links):
                    if g and L&C and not L<=C: C|=L;ch=True
            return C
        C=clus(P[a]); K={i for g,k in zip(G,KX) if g for i in k}
        if C&P[b] and a in K and b in K: pr+=q     # connected and charge (1,1) filled
        if a in K: pf+=q1
    return cov/(2*pr) , abs(E(F))/pf
r=[test() for _ in range(12)]
print('max Cov/(2P2):',max(x for x,_ in r),' max <F>/P1:',max(y for _,y in r))
