"""The three range bounds (w:eq:rangefiber) by enumeration, L=3,4."""
import itertools
from collections import Counter
from stencil import *
for L in(3,4):
    des={};
    for mu in range(4):
        for r in offsets(mu):
            x,d=line_link(mu,r,1); des[(mod(x,L),d)]=(mu,r,x)
    ms=md=0;cnt=Counter()
    for x in itertools.product(range(L),repeat=4):
        for a in range(4):
            for b in range(a+1,4):
                S=set()
                for y,d,_ in plaq_links((x,a,b)):
                    k=(mod(y,L),d)
                    if k in des:
                        mu,r,z=des[k];base=tuple(p-q for p,q in zip(y,z));S.add(('b',base,mu))
                        S|={('l',u,c) for u,c,_ in path(mu,r,L,base) if (u,c)!=(y,d)}
                    else:S.add(('l',y,d))
                ms=max(ms,len(S));md=max(md,max(max(abs(p-q) for p,q in zip(s[1],t[1])) for s in S for t in S))
                for t,y,d in S:cnt[(t,mod(y,L),d)]+=1
    assert ms<=4*(L+4) and md<=2*L+4 and max(cnt.values())<=192
    print('L=%d: max support %d <= %d, max diameter %d <= %d, max plaquettes per site %d <= 192'%(L,ms,4*(L+4),md,2*L+4,max(cnt.values())))
