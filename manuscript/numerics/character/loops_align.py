# Which rectangular Wilson loops (fine scale, a x b links, any position) have a non-private link of multiplicity one
# after substitution (then E[chi(U_gamma)|Q]=0 exactly), and which do not (candidates for nonzero conditional expectation)?
import itertools, sys
from collections import Counter, defaultdict
import exact19 as E
def rect_links(x,p,q,a,b):
    # closed loop: along p by a, along q by b, back along p, back along q ; oriented links as ((y,mu),sign)
    out=[]; y=x
    for _ in range(a): out.append(((y,p),1)); y=E.add(y,E.E(p))
    for _ in range(b): out.append(((y,q),1)); y=E.add(y,E.E(q))
    for _ in range(a): y=E.add(y,E.E(p,-1)); out.append(((y,p),-1))
    for _ in range(b): y=E.add(y,E.E(q,-1)); out.append(((y,q),-1))
    return out
def n1_pass(links):
    c=Counter(); npriv=0
    for (l,s) in links:
        if E.is_private(*l):
            npriv+=1
            for m in E.subst(*l): c[m]+=1
        else: c[l]+=1
    ok=all(v!=1 for v in c.values())
    return ok and npriv>0, ok, npriv
def run(maxr,A=13):
    E.set_maxr(maxr)
    res=defaultdict(list)
    for (p,q) in itertools.combinations(range(4),2):
        for a in range(1,A):
            for b in range(1,A):
                for x in itertools.product(range(3),repeat=4):
                    ok,_,npv=n1_pass(rect_links(x,p,q,a,b))
                    if ok: res[(p,q,a,b)].append(x)
    return res
if __name__=='__main__':
    maxr=int(sys.argv[1]); A=int(sys.argv[2])
    res=run(maxr,A)
    shapes=sorted({(a,b) for (p,q,a,b) in res})
    print('MAXR',maxr,'rectangles a x b (links) with some position passing N1:',shapes)
    # positions: for each plane/shape, number of passing residue classes of 81
    for key in sorted(res)[:12]: print(key,len(res[key]),'of 81 positions')
