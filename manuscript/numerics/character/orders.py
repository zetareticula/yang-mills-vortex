# (1) Substitution test for ALL plaquette classes (uniform proof of the single-plaquette lemma).
# (2) Search for the smallest products of plaquette characters whose conditional expectation given Q can be
#     non-constant: necessary condition = every non-private link occurs >= 2 times after substitution AND
#     at least one private link occurs. Search connected sets of size 2 and 3 near one cell.
import itertools
from collections import defaultdict
exec(open('killed.py').read().split("owner={pv:i")[0].replace("print(","(lambda *a,**k:None)("))
ordered=[]
for c in itertools.product(range(-1,2),repeat=4):
    base=tuple(3*ci for ci in c)
    for mu in range(4):
        for lk,pv in paths(mu,base): ordered.append((lk,pv))
own={pv:i for i,(lk,pv) in enumerate(ordered)}
def word_counts(ls):
    cnt=defaultdict(int); priv=0
    for l in ls:
        if l in private:
            priv+=1; lk,pv=ordered[own[l]]; j=lk.index(pv)
            for m in lk[:j]+lk[j+1:]: cnt[m]+=1
        else: cnt[l]+=1
    return cnt,priv
def plaq(x,a,b): return [(x,a),(add(x,E(a)),b),(add(x,E(b)),a),(x,b)]
allp=[(x,a,b) for x in itertools.product(range(L),repeat=4) for a in range(4) for b in range(a+1,4)]
bad=[p for p in allp if not any(v==1 and m not in private for m,v in word_counts(plaq(*p))[0].items())]
print('single plaquettes not killed by substitution:',len(bad))
# neighbourhood plaquettes (window [-2,4]^4) for pair/triple search
win=[(x,a,b) for x in itertools.product(range(-2,5),repeat=4) for a in range(4) for b in range(a+1,4)]
def ok(ps):
    cnt=defaultdict(int); priv=0
    for p in ps:
        c,pr=word_counts(plaq(*p)); priv+=pr
        for m,v in c.items(): cnt[m]+=v
    return priv>0 and all(v>=2 for m,v in cnt.items() if m not in private)
# links -> plaquettes in window (after substitution supports)
sup={p:set(word_counts(plaq(*p))[0]) for p in win}
inv=defaultdict(list)
for p,sset in sup.items():
    for m in sset:
        if m not in private: inv[m].append(p)
found2=0
for p in allp:
    cand=set()
    for m in sup[p]:
        if m not in private: cand.update(inv[m])
    for q in cand:
        if q!=p and ok([p,q]): found2+=1
print('pairs (one in base cell) passing the necessary condition:',found2)
import time
t0=time.time(); found3=0; checked=0
for p in allp:
    np_p=[m for m in sup[p] if m not in private]
    cand1=set()
    for m in np_p: cand1.update(inv[m])
    cand1.discard(p)
    for q in cand1:
        np_pq=set(np_p)|{m for m in sup[q] if m not in private}
        cand2=set()
        for m in np_pq: cand2.update(inv[m])
        cand2-= {p,q}
        for r in cand2:
            checked+=1
            if ok([p,q,r]): found3+=1
print('triples checked',checked,'passing:',found3,'time',round(time.time()-t0))
