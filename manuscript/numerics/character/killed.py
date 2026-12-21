# For each fine plaquette class (L=3 tiling, all four directions), decide whether E_Haar[chi_r(U_p) | Q] = 0 for all r != 0
# by the transfer argument: p has a NON-private link l such that the private link of every path through l lies outside p.
# Then l -> k l, compensated on those private links, preserves Haar and Q and rotates U_p by a conjugate of k.
import itertools
from collections import defaultdict
L=3
def E(m,s=1): v=[0]*4; v[m]=s; return tuple(v)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def mod(x): return tuple(c%L for c in x)
def paths(mu,x0):
    tr=[n for n in range(4) if n!=mu]; out=[]
    for r in itertools.product((-1,0,1),repeat=3):
        if sum(map(abs,r))>2: continue
        mv=[(tr[i],r[i]) for i in range(3) if r[i]!=0]; x=x0; lk=[]
        def st(x,m,s): return ((x,m),add(x,E(m))) if s>0 else ((add(x,E(m,-1)),m),add(x,E(m,-1)))
        for m,s in mv: l,x=st(x,m,s); lk.append(l)
        line=[]
        for k in range(L): l,x=st(x,mu,1); lk.append(l); line.append(l)
        for m,s in reversed(mv): l,x=st(x,m,-s); lk.append(l)
        out.append((lk,line[1]))     # private = middle line link
    return out
# all paths in a 3x3x3x3-cell window around origin, absolute coordinates
P=[]
for c in itertools.product(range(-1,2),repeat=4):
    base=tuple(3*ci for ci in c)
    for mu in range(4):
        for lk,pv in paths(mu,base): P.append((set(lk),pv))
private={pv for _,pv in P}
through=defaultdict(list)
for i,(lk,pv) in enumerate(P):
    for l in lk: through[l].append(i)
killed=0; surv=[]
for x in itertools.product(range(L),repeat=4):
    for a in range(4):
        for b in range(a+1,4):
            ls=[(x,a),(add(x,E(a)),b),(add(x,E(b)),a),(x,b)]
            ok=False
            for l in ls:
                if l in private: continue
                if all(P[i][1] not in ls for i in through[l]): ok=True; break
            if ok: killed+=1
            else: surv.append((x,a,b,[l in private for l in ls]))
print('plaquette classes with E[chi(U_p)|Q]=0 for all r!=0 (transfer argument):',killed,'of',6*L**4)
print('not covered by the argument:',len(surv)); print(surv[:12])

# Remaining classes: all four links private (from four different paths). Substitute u = P^{-1} g Q^{-1}
# (E[rho_r(g)|W] = t_r rho_r(W) by equivariance and conjugation invariance); the word then contains the
# non-private links of P and Q; if one of them occurs exactly once, the Haar average over it vanishes.
owner={pv:i for i,(lk,pv) in enumerate(P)}
def path_list(i):
    # recover ordered links of path i
    return None
ordered=[]
for c in itertools.product(range(-1,2),repeat=4):
    base=tuple(3*ci for ci in c)
    for mu in range(4):
        for lk,pv in paths(mu,base): ordered.append((lk,pv))
own={pv:i for i,(lk,pv) in enumerate(ordered)}
allkilled=True
for (x,a,b,_) in surv:
    ls=[(x,a),(add(x,E(a)),b),(add(x,E(b)),a),(x,b)]
    cnt=defaultdict(int)
    for l in ls:
        lk,pv=ordered[own[l]]; j=lk.index(pv)
        for m in lk[:j]+lk[j+1:]: cnt[m]+=1
    once=[m for m,v in cnt.items() if v==1 and m not in private]
    if not once: allkilled=False; print('NOT killed by substitution:',x,a,b,dict(cnt))
print('all remaining classes killed by the substitution argument:',allkilled)
