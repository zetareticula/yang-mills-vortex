# Which fine links lie on some 19-path (any coarse bond, any direction), L=3, periodic tiling?
# A plaquette all of whose links are on paths could survive E_Haar[chi(U_p) | Q]; otherwise it is killed.
import itertools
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
        for k in range(L): l,x=st(x,mu,1); lk.append(l)
        for m,s in reversed(mv): l,x=st(x,m,-s); lk.append(l)
        out.append(lk)
    return out
onpath=set()
for mu in range(4):
    for lk in paths(mu,(0,0,0,0)):
        for (x,m) in lk: onpath.add((mod(x),m))
print('link classes per cell on some path:',len(onpath),'of',4*L**4)
surv=[]
for x in itertools.product(range(L),repeat=4):
    for a in range(4):
        for b in range(a+1,4):
            ls=[(mod(x),a),(mod(add(x,E(a))),b),(mod(add(x,E(b))),a),(mod(x),b)]
            if all(l in onpath for l in ls): surv.append((x,a,b))
print('plaquette classes with all four links on paths:',len(surv),'of',6*L**4)
print(surv[:10])
