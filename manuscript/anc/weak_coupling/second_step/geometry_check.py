# Exact check of the region geometry behind (38), Step 3 and the counts, on Z^4 (all bonds near the region).
import itertools
from collections import defaultdict
from exact_defs import path, sten
rg=lambda a,b:itertools.product(range(a,b+1),repeat=4)
def end(l):x,m=l;y=list(x);y[m]+=1;return tuple(y)
cell=lambda x:tuple(q//3 for q in x)
P={}                                              # paths of the bond at the origin; designated link = middle longitudinal link
for m in range(4):
    for r in sten(m):
        ls=[(o,i) for o,i,s in path(m,r)];n=sum(map(abs,r));P[m,tuple(r)]=(ls,ls[n+1])
def shift(l,b):return tuple(l[0][a]+3*b[a] for a in range(4)),l[1]
for X,R in (([(0,0,0,0)],0),([(0,0,0,0)],1),([(0,0,0,0),(1,0,0,0)],1),([(0,0,0,0),(1,1,0,0)],1)):
    dX=lambda c:min(max(abs(c[a]-x[a]) for a in range(4)) for x in X)
    B=R+5;bonds=[(b,m) for b in rg(-B,B) if dX(b)<=R+4 for m in range(4)]
    inR=lambda l:dX(cell(l[0]))<=R or dX(cell(end(l)))<=R
    use=defaultdict(set);T=set();des={}
    for b,m in bonds:
        for (mm,r),(ls,d) in P.items():
            if mm!=m:continue
            for l in ls:
                s=shift(l,b);use[s].add((b,m,r))
                if inR(s):T.add((b,m))
            des[b,m,r]=shift(d,b)
    assert len(set(des.values()))==len(des) and all(use[d]=={k} for k,d in des.items())          # a designated link is on one path only
    N={d for (b,m,r),d in des.items() if (b,m) in T};core={(x,m) for x in rg(-3*(R+3),3*(R+4)) for m in range(4) if inR((x,m))}
    NN=N|core
    for b,m in bonds:                                                                           # bonds outside T: no link of any path in N
        if (b,m) not in T:assert all(shift(l,b) not in NN for (mm,r),(ls,d) in P.items() if mm==m for l in ls)
        e=list(b);e[m]+=1
        if dX(b)<=R or dX(tuple(e))<=R:assert (b,m) in T                                       # every bond with an endpoint in C_R is in T
    assert all(max(dX(cell(l[0])),dX(cell(end(l))))<=R+2 for l in NN)                            # endpoints in C_{R+2}
    pl=set()
    for x,m in NN:
        for a in range(4):
            if a!=m:
                for s in (0,-1):y=list(x);y[a]+=s;pl.add((tuple(y),min(a,m),max(a,m)))
    ok=0
    for x in rg(-3*(R+2),3*(R+3)):
        for a in range(4):
            for b in range(a+1,4):
                vs=[tuple(x[k]+(k==a)*i+(k==b)*j for k in range(4)) for i in (0,1) for j in (0,1)]
                if any(dX(cell(v))<=R for v in vs):ok+=1;assert (x,a,b) in pl                    # P(C_R) inside P(N_R)
    c=(2*(R+2)+1)**4*len(X)
    print("X=%d cells, R=%d: |T|=%d bonds, |N|=%d <= 648*%d, |P(N)|=%d <= 1944*%d; saturation, exterior bonds, endpoints, P(C_R) in P(N): all exact"%(len(X),R,len(T),len(NN),c,len(pl),c));assert len(NN)<=648*c and len(pl)<=1944*c
