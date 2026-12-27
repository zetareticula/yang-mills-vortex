# Centre exit theorem, exact check: Z2 variables on an open 3D box with ARBITRARY plaquette couplings |K_p|<=b
# (these are what the coset variables U leave behind). Loop = boundary of the 2x2 bottom face, area 4, length 8.
import numpy as np, itertools
from math import exp,log
dims=(3,3,2); S=list(itertools.product(*map(range,dims))); L={}
for s in S:
    for m in range(3):
        t=list(s); t[m]+=1
        if t[m]<dims[m]: L[(s,m)]=len(L)
def sh(s,m): t=list(s); t[m]+=1; return tuple(t)
P=[(L[s,m],L[sh(s,m),n],L[sh(s,n),m],L[s,n]) for s in S for m in range(3) for n in range(m+1,3) if (s,m) in L and (s,n) in L and (sh(s,m),n) in L and (sh(s,n),m) in L]
# gauge fixing by a spanning tree
par={s:s for s in S}
def f(x):
    while par[x]!=x: x=par[x]
    return x
free=[]
for (s,m),i in L.items():
    a,b=f(s),f(sh(s,m))
    if a==b: free.append(i)
    else: par[a]=b
n=len(free); print("links",len(L),"free",n,"plaquettes",len(P))
idx=np.arange(1<<n); sg=np.ones((len(L),1<<n),np.int8)
for j,i in enumerate(free): sg[i]=1-2*((idx>>j)&1)
pl=np.array([sg[a]*sg[b]*sg[c]*sg[d] for a,b,c,d in P]); C=np.ones(1<<n,int)
for x in range(2): C=C*sg[L[(x,0,0),0]]*sg[L[(x,2,0),0]]
for y in range(2): C=C*sg[L[(0,y,0),1]]*sg[L[(2,y,0),1]]
deg=max(sum(i in p for p in P) for i in range(len(L)))
rng=np.random.default_rng(1); worst=-9;cnt=0
for b in (1e-4,1e-3,3e-3,7e-3):
    ks=np.linspace(.01,3,600); best=max((k-(d:=deg*b*exp(4*k))*(1+exp(d)),k) for k in ks if deg*b*exp(4*k)<50)
    for t in range(200):
        K=rng.choice([-b,b],len(P)) if t%2 else rng.uniform(-b,b,len(P))
        if t==0: K[:]=b
        w=np.exp(K@pl); W=abs((w*C).sum()/w.sum()); cnt+=1
        if best[0]>0:
            bd=best[1]*8-2*best[0]*4; worst=max(worst,log(max(W,1e-300))-bd)
    print("b",b,"eta %.4f kappa %.3f"%best,"uniform W %.3e"%abs((np.exp(b*pl.sum(0))*C).sum()/np.exp(b*pl.sum(0)).sum()),"bound",exp(best[1]*8-8*best[0]) if best[0]>0 else None)
print("cases",cnt,"max log(W/bound)",worst)
from scipy.optimize import brentq
g=lambda k:brentq(lambda x:x*(1+exp(x))-k,0,5); k=max(np.linspace(.05,1,2000),key=lambda k:g(k)*exp(-4*k)); print("beta threshold (Wilson, d=4)",g(k)*exp(-4*k)/6,"kappa",k,"alpha_crit/N",1/(2*np.pi*g(k)*exp(-4*k)/6))
