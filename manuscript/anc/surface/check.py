import numpy as np, itertools
from math import e,log,exp
from scipy.optimize import brentq
# (1) connected plaquette sets (common link) containing a fixed plaquette in Z^4, vs (20e)^(n-1); boundary support <= 3n+1
def links(p):
    x,m,n=p; a=list(x);a[m]+=1; b=list(x);b[n]+=1
    return ((x,m),(tuple(a),n),(tuple(b),m),(x,n))
def nb(p):
    out=set()
    for (x,m) in links(p):
        for n in range(4):
            if n==m: continue
            for s in (0,-1):
                y=list(x); y[n]+=s; out.add((tuple(y),min(m,n),max(m,n)))
    out.discard(p); return out
p0=((0,)*4,0,1); print("neighbours",len(nb(p0)))
cur={frozenset([p0])}
for n in range(1,5):
    ms=0
    for S in cur:
        ms=max(ms,len(set(l for p in S for l in links(p))))
    print("n",n,"count",len(cur),"bound %.3g"%((20*e)**(n-1)),"max links",ms,"<=",3*n+1)
    if n<4: cur={S|{q} for S in cur for p in S for q in nb(p) if q not in S}
# (2) area coefficient: lambda = log(1/zeta) - log(20e(N-1)) - h, h = min_k 3k - log x
def h(k):
    d=brentq(lambda d:d*(1+exp(d))-k,0,5); r=d*20*e/(6*exp(k)); return 3*k-log(r/(1+r))
ks=np.linspace(.01,2,4000); i=min(range(len(ks)),key=lambda i:h(ks[i])); print("kappa*",ks[i],"h",h(ks[i]),"total loss N=2",h(ks[i])+log(20*e),"zeta_c",exp(-h(ks[i])-log(20*e))); print("kappa=1/4: h",h(.25),"loss",h(.25)+log(20*e))
