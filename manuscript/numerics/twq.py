import sys,json,numpy as np
from twist import run
# usage: twq.py beta:L:part:nparts:nmeas [...]
x,w=np.polynomial.legendre.leggauss(10); lams=(x+1)/2
for spec in sys.argv[1:]:
    b,L,p,n,nm=spec.split(':'); b=float(b);L=int(L);p=int(p);n=int(n);nm=int(nm)
    mine=[l for i,l in enumerate(lams) if i%n==p]
    res=run(b,L,mine,2000,500,nm)
    json.dump(res,open(f"tf_{b}_{L}_{p}of{n}.json","w"))
