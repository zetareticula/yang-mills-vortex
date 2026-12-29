import re
s=open('z2.py').read();s=s[:s.index('bad=0;cnt=0')]
exec(s)
import numpy as np
def D(K,n):
    e,o=spec(K,1.);r=np.abs(np.concatenate([e,o]));r=np.sort(r/r.max())[:-1];f=lambda n:np.log1p((r**n).sum());return 2*f(n)-f(2*n)
print('Z2 3D, 3x2: d log D/dK')
for n in(1,2,3):print(n,[ '%.2f:%.3f(D=%.3g)'%(K,(np.log(D(K+.01,n))-np.log(D(K-.01,n)))/.02,D(K,n)) for K in(.2,.5,.8,1.2,2.)])
