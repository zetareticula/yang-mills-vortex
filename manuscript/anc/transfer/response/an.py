import numpy as np
from math import *
P={}
for l in open('out.txt'):
    a=l.split();P[int(a[0])//2,int(a[1]),float(a[2])]=(float(a[3]),float(a[4]))
from collections import defaultdict
for L in(2,3,4):
    bs=sorted(b for (l,n,b) in P if l==L and n==L and (L,8*L,b) in P)
    if len(bs)<3:continue
    b=np.array(bs);d=np.array([48*L**4*(P[L,L,t][0]-P[L,8*L,t][0]) for t in bs]);e=np.array([48*L**4*hypot(P[L,L,t][1],P[L,8*L,t][1]) for t in bs])
    # G=log(1+x)(-1/8 log(1+x_8L)); start: exponential tail from first two significant points
    i=[k for k in range(len(b)) if d[k]>4*e[k]]
    if not i:print(L,'no signal',d,e);continue
    i=i[0];sl=8. if L==2 else 12. if L==3 else 16.
    print('L=%d start beta %.1f (tail slope guess %g)'%(L,b[i],sl));G=d[i]/sl;ve=(e[i]/sl)**2
    for k in range(i,len(b)):
        if k>i:
            h=b[k]-b[k-1];G+=h*(d[k]-d[k-1])/log(d[k]/d[k-1]) if d[k]>0 and d[k-1]>0 and abs(d[k]/d[k-1]-1)>1e-6 else h*(d[k]+d[k-1])/2;ve+=(h*e[k])**2/2+(h*e[k-1])**2/2
        x=expm1(G);r=d[k]*(1+x)/x if x>0 else nan
        print('  b=%.1f dG/db=%.3f(%.3f) G=%.4f(%.4f) x=%.4f  rate dlogx/db=%.2f(%.2f)'%(b[k],d[k],e[k],G,sqrt(ve),x,r,e[k]*(1+x)/x))
