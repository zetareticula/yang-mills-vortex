import numpy as np
from math import *
P={}
for l in open('out.txt'):
    a=l.split()
    if a[0]=='4':P[int(a[1]),float(a[2])]=(float(a[3]),float(a[4]))
b=np.array(sorted({k[1] for k in P}));d=np.array([1536*(P[2,t][0]-P[4,t][0]) for t in b]);e=np.array([1536*hypot(P[2,t][1],P[4,t][1]) for t in b])
S=dict(zip((1.,1.2,1.4,1.6),(1.1807,1.1119,1.0373,.9631)));s=lambda x:np.interp(x,sorted(S),[S[k] for k in sorted(S)])
# fit dD/dbeta = A beta^n, D = A beta^{n+1}/(n+1)
def fit(d):
    best=(9e99,);
    for n in np.arange(4,20,.05):
        f=(b/1.3)**n;A=(d*f/e**2).sum()/(f*f/e**2).sum();c=(((d-A*f)/e)**2).sum()
        if c<best[0]:best=(c,n,A)
    return best
c,n,A=fit(d);print('dD/dbeta:',[ '%.1f:%.3f(%.3f)'%(x,y,z) for x,y,z in zip(b,d,e)]);print('fit n=%.2f A=%.3f chi2=%.1f/4'%(n,A,c))
D=lambda x,n,A:A*1.3/(n+1)*(x/1.3)**(n+1)
r=np.random.default_rng(1);F=[fit(d+e*r.normal(size=len(b))) for _ in range(300)]
for x in(1.,1.1,1.2,1.25,1.3,1.4,1.5):
    v=[D(x,f[1],f[2]) for f in F];print('beta=%.2f D=%.4f(%.4f) margin=%.4f  a sqrt(sigma)=%.3f  L a sqrt(sigma)=%.2f'%(x,D(x,n,A),np.std(v),1/45-D(x,n,A),s(x),2*s(x)))
bs=[1.3*((f[1]+1)/(45*1.3*f[2]))**(1/(f[1]+1)) for f in F];x=1.3*((n+1)/(45*1.3*A))**(1/(n+1));print('threshold beta=%.3f(%.3f) L_* sqrt(sigma)=%.2f'%(x,np.std(bs),2*s(x)))
# loss of the one-sided bound: S = Wilson(1.2), S_k = Wilson(1.3), Delta = -0.1*sum P (+const)
p1=[P[2,t][0] for t in(1.1,1.2,1.3)];slope=(p1[2]-p1[1])/.1
logM=768*(np.trapezoid([p1[1],p1[2]],dx=.1));E=2*logM-.1*1536*P[4,1.2][0];print('1.2->1.3: true change of D=%.4f ; one-sided error E=%.3f ; fluctuation part=%.3f mean mismatch=%.4f'%(D(1.3,n,A)-D(1.2,n,A),E,2*(logM-76.8*p1[1]),.1*1536*(p1[1]-P[4,1.2][0])))
