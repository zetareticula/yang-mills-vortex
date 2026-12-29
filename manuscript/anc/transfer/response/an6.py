import numpy as np
from math import *
P={}
for f in('out.txt','outA.txt','outB.txt'):
    for l in open(f):
        a=l.split();P[int(a[0])//2,int(a[1]),float(a[2])]=(float(a[3]),float(a[4]))
def row(L,b):
    p,q=P[L,L,b],P[L,8*L,b];return 48*L**4*(p[0]-q[0]),48*L**4*hypot(p[1],q[1])
print('fixed L=2: beta, dG/dbeta, beta*dG/dbeta')
for b in(2.6,4.,8.,16.,32.):d,e=row(2,b);print(b,'%.4f(%.4f)  %.3f(%.3f)'%(d,e,b*d,b*e))
C={}
for L,start,sl in((3,2.1,12.),(4,2.3,16.),(6,2.4,20.)):
    bs=sorted(b for(l,n,b)in P if l==L and n==L and b>=start);r=np.random.default_rng(0);S=[]
    for t in range(4000):
        d=[max(row(L,b)[0]+(r.normal()*row(L,b)[1] if t else 0),.05) for b in bs];G=[d[0]/(sl*(r.uniform(.6,1.6) if t else 1))]
        for k in range(1,len(bs)):
            h=bs[k]-bs[k-1];G.append(G[-1]+(h*(d[k]-d[k-1])/log(d[k]/d[k-1]) if abs(d[k]/d[k-1]-1)>1e-6 else h*d[k]))
        S.append([(g,x/(1-exp(-g))) for g,x in zip(G,d)])
    S=np.array(S);C[L]=(S[0],S[1:].std(0));print('L=%d'%L)
    for k,b in enumerate(bs):print('  %.2f G=%.2f(%.2f) x=%.3g rate=%.2f(%.2f)'%(b,S[0,k,0],S[1:,k,0].std(),expm1(S[0,k,0]),S[0,k,1],S[1:,k,1].std()))
print('same x: rate interpolated in G=log(1+x)')
for G in(1.2,2.,3.,4.,5.,5.6):
    print('G=%.1f x=%.0f'%(G,expm1(G)),' '.join('L=%d: %.1f'%(L,np.interp(G,C[L][0][:,0],C[L][0][:,1])) for L in C if C[L][0][-1,0]>=G))
