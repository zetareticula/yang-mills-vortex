# Exact check: SU(2), D_3(beta;2) <= 1/45 for 0 <= beta <= 0.428 (averaged bound). Standard library only; every decision uses fractions.
import json,sys,os
from fractions import Fraction as Q
from math import isqrt,log
c=json.load(open(sys.argv[1] if len(sys.argv)>1 else os.path.join(os.path.dirname(os.path.abspath(__file__)),'certificate-averaged.json')));ok=True
def check(n,v):
    global ok;ok&=bool(v);print(('ok    ' if v else 'FAIL  ')+n)
S=10**40
up=lambda q:Q(-((-q.numerator*S)//q.denominator),S)
dn=lambda q:Q((q.numerator*S)//q.denominator,S)
def root(q,u):n=isqrt(q.numerator*S*S//q.denominator);return Q(n+(2 if u else 0),S)
def pw(q,n,r):
    o=Q(1)
    for _ in range(n):o=r(o*q)
    return o
def bes(n,x,u,m=30): # I_n(x), 0<x<=2: series; tail < last term
    t=Q(1)
    for k in range(1,n+1):t=t*(x/2)/k
    s=t
    for k in range(1,m):t=t*(x*x/4)/(k*(k+n));s+=t
    return s+(t if u else 0)
def expu(x,n=60):
    t=s=Q(1)
    for k in range(1,n):t=t*x/k;s+=t
    return s+t   # 0<=x<=8: tail < last term
ends=lambda l:(l//3,(l//3)-[16,4,1][l%3]*((l//3)//[16,4,1][l%3]%4)+[16,4,1][l%3]*(((l//3)//[16,4,1][l%3]+1)%4))
T,F=c['tree_links'],c['free_links'];check('63 tree and 129 free links partition the 192 links',len(T)==63 and len(F)==129 and sorted(T+F)==list(range(192)))
seen={0};g=1
while g:
    g=0
    for l in T:
        x,y=ends(l)
        if (x in seen)!=(y in seen):seen|={x,y};g=1
check('spanning tree',len(seen)==64);pos={l:i for i,l in enumerate(F)};nb=[[] for _ in F];pl=[]
for x in range(64):
    for m in range(3):
        for n in range(m):
            p=[3*x+m,3*x+n,3*ends(3*x+m)[1]+n,3*ends(3*x+n)[1]+m];pl.append(frozenset(p))
            for a in p:
                for d in p:
                    if a!=d and a in pos and d in pos:nb[pos[a]].append(pos[d])
check('N in the file equals the rebuilt one',all(sorted(nb[i])==sorted(c['N_rows_neighbours'][i]) for i in range(129)))
lam=Q(*c['lambda']);v=c['v_numerators'];check('v > 0 and N v <= lambda v, lambda = %.5f'%lam,min(v)>0 and all(sum(v[j] for j in nb[i])<=lam*v[i] for i in range(129)))
E3=[a+b+d for a in(1,0,-1,0) for b in(1,0,-1,0) for d in(1,0,-1,0)]
def bound(b):
    u=b/4;w=1+6*u*u;vv=u*u/w
    H=sum((Q(2*e*e,3)-1)/(1-4*vv*e*e) for e in E3)/64                 # H_xy/v - H_xx
    s=root(1-20*vv,True);Tr=5/(2+3*s)*(1-s)/(1+s);dP=u/w*(H-Tr)
    det=Q(1)
    for e in E3:det=dn(det*(1-u*u*(4*e*e-6)))
    h=up(expu(24*b*b)/det)/pw(dn(2*bes(1,b,False)/b),192,dn)           # e^{24b^2} det(1-u^2 A2)^{-2} / c0^192; det runs over 64 modes = (32 even modes)^2
    B=up(dP*h);rho=root(b*b*lam*lam/12,True);q=up(129*(b*B)**2/(3*(1-rho)));return B,rho,q,2*q/(1-q)
b=Q(*c['beta']);B,rho,q,D=bound(b);print('      B <= %.6f, rho <= %.5f, q <= %.6f, D_3 <= %.6f (1/45 = %.6f)'%(B,rho,q,D,1/45));check('rho < 1 and D_3 <= 1/45',rho<1 and D<=Q(1,45))
print('table:');[print('      beta %.3f  D_3 <= %.3g  m_0 >= %.3f'%(float(z),bound(z)[3],.5*log(1/(43*bound(z)[3])))) for z in(Q(1,10),Q(1,5),Q(3,10),Q(7,20),Q(2,5),Q(41,100),Q(21,50),Q(428,1000))]
# independent short route, no gradient: q <= tanh^2(log(M/m)/2)
def short(b):
    t=6*b*b;P=dP=Q(0);a=Q(1)
    for k in range(25):
        P+=a*t**k;dP+=(k*a*t**(k-1) if k else 0);a=a/(4*(k+1)*(k+2))
    P=up(P+Q(1,10**30));g=up(2*b*b*(dP+Q(1,10**30))/dn(P-Q(2,10**30)));det=Q(1)
    for e in E3:det=dn(det*(1-g/4*(4*e*e-6)))
    M=up(pw(P,32,up)/det);y=24*b*b-Q(17,4)*b**4;t=s=Q(1)
    for k in range(1,40):t=t*y/k;s+=t
    k=M/s;q=((k-1)/(k+1))**2;return 2*q/(1-q)
z=Q(38,100);check('short route: D_3 <= %.5f <= 1/45 at beta = 0.38'%short(z),short(z)<=Q(1,45))
print('PASS' if ok else 'FAIL');sys.exit(not ok)
