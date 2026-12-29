# Certified bound D_3(2) < 1/200 for SU(2), averaged form. Exact rational arithmetic and mpmath intervals.
# Link (x,m) of the 4^3 torus has the number 3*(16 x1+4 x2+x3)+m. gauge-tree.txt lists 63 links that form a spanning tree.
import itertools,os,sys
from fractions import Fraction as Fr
import numpy as np
from mpmath import iv,mp,mpf,nstr,log
iv.dps=40;mp.dps=40
S=list(itertools.product(range(4),repeat=3));I={x:i for i,x in enumerate(S)}
sh=lambda x,m:tuple((x[j]+(j==m))%4 for j in range(3));link=lambda x,m:3*I[x]+m
H=os.path.dirname(os.path.abspath(__file__));T=[int(t) for t in open(os.path.join(H,'gauge-tree.txt')).read().split()]
def istree():
    p=list(range(64))
    def r(i):
        while p[i]!=i:i=p[i]
        return i
    for l in T:
        x=S[l//3];a,b=r(l//3),r(I[sh(x,l%3)])
        if a==b:return False
        p[a]=b
    return len(set(T))==63
free=[l for l in range(192) if l not in set(T)];pos={l:i for i,l in enumerate(free)}
nb=[[] for _ in free]
for x in S:
    for m in range(3):
        for n in range(m):
            p=[link(x,m),link(sh(x,m),n),link(sh(x,n),m),link(x,n)];assert len(set(p))==4
            for a in p:
                for b in p:
                    if a!=b and a in pos and b in pos:nb[pos[a]].append(pos[b])
def Sum(b):  # y>0 rational with (3-b N) y >= 1 exactly: then 3-bN is a nonsingular M-matrix and the entries of (3-bN)^{-1} add up to at most sum(y)
    n=len(free);A=3*np.eye(n)
    for i in range(n):
        for j in nb[i]:A[i,j]-=float(b)
    y=[Fr(int(round(v*10**9)),10**9) for v in np.linalg.solve(A,np.ones(n))*(1+1e-6)]
    assert min(y)>0 and all(3*y[i]-b*sum(y[j] for j in nb[i])>=1 for i in range(n));return sum(y)
def bound(b):
    u=b/4;c=[1,0,-1,0];G=Fr(0);ld=iv.mpf(0);F=lambda q:iv.mpf(q.numerator)/iv.mpf(q.denominator)
    for k in itertools.product(c,repeat=3):
        d=1-2*u*sum(k);assert d>0;G+=Fr(k[0])/d/64;ld-=2*iv.log(F(d))
    U=F(u);r=(1-iv.sqrt(1-20*U*U))/(10*U);P=F(G)-r/(1-6*U*r)
    B=F(b);ratio=iv.exp(ld-24*B**2+iv.mpf(17)/4*B**4);g=B*P*ratio;q=g*g*F(Sum(b));D=-2*iv.log(1-q);return mpf(P.b),mpf(ratio.b),mpf(g.b),mpf(q.b),mpf(D.b)
if __name__=='__main__':
    print('spanning tree:',istree(),' free links:',len(free))
    for s in('1/10','1/5','3/10','33/100','7/20','9/25','361/1000','362/1000'):
        b=Fr(s);P,R,g,q,D=bound(b);print('beta=%-6s g<=%s q<=%s D_3<=%s %s m0>=%s'%(float(b),nstr(g,5),nstr(q,5),nstr(D,5),'< 1/200' if D<mpf(1)/200 else 'no',nstr(log(1/(155*D))/2,4) if 155*D<1 else '-'))
