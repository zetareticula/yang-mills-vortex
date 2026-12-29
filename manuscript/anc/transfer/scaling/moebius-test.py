# Tests for Proposition 20.326: Moebius inversion over multiples of the box, free bosons, and the constants
from math import *
def mu(n):
    r=1;p=2
    while n>1:
        if n%p==0:
            n//=p
            if n%p==0:return 0
            r=-r
        p+=1
    return r
M=[0]+[mu(n) for n in range(1,200)]
E=[4.3,4.3,4.9,5.5,6.1,6.1]                      # one-particle energies of a free boson model
L=lambda n:-sum(log1p(-exp(-n*e)) for e in E)
z=lambda L,n:sum(M[w]/w*L(w*n) for w in range(1,150//n))
print('free bosons: max error of z(n)=sum exp(-nE):',max(abs(z(L,n)-sum(exp(-n*e) for e in E)) for n in range(1,6)))
print('inversion error:',max(abs(sum(z(L,w*n)/w for w in range(1,20))-L(n)) for n in(1,2,3)))
c=exp(1/45)-1;X=c/(1+sqrt(1-c*c))
print('x<=',X,' z(1) in [%.6f, %.6f]'%(1/90-X**2/2-X**3/3-X**5,log(1+X)+X**6))
# a finite spectrum that is not free: one excited level only
F=lambda n:log(1+exp(-4.5*n))
v=[z(F,n) for n in range(1,5)];print('single level: z =',['%.3e'%a for a in v],' z1 z3 - z2^2 = %.2e'%(v[0]*v[2]-v[1]**2))
