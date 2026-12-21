# Rigorous (exact rational arithmetic) check: for kappa in [K1, 21],
#   max(1 - A^2 - 3A/kappa, A/kappa) < 16/(9 pi^2),  A = I_2/I_1,
# using A increasing in kappa (A' = Var Z > 0) on each grid cell.
from fractions import Fraction as F
from math import factorial
def I_bounds(nu,x,K=80):
    # I_nu(x) = sum_k (x/2)^(2k+nu)/(k!(k+nu)!) ; positive terms; tail bounded geometrically
    h=x/2; s=F(0); t=None
    for k in range(K):
        t=h**(2*k+nu)/(factorial(k)*factorial(k+nu)); s+=t
    ratio=h*h/((K)*(K+nu))      # ratio of consecutive terms for k>=K is <= this
    assert ratio<F(1,2)
    tail=t*ratio/(1-ratio)
    return s, s+tail
def A_bounds(x):
    l1,u1=I_bounds(1,x); l2,u2=I_bounds(2,x)
    return l2/u1, u2/l1
# lower bound of 16/(9 pi^2) using pi < 3.1416
target=F(16)/(9*F(31416,10000)**2)
step=F(1,50)
def check(K1,Kmax=F(21)):
    k=K1; Aprev=A_bounds(k)
    while k<Kmax:
        k2=k+step; Anext=A_bounds(k2)
        Alo=Aprev[0]; Ahi=Anext[1]           # A monotone increasing on [k,k2]
        var_hi=1-Alo*Alo-3*Alo/k2            # 1-A^2-3A/kappa is decreasing in A, increasing in kappa
        perp_hi=Ahi/k                        # A/kappa <= A(k2)/k
        if not (var_hi<target and perp_hi<target): return False,float(k)
        k,Aprev=k2,Anext
    return True,None
for K1 in [F(4)]:
    ok,where=check(K1)
    print('K1=',float(K1),'ok' if ok else 'fails at %.2f'%where)
print('target',float(target))
