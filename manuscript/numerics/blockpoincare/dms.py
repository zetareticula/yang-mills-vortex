# Rigorous Demko-Moss-Smith decay for the constrained Gaussian with fluctuating links (L=3), via the
# local parametrization X = (I - R DQ) E w of ker DQ. All inputs below are proved bounds:
#   m >= min(1/c_L, xi/c_D)   (Theorems BP, BPdecay(i));  ||A_xi|| <= 24+16 xi;  ||R|| = sqrt(19);
#   ||DQ|| <= sqrt(max row sum * max col sum) (Schur, computed exactly here); sigma_min(TE) >= 1.
import itertools, numpy as np
from fractions import Fraction
from collections import defaultdict
L=3
def E(m,s=1): v=[0]*4; v[m]=s; return tuple(v)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def cell(x): return tuple(c//L for c in x)
def paths(mu,x0):
    tr=[n for n in range(4) if n!=mu]; out=[]
    for r in itertools.product((-1,0,1),repeat=3):
        if sum(map(abs,r))>2: continue
        mv=[(tr[i],r[i]) for i in range(3) if r[i]!=0]; x=x0; lk=[]
        def st(x,m,s):
            return ((x,m),add(x,E(m))) if s>0 else ((add(x,E(m,-1)),m),add(x,E(m,-1)))
        for m,s in mv: l,x=st(x,m,s); lk.append(l)
        start_line=x
        for k in range(L): l,x=st(x,mu,1); lk.append(l)
        for m,s in reversed(mv): l,x=st(x,m,-s); lk.append(l)
        out.append((lk,(add(start_line,E(mu)),mu)))   # designated link: k=1 interior link of the line
    return out
row=defaultdict(Fraction); col=defaultdict(Fraction); rT=0
for mu in range(4):
    for (lk,des) in paths(mu,(0,0,0,0)):
        for l in lk:
            row[mu]+=Fraction(1,19)
            # column sums by translation: key = link class mod L relative position
            col[(tuple(c%L for c in l[0]),l[1])]+=Fraction(1,19)
            rT=max(rT,max(abs(a-b) for a,b in zip(cell(l[0]),cell(des[0]))))
rmax=max(row.values()); cmax=max(col.values())
DQn=float((rmax*cmax))**0.5
print(f'Schur: max row {float(rmax):.3f}, max col {float(cmax):.3f}, ||DQ|| <= {DQn:.3f}; T range (cells, l_inf) = {rT}')
cL,cD=257.47,243.0
best=None
for xi in np.linspace(0.2,3,57):
    m=min(1/cL,xi/cD); M=(24+16*xi)*(1+19**0.5*DQn)**2
    k=M/m; q=(k**0.5-1)/(k**0.5+1); rH=2*rT+1
    a=-np.log(q)/rH
    if best is None or a>best[0]: best=(a,xi,m,M,k,rH)
a,xi,m,M,k,rH=best
C=(1+k**0.5)**2/(2*M)
print(f'best xi={xi:.3f}: m={m:.3e}, M={M:.3e}, kappa={k:.3e}, range r_H={rH} cells, rate alpha={a:.3e}/cell, prefactor {C:.3e}')
# KP-relevant weighted row sum (alpha'=alpha/2), l_inf shells in Z^4: (2n+1)^4-(2n-1)^4
TE2=(1+19**0.5*DQn)**2
R=sum(((2*n+1)**4-(2*n-1)**4)*C*TE2*np.exp(-(a/2)*max(n-2*rT,0)) for n in range(1,200000))
print(f'weighted row sum (alpha\'=alpha/2) <= {R:.3e}')
# same with the numerically observed inputs (not proved): transverse gap 1.0, Dirichlet gap 0.085, ||DQ|| ~ 1.74
for lab,mt,lD,dq in (('numerical inputs',1.0,0.0852,3.03**0.5),):
    bb=None
    for xi in np.linspace(0.5,30,119):
        m=min(mt,xi*lD); M=(24+16*xi)*(1+19**0.5*dq)**2; k=M/m; q=(k**0.5-1)/(k**0.5+1); al=-np.log(q)/(2*rT+1)
        if bb is None or al>bb[0]: bb=(al,xi,k)
    print(f'{lab}: best rate {bb[0]:.3e}/cell at xi={bb[1]:.2f}, kappa={bb[2]:.2e}')
