# Tests for the entropy-gap balance (Section 20.59)
from math import *
import numpy as np
c=exp(1/45)-1;X=c/(1+sqrt(1-c*c));q=exp(-1/45);s=sqrt(2*q-1)
print('q=%.6f  -log X=%.4f  b_gap=%.4f  1/X=%.2f  X*45=%.5f  log(43/.5057)=%.4f'%(q,-log(X),log((q+s)/(1-q)),1/X,X*45,log(43/.5057)))
for m in range(0,9):
    d=(43/45)**(2**m)/43;cc=expm1(d);x=cc/(1+sqrt(1-cc*cc));print(m,'b>=%.3f'%-log(x),' bound %.3f'%(4.443+log(45/43)*2**m),' lattice-animal constant beaten: %.3g'%(1/x))
# free massless scalar on (2n)^3 x time n without the zero mode: excited weight at fixed shape as the lattice is refined
def L(n):
    k=2*np.sin(pi*np.arange(2*n)/(2*n));w=(k[:,None,None]**2+k[None,:,None]**2+k[None,None,:]**2).ravel()
    w=np.sort(w)[1:];E=2*np.arcsinh(np.sqrt(w)/2);return -np.log(-np.expm1(-n*E)).sum(),len(E)
for n in(2,4,8,16,32,48):print('n=%d modes=%d log(1+x)=%.5f'%(n,L(n)[1],L(n)[0]))
# random spectra: bounds for E_1 by the effective multiplicity
r=np.random.default_rng(2);bad=0
for _ in range(5000):
    l=np.sort(r.random(r.integers(1,30))**r.integers(1,9))[::-1];x1=l.sum();x2=(l**2).sum();g=x1*x1/x2;E=-log(l[0])
    bad+=not(log(1/x1)-1e-12<=E<=log(1/x1)+log(g)+1e-12 and 1-1e-12<=g<=len(l)+1e-9)
print('violations',bad)
