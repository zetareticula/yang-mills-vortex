# Exact 2D check of (QL_R): oscillation in the block holonomy V of E[sigma_p | V],
# where V = product of n=(l/a)^2 i.i.d. plaquettes (2D, free b.c., axial gauge).
# Trajectory: beta = lam * n (fixed physical coupling, block side l=1). Z(a) = lam*n^2.
import numpy as np
from scipy.special import ive
def u1(lam, n, K=4000):
    b=lam*n; k=np.arange(-K,K+1)
    c=ive(np.abs(k),b)/ive(0,b)                     # I_k/I_0
    d=0.5*(ive(np.abs(k-1),b)+ive(np.abs(k+1),b))/ive(0,b)  # E[cos th e^{-ik th}]
    phi=np.linspace(-np.pi,np.pi,721)
    E=np.exp(1j*np.outer(phi,k))
    p=(E@(c**n)).real; q=(E@(d*c**(n-1))).real
    f=1-q/p
    return f.max()-f.min()
def su2(lam, n, J=1500):
    # class functions on theta in [0,pi]; U=diag(e^{i th},e^{-i th}); chi_j = sin((2j+1)th)/sin th
    b=lam*n; m=np.arange(1,2*J+2)                # m = 2j+1 = dim
    # e^{b cos th} = sum_m a_m chi_m, a_m = m * I_m(b)/(b/2)?? use normalized t_m = I_m(b)/I_1(b)
    t=ive(m,b)/ive(1,b)                          # t_1=1
    th=np.linspace(1e-4,np.pi-1e-4,601)
    chi=np.sin(np.outer(th,m))/np.sin(th)[:,None]
    # f^{*n}(V) ∝ sum_m m t_m^n chi_m(V)
    p=chi@(m*t**n)
    # sigma = 1 - chi_2/2 ; chi_2 chi_m = chi_{m-1}+chi_{m+1}; f*chi_2 has t'_m=(m-1)/m t_{m-1}+(m+1)/m t_{m+1} (per-dim normalized)
    tp=np.zeros_like(t); tm1=np.concatenate([[0],t[:-1]]); tp1=np.concatenate([t[1:],[0]])
    # coefficient of chi_m in f*chi_2 (with f = sum m t_m chi_m): (m-1)t_{m-1}+(m+1)t_{m+1}
    g=(m-1)*tm1+(m+1)*tp1                        # a'_m
    # convolution of (f chi_2) with f^{*(n-1)}: coeff_m = a'_m * (m t_m^{n-1}) / m
    q=chi@(g*t**(n-1))
    f=1-0.5*q/p
    return f.max()-f.min()
for lam in [1.0,0.25]:
    print("lam",lam)
    for n in [4,16,64,256,1024]:
        o1=u1(lam,n); o2=su2(lam,n)
        print(f"  n=(l/a)^2={n:5d}  U(1): osc={o1:.3e} osc*n^2={o1*n*n:8.4f} Z*osc={lam*n*n*o1:8.4f} | SU(2): osc={o2:.3e} osc*n^2={o2*n*n:8.4f}")
