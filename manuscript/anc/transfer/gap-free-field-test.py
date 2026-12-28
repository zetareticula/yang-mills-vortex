# free lattice field in 4D: D(n;sides)=2 sum_k atanh(e^{-n w(k)}), 2 sinh(w/2)=sqrt(m^2+4 sum sin^2(k/2)). K = D(L; 2L,L,L)/D(L; L,L,L). Massless: zero mode removed.
import numpy as np
def D(n,s,m):
    k=[4*np.sin(np.pi*np.arange(x)/x)**2 for x in s];q=m*m+k[0][:,None,None]+k[1][None,:,None]+k[2][None,None,:]
    if m==0:q[0,0,0]=np.inf
    return 2*np.arctanh(np.exp(-n*2*np.arcsinh(np.sqrt(q)/2))).sum()
L=16
for mL in(0,.5,1,2,4,6,8,10):
    a=D(L,(L,L,L),mL/L);print('mL %.1f D(L)=%.3e K=%.4f  D(2L box)/D(L box)=%.3f'%(mL,a,D(L,(2*L,L,L),mL/L)/a,D(2*L,(2*L,)*3,mL/L)/a))
f=lambda d:2*np.expm1(8*d)**2
print('one-box map at 1/150:',f(1/150),1/150,' constant',2*(np.expm1(8/150)*150)**2, 'e^D-1 over D at 1/150',np.expm1(1/150)*150)
