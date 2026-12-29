# free lattice gluons, 3 colours x 2 polarisations, nonzero momenta on (2L)^3, time L (and subtraction of time 8L as in the runs)
import numpy as np
def G(L,n):
    k=2*np.pi*np.arange(2*L)/(2*L);s=np.sin(k/2)**2;S=(s[:,None,None]+s[None,:,None]+s[None,None,:]).ravel()[1:]
    e=2*np.arcsinh(np.sqrt(S));return -6*np.log1p(-np.exp(-n*e)).sum()
for L in(2,3,4,6,8,12,24,48):print(L,'G_free=%.3f'%(G(L,L)-G(L,8*L)/8))
