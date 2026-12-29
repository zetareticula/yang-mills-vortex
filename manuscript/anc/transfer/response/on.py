# solvable asymptotically free test: 2D O(N) model, N->infinity, on tori. D/N = 2F(L x 2L)-F(2L x 2L), exact saddle point
import numpy as np
from math import *
from scipy.optimize import brentq
def ks(n):return 2-2*np.cos(2*pi*np.arange(n)/n)
def F(b,n,m):
    K=(ks(n)[:,None]+ks(m)[None]).ravel();V=n*m
    g=lambda t:np.mean(1/(K+exp(t)))-b
    M=exp(brentq(g,-45,10,xtol=1e-13));return V*b*M/2-.5*np.log(K+M).sum(),M,V*M/2   # value, mass^2, dF/dbeta (envelope)
def bofm(m): # infinite-volume gap equation
    from scipy.special import ellipk
    k=4/(4+m*m);return ellipk(k*k)*2/(pi*(4+m*m))
def D(b,L):
    A=F(b,L,2*L);B=F(b,2*L,2*L);return 2*A[0]-B[0],2*A[2]-B[2]
print('L, beta, y=m_inf*L, D/N, kappa=dlogD/dbeta, dlogD/dlog(size)=-kappa/(2 pi)')
for y in(.03,.3,1.,2.,3.,5.):
    for L in(8,32,128,512):
        b=bofm(y/L);d,dd=D(b,L);print('%4d %.4f %.2f %.5f %.3f %.3f'%(L,b,y,d,dd/d,dd/d/(2*pi)))
