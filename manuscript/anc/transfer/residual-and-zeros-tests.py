import os
HERE=os.path.dirname(os.path.abspath(__file__))
import math,cmath,numpy as np
exec(open(os.path.join(HERE,'finite-box-tests.py')).read().split("worst=0")[0])
# 1. exact residual identity, 2D Ising: log Z(L^2)-L^2 f = (1/4) sum 4^-h Theta(2^h L), and signs
bad=0;m=0
from numpy.polynomial.legendre import leggauss
for K in(.2,.3,.38,.42,.46,.6):
    for L in(2,3,4,6):
        s=sum(4.0**-h*(4*logZ(K,2**h*L,2**h*L)-logZ(K,2**(h+1)*L,2**(h+1)*L)) for h in range(5))/4
        # f from the ring: Onsager integral
        th=np.linspace(0,math.pi,200001);c=math.cosh(2*K)**2;sn=math.sinh(2*K)
        k=2*sn/c
        f=math.log(2*math.cosh(2*K))+np.trapezoid(np.log(.5*(1+np.sqrt(np.maximum(0,1-(k*np.sin(th))**2)))),th)/(2*math.pi)
        e=logZ(K,L,L)-L*L*f;m=max(m,abs(e-s));bad+=e<-1e-12
print('residual identity: max error %.1e (truncated at h=4), sign violations %d'%(m,bad))
# 2. massive gas in a box (time L, space (2L)^3), u=mL complex: D=2 sum_k atanh(exp(-sqrt(u^2+pi^2 k^2)))
k=np.arange(-40,41)**2
n2=np.zeros(3*1600+1);r=np.bincount(k,minlength=1601).astype(float)
c3=np.convolve(np.convolve(r,r),r);idx=np.nonzero(c3)[0][:1500];w=c3[idx]
def D(u):
    q=np.exp(-np.sqrt(u*u+math.pi**2*idx+0j));return 2*(w*np.arctanh(q)).sum()
def wind(B,al,R):
    # boundary of {Re u>B|u|^al, |u|<R}: angle phi(r)=acos(B r^(al-1))
    r0=B**(1/(1-al))*1.0000001;rs=np.exp(np.linspace(math.log(r0),math.log(R),6000));ph=np.arccos(np.minimum(1,B*rs**(al-1)))
    up=rs*np.exp(1j*ph);arc=R*np.exp(1j*np.linspace(-ph[-1],ph[-1],8000));path=np.concatenate([up[::-1].conj()[::1][::-1][:0],up.conj(),arc,up[::-1]])
    v=np.array([D(z) for z in path]);da=np.angle(v[1:]/v[:-1]);return da.sum()/(2*math.pi),abs(da).max(),np.log(abs(v)).max()
for B in(1.,1.5,2.,2.5,3.):
    print('B=%.1f alpha=.5: zeros %.3f (max phase step %.2f), max log|D| on boundary %.2f'%((B,)+wind(B,.5,40)))
