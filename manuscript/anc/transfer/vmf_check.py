# von Mises-Fisher law exp(s a.u) on S^3.  Checks: spectral gap>=3, Var<=1/4, W1 influence <= 1/(2 sqrt3)
import numpy as np
from scipy.linalg import eigh
from numpy.polynomial.legendre import leggauss,Legendre
from numpy.polynomial import chebyshev as Ch
x,w=leggauss(400)
worst=[9,0,0]
for s in np.linspace(0,12,49):
    n=36; T=np.array([Ch.chebval(x,np.eye(n)[i]) for i in range(n)]); dT=np.array([Ch.chebval(x,Ch.chebder(np.eye(n)[i])) if i else 0*x for i in range(n)])
    r=np.exp(s*(x-1))*np.sqrt(1-x*x)*w; Z=r.sum()
    # radial sector: psi=k(t):  |grad|^2=(1-t^2)k'^2
    A=(dT*(r*(1-x*x)))@dT.T; M=(T*r)@T.T
    lr=eigh(A,M+1e-13*np.eye(n)*Z,eigvals_only=True)[1]
    # l=1 sector: psi=a_e k(t), E over the 2-sphere of e: a_e^2=(1-t^2)/3
    q=(1-x*x)/3
    # grad(a_e)=e-a_e a; |.|^2=1-a_e^2 ; grad a_e.grad t=-a_e t ; |grad t|^2=1-t^2
    A1=(T*(r*(1-q)))@T.T-(T*(r*q*x))@dT.T-(dT*(r*q*x))@T.T+(dT*(r*q*(1-x*x)))@dT.T
    M1=(T*(r*q))@T.T; l1=eigh(A1,M1+1e-13*np.eye(n)*Z,eigvals_only=True)[0]
    m=(r*x).sum()/Z; vu=(r*x*x).sum()/Z-m*m; ve=(r*q).sum()/Z
    worst[0]=min(worst[0],lr,l1); worst[1]=max(worst[1],vu,ve)
    # W1 derivative along u: int |dF/ds| dtheta
    th=np.linspace(0,np.pi,20001); d=np.exp(s*(np.cos(th)-1))*np.sin(th)**2; d/=d.sum()
    worst[2]=max(worst[2],np.abs(np.cumsum(d*(np.cos(th)-(d*np.cos(th)).sum()))).sum()*(th[1]-th[0]))
print('min gap %.6f (>=3)  max var %.6f (<=.25)  max radial W1 influence %.6f (<= %.6f)'%(*worst,1/(2*3**.5)))
