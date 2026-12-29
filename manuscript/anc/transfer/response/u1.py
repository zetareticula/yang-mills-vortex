# free Maxwell theory (compact gauge group, continuum) on spatial torus of side s, time s/2: 1+x exactly
import numpy as np
from math import *
M=14;n=np.arange(-M,M+1);r=np.sqrt((n[:,None,None]**2+n[None,:,None]**2+n[None,None,:]**2).ravel());r=r[(r>0)&(r<=M)]
osc=-2*np.log1p(-np.exp(-pi*r)).sum();th=lambda u:sum(exp(-u*k*k) for k in range(-400,401))
f=lambda e2:osc+3*log(th(e2/4))+3*log(th(pi*pi/e2))
print('photons only: log(1+x)=%.4f x=%.3f'%(osc,expm1(osc)))
g=np.exp(np.linspace(log(.05),log(800),4001));v=[f(t) for t in g];i=int(np.argmin(v));print('min over e^2: e^2=%.3f (2 pi=%.3f) x=%.3f'%(g[i],2*pi,expm1(v[i])))
for t in(1,2*pi,20,100):print('e2=%.2f x=%.4g'%(t,expm1(f(t))))
print('2log(1+1/90)=%.6f 1/45=%.6f'%(2*log1p(1/90),1/45),' twist bound at x=1/90: %.5f'%log((1+1/90)/(1-1/90)))
