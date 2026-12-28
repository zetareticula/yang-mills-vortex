# Lattice Maxwell field in d=4, source J = d^* 1_p (one plaquette). Coercivity on the response direction v = H^+ J, against the decay of <J, H^+ J_x>.
import numpy as np
for L in(8,16,24,32):
    k=2*np.pi*np.arange(L)/L;s=4*np.sin(k/2)**2;K=s[:,None,None,None]+s[None,:,None,None]+s[None,None,:,None]+s[None,None,None,:];K[0,0,0,0]=np.inf
    J2=s[:,None,None,None]+s[None,:,None,None];a=(J2/K);b=(J2/K**2).mean();g=np.fft.ifftn(np.where(np.isfinite(K),a,0)).real
    x=np.arange(1,L//2);c=g[0,0,x,0]
    print('L=%d  c_* on one response direction %.4f   least transverse eigenvalue %.4f   |x|^4 * covariance at |x|=2..6:'%(L,a.mean()/b,s[1]),np.round(c[1:6]*x[1:6].astype(float)**4,4))
