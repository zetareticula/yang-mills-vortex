# Section 20.65, guard against slips: free gauge field, smeared field strength X(h), h_mn with |Fourier transform|^2 = c_mn^2 exp(-p.B.p), B not isotropic
# V_a on Z^4 a, on the lattices turned by M and by M^T (spacing a/sqrt5), and the continuum value
import numpy as np
rng=np.random.default_rng(3);c=rng.normal(size=(4,4));c=c-c.T
r=np.array([[2,-1],[1,2]])/5**.5;R=np.block([[r,np.zeros((2,2))],[np.zeros((2,2)),r]])
P=5.6;n=56;q=(np.arange(n)+.5)*2*P/n-P;p=np.stack(np.meshgrid(q,q,q,q,indexing='ij'));A=rng.normal(size=(4,4));B0=np.eye(4)*.8+A@A.T*.35;dv=(2*P/n)**4
def V(Q,a):
    c1=Q@c@Q.T;B=Q@B0@Q.T;w=np.exp(-np.einsum('i...,ij,j...->...',p,B,p))*dv
    ph=p if a==0 else np.where(abs(p)*a<=np.pi,2*np.sin(a*p/2)/a,0.);ok=1 if a==0 else (abs(p)*a<=np.pi).all(0)
    j=np.einsum('m...,mn->n...',ph,c1);return (ok*w*(j**2).sum(0)/(ph**2).sum(0)).sum()
I=np.eye(4);v0=V(I,0);print("rotation invariance of the continuum value:",V(R,0)/v0-1)
for a in(.5,.25,.125):
    d=[V(I,a)/v0-1,V(R,a/5**.5)/v0-1,V(R.T,a/5**.5)/v0-1];print("a",a,"rel. error Z^4, M, M^T:",*["%.2e"%x for x in d]," /a^2:",*["%.4f"%(x/a/a) for x in d])
