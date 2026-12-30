"""Guards Lemma 'Positivity and shifts' (Section 20.70) in the 2-d Ising model on a circle of 5m sites,
time m, shift 2m. Exact numerics on a small system; it proves nothing."""
import numpy as np
m=2;c=5*m;S=1-2*((np.arange(2**c)[:,None]>>np.arange(c))&1);bad=0
perm=(((np.roll(S,2*m,axis=1)==-1)*(1<<np.arange(c))).sum(1))
for b in (.1,.2,.3,.4,.5,.7):
    V=np.exp(b/2*(S*np.roll(S,1,1)).sum(1));T=V[:,None]*np.exp(b*(S@S.T))*V[None]
    w=np.linalg.eigvalsh(T)[::-1];x=lambda n:((w[1:]/w[0])**n).sum()
    T2=T@T;ZU=T2[np.arange(2**c),perm].sum();Z=np.trace(T2)
    O=S[:,0]*S[:,2]                       # one time slice, t=0
    mU=(O*T2[np.arange(2**c),perm]).sum()/ZU;m1=(O*np.diag(T2)).sum()/Z
    ok=[w[-1]>-1e-9*w[0],ZU<=Z*(1+1e-12),ZU>=w[0]**m*(1-x(m))*(1-1e-12),x(m)>=1 or abs(mU-m1)<=4*x(m)/(1-x(m))+1e-12,1+x(m)<=Z**2/(w**(2*m)).sum()+1e-9]
    bad+=ok.count(False);print(b,'x=%.3g'%x(m),'means %.6f %.6f'%(mU,m1),ok)
print('violations',bad)
