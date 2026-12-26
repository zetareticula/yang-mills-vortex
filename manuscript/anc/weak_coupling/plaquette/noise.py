"""One bond, SU(2): (1) V=Pi(mean of 19 Haar unitaries) is Haar and independent of w=V^-1 u; (2) Hessian identity for a toy local action, by quadrature over a fixed noise sample."""
import numpy as np
rng=np.random.default_rng(0); M=400000
def q(n): x=rng.normal(size=(M,n,4)); return x/np.linalg.norm(x,axis=-1,keepdims=True)
def mul(a,b): a0,b0=a[...,:1],b[...,:1];av,bv=a[...,1:],b[...,1:]; return np.concatenate([a0*b0-(av*bv).sum(-1,keepdims=True),a0*bv+b0*av+np.cross(av,bv)],-1)
inv=lambda a:a*np.array([1,-1,-1,-1])
u=q(19);A=u.mean(1);r=np.linalg.norm(A,axis=1,keepdims=True);V=A/r;w=mul(inv(V)[:,None],u)
print("Haar moments of V: E V_i V_j - delta/4 max",abs((V.T@V)/M-np.eye(4)/4).max()," E V0^4 -1/8",(V[:,0]**4).mean()-1/8,"  MC error ~",M**-.5)
f=[w[:,0,0],w[:,0,1]*w[:,1,1],r[:,0],w[:,2,3]**2]; g=[V[:,0],V[:,1]*V[:,2],V[:,0]**2,V[:,3]**3]
print("max |corr(f(w),g(V))|",max(abs(np.corrcoef(a,b)[0,1]) for a in f for b in g))
# toy action S=beta*sum_r |V w_r - B_r|^2/2-type coupling to fixed B_r ; noise sample fixed
W=w[:4000];B=q(19)[0];beta=3.
ex=lambda t,k:np.concatenate([[np.cos(t)],np.sin(t)*k]);k=np.array([1.,2,-1])/6**.5;V0=q(1)[0,0]
s=lambda t:-beta*(mul(np.broadcast_to(mul(ex(t,k),V0),W.shape),W)*B).sum((1,2))/4
S1=lambda t:-np.log(np.exp(-s(t)).mean());e=1e-3
s0,sp,sm=s(0),s(e),s(-e);p=np.exp(-s0);p/=p.sum();d=(sp-sm)/2/e;dd=(sp+sm-2*s0)/e**2
print("Hessian: direct",(S1(e)+S1(-e)-2*S1(0))/e**2," formula",(p*dd).sum()-((p*d*d).sum()-(p*d).sum()**2))
