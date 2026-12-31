"""Check: S constant on the gauge curve; Hess S(v,v) = <D,[X,uYu^-1]> can be negative at a small nonflat field. SU(2), one free link with staple sum A."""
import numpy as np
rng=np.random.default_rng(5);s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
al=lambda v:sum(1j*a*b/2 for a,b in zip(v,s))
def ex(M):
    w,V=np.linalg.eigh(-1j*M);return V@np.diag(np.exp(1j*w))@V.conj().T
g=lambda e:ex(al(e*rng.standard_normal(3)))
u=g(.3);St=[(g(.3),g(.3),g(.3)) for _ in range(6)]   # plaquette = u a b c, a at z+mu side, c at z side
S=lambda u,St:sum(1-.5*np.trace(u@a@b@c).real for a,b,c in St)
D=np.array([(S(ex(al(1e-5*e))@u,St)-S(ex(al(-1e-5*e))@u,St))/2e-5 for e in np.eye(3)])
ip=lambda A,B:-2*np.trace(A@B).real   # orthonormal basis al(e_i)
best=0
for _ in range(200):
    X,Y=al(rng.standard_normal(3)),al(rng.standard_normal(3));K=u@Y@u.conj().T;C=X@K-K@X
    pred=ip(al(D),C)
    if pred>0: X=-X;pred=-pred
    # geodesic with same velocity: link u: exp(t(X-uYu^-1))u ; neighbours a->e^{tY}a, c->c e^{-tX}
    f=lambda t:S(ex(t*(X-K))@u,[(ex(t*Y)@a,b,c@ex(-t*X)) for a,b,c in St])
    h=1e-4;num=(f(h)-2*f(0)+f(-h))/h**2
    assert abs(num-pred)<1e-4*(1+abs(pred)),(num,pred);best=min(best,num)
print("identity holds in 200 cases; most negative Hess(v,v): %.4f ; |gradient at e| %.4f"%(best,np.linalg.norm(D)))
