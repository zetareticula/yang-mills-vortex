# Section 20.62: a rank-one projector p in a flat twisted SU(N) bundle on T^2 with 't Hooft flux d (clock and shift).
# exact: (1/2pi) * total Berry flux = c1 - d/N, never 0; energy (1/2) int |grad p|^2 >= 2 pi/N, attained for d=1
import numpy as np
rng=np.random.default_rng(1)
def setup(N,d):
    w=np.exp(2j*np.pi/N);return np.diag(w**(np.arange(N)*d)),np.roll(np.eye(N),1,axis=0).astype(complex)
def nb(e,A,B):
    r=np.roll(e,-1,0);r[-1]=r[-1]@A.T;l=np.roll(e,1,0);l[0]=l[0]@A.conj()
    u=np.roll(e,-1,1);u[:,-1]=u[:,-1]@B.T;dn=np.roll(e,1,1);dn[:,0]=dn[:,0]@B.conj();return r,l,u,dn
def flux(e,A,B):
    r,l,u,dn=nb(e,A,B);ur=np.roll(r,-1,1);ur[:,-1]=r[:,0]@B.T  # path x->x+1->x+1+2 ; compare with x->x+2->x+2+1
    ip=lambda a,b:(a.conj()*b).sum(-1)
    return np.angle(ip(e,r)*ip(r,ur)*ip(ur,u)*ip(u,e)).sum()/(2*np.pi)
for N in(2,3,4):
    for d in range(1,N):
        A,B=setup(N,d);L=24;best=9e9;fr=set()
        for trial in range(6):
            e=rng.normal(size=(L,L,N))+1j*rng.normal(size=(L,L,N));e/=np.linalg.norm(e,axis=-1,keepdims=True)
            for it in range(1500):
                for par in(0,1):
                    M=sum(np.einsum('xyi,xyj->xyij',q,q.conj()) for q in nb(e,A,B));v=np.linalg.eigh(M)[1][...,-1]
                    ix=np.add.outer(np.arange(L),np.arange(L))%2==par;e[ix]=v[ix]
                if it in(3,20): fr.add(round((flux(e,A,B)%1),6))
            r,l,u,dn=nb(e,A,B);E=((1-abs((e.conj()*r).sum(-1))**2)+(1-abs((e.conj()*u).sum(-1))**2)).sum();best=min(best,E)
        print(f"N {N} d {d}: flux mod 1 {sorted(fr)}  min energy {best:.4f}  bound 2pi/N = {2*np.pi/N:.4f}  2pi dist(d/N,Z) = {2*np.pi*min(d%N,N-d%N)/N:.4f}")
