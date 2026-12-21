# Monte Carlo (SU(2)): conditional expectation E[ prod_{p in T} chi(U_p) | Q = W ] for a set T of fine plaquettes,
# sampled exactly: g ~ Haar^{19}, V=Pi(avg g), g' = W V^{-1} g (then Pi(avg g')=W), private link u = P^{-1} g' Q^{-1},
# non-private links iid Haar.
import numpy as np, sys, itertools
from exact19 import *
rng=np.random.default_rng(int(sys.argv[1]) if len(sys.argv)>1 else 1)
def haar(M):
    q=rng.normal(size=(M,4)); q/=np.linalg.norm(q,axis=1,keepdims=True)
    a=q[:,0]+1j*q[:,3]; b=q[:,2]+1j*q[:,1]
    U=np.empty((M,2,2),complex); U[:,0,0]=a; U[:,0,1]=b; U[:,1,0]=-b.conj(); U[:,1,1]=a.conj(); return U
def dag(U): return np.conj(np.swapaxes(U,1,2))
def mm(*Ms):
    out=Ms[0]
    for X in Ms[1:]: out=np.einsum('mij,mjk->mik',out,X)
    return out
def pol(A):  # SU(2): A = quaternion-like, V=A/sqrt(det A)
    d=np.sqrt(np.abs(A[:,0,0]*A[:,1,1]-A[:,0,1]*A[:,1,0]))
    return A/d[:,None,None]
def path_signed(x0,mu,r):
    tr=[n for n in range(4) if n!=mu]; mv=[(n,r[n]) for n in tr if r[n]!=0]
    x=x0; out=[]
    def st(x,m,s):
        if s>0: return ((x,m),+1,add(x,E(m)))
        y=add(x,E(m,-1)); return ((y,m),-1,y)
    for m,s in mv: l,sg,x=st(x,m,s); out.append((l,sg))
    for k in range(3): l,sg,x=st(x,mu,1); out.append((l,sg))
    for m,s in reversed(mv): l,sg,x=st(x,m,-s); out.append((l,sg))
    return out
class Sampler:
    def __init__(self,M,Wb):
        self.M=M; self.Wb=Wb; self.links={}; self.g={}
    def link(self,l):
        if l not in self.links: self.links[l]=haar(self.M)
        return self.links[l]
    def bond_g(self,bd):
        if bd in self.g: return self.g[bd]
        x0,mu=bd
        # 19 r's
        rs=[]
        tr=[n for n in range(4) if n!=mu]
        for t in itertools.product((-1,0,1),repeat=3):
            if sum(map(abs,t))<=2: rs.append({tr[i]:t[i] for i in range(3)})
        gs=[haar(self.M) for _ in rs]
        A=sum(gs)/19.0; V=pol(A)
        h=mm(self.Wb[bd], dag(V))        # W V^{-1}
        gs=[mm(h,g) for g in gs]
        self.g[bd]=(rs,gs); return self.g[bd]
    def u(self,y,mu):
        x0,r=owner(y,mu); bd=(x0,mu); rs,gs=self.bond_g(bd)
        k=[i for i,rr in enumerate(rs) if all(rr[n]==r[n] for n in rr)][0]
        pl=path_signed(x0,mu,r); j=[i for i,(l,sg) in enumerate(pl) if l==((y,mu))][0]
        P=np.broadcast_to(np.eye(2,dtype=complex),(self.M,2,2)).copy()
        for l,sg in pl[:j]:
            X=self.link(l); P=mm(P,X if sg>0 else dag(X))
        Q=np.broadcast_to(np.eye(2,dtype=complex),(self.M,2,2)).copy()
        for l,sg in pl[j+1:]:
            X=self.link(l); Q=mm(Q,X if sg>0 else dag(X))
        return mm(dag(P),gs[k],dag(Q))
    def L(self,y,mu):
        return self.u(y,mu) if is_private(y,mu) else self.link((y,mu))
    def plaq(self,p):
        x,a,b=p
        A1=self.L(x,a); B1=self.L(add(x,E(a)),b); A2=self.L(add(x,E(b)),a); B2=self.L(x,b)
        return mm(A1,B1,dag(A2),dag(B2))
def coarse_plaq_bonds(a=0,b=1):
    O=(0,0,0,0)
    return [(O,a),(add(O,E(a,3)),b),(add(O,E(b,3)),a),(O,b)]   # W1 W2 W3^-1 W4^-1
def run(T,Wlist,M,reps=1,plane=(0,1)):
    out=[]
    bds=coarse_plaq_bonds(*plane)
    for W in Wlist:
        vals=[]
        for _ in range(reps):
            S=Sampler(M,{bd:np.broadcast_to(W[i],(M,2,2)).copy() for i,bd in enumerate(bds)})
            prod=np.ones(M)
            for p in T: prod=prod*np.real(np.trace(S.plaq(p),axis1=1,axis2=2))
            vals.append(prod.mean())
        out.append((np.mean(vals),np.std(vals)/np.sqrt(reps) if reps>1 else prod.std()/np.sqrt(M)))
    return out
def rand_su2():
    q=rng.normal(size=4); q/=np.linalg.norm(q)
    a=q[0]+1j*q[3]; b=q[2]+1j*q[1]; return np.array([[a,b],[-np.conj(b),np.conj(a)]])
if __name__=='__main__':
    M=int(float(sys.argv[2])) if len(sys.argv)>2 else 200000
    T=[((1,0,0,0),0,1),((1,1,0,0),0,1),((1,2,0,0),0,1)]
    I=np.eye(2,dtype=complex)
    Ws=[]
    # flat coarse plaquette: all W=1 ; and a few with nontrivial coarse plaquette holonomy
    Ws.append([I,I,I,I])
    for t in range(5):
        W=[rand_su2() for _ in range(4)]; Ws.append(W)
    # also W1 = rotation, others 1: coarse plaquette holonomy = W1
    def rot(th): return np.array([[np.exp(1j*th),0],[0,np.exp(-1j*th)]])
    for th in (0.5,1.0,1.5,np.pi/2*1.99):
        Ws.append([rot(th),I,I,I])
    res=run(T,Ws,M)
    for W,(m,s) in zip(Ws,res):
        P=W[0]@W[1]@np.conj(W[2]).T@np.conj(W[3]).T
        print('Tr W_P = %.3f   F = %.4f +- %.4f'%(np.real(np.trace(P)),m,s))
