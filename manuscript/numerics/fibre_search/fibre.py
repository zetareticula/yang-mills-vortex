import numpy as np, itertools
from scipy.linalg import expm, polar
from scipy.optimize import minimize

def su_basis(N):
    B=[]
    for i in range(N):
        for j in range(i+1,N):
            M=np.zeros((N,N),complex); M[i,j]=1; M[j,i]=-1; B.append(M/np.sqrt(2))
            M=np.zeros((N,N),complex); M[i,j]=1j; M[j,i]=1j; B.append(M/np.sqrt(2))
    for k in range(1,N):
        M=np.zeros((N,N),complex)
        for i in range(k): M[i,i]=1j
        M[k,k]=-1j*k; B.append(M/np.sqrt(k*(k+1)))
    return B   # orthonormal in <X,Y>=-Tr(XY)... (HS norm)

def haar(N,rng):
    Z=(rng.normal(size=(N,N))+1j*rng.normal(size=(N,N)))/np.sqrt(2)
    Q,R=np.linalg.qr(Z); d=np.diag(R); Q=Q*(d/abs(d)); return Q/np.linalg.det(Q)**(1/N)

class Fibre:
    def __init__(s,N,eps,rng,L=3):
        s.N=N; s.rng=rng; s.B=su_basis(N); s.nG=len(s.B); s.eps=eps
        s.S=[r for r in itertools.product((-1,0,1),repeat=3) if sum(map(abs,r))<=2]
        s.idx={r:i for i,r in enumerate(s.S)}; s.links={}
        s.L=L
        # path prefix/suffix
        s.P=[];s.Q=[]
        for r in s.S:
            pre=s.transpath((0,0,0),r,0)
            P=pre@s.link((r,0),(r,1))
            Q=s.link((r,2),(r,3))@np.linalg.inv(s.transpath((0,0,0),r,3))
            s.P.append(P);s.Q.append(Q)
        # plaquettes
        s.plaq=[]
        seen=set()
        for r in s.S:
            for d in range(3):
                for sg in (1,-1):
                    e=[0,0,0];e[d]=sg;re=tuple(a+b for a,b in zip(r,e))
                    key=frozenset([r,re]) if re in s.idx else (r,re)
                    if key in seen: continue
                    seen.add(key)
                    t1=s.link((r,1),(re,1)); t2=s.link((r,2),(re,2))
                    j=s.idx.get(re)
                    w=None if j is not None else s.link((re,1),(re,2))
                    s.plaq.append((s.idx[r],t2,j,w,t1))
    def rand_link(s):
        if s.eps is None: return haar(s.N,s.rng)
        X=sum(s.rng.normal()*b for b in s.B)*s.eps
        return expm(X)
    def link(s,a,b):
        if (a,b) in s.links: return s.links[(a,b)]
        if (b,a) in s.links: return s.links[(b,a)].conj().T
        U=s.rand_link(); s.links[(a,b)]=U; return U
    def transpath(s,o,r,k):
        # from (o,k) step along nonzero coords of r in increasing direction index
        U=np.eye(s.N,dtype=complex); cur=list(o)
        for d in range(3):
            if r[d]!=0:
                nxt=cur.copy(); nxt[d]+=r[d]
                U=U@s.link((tuple(cur),k),(tuple(nxt),k)); cur=nxt
        return U
    def unpack(s,x,base):
        X=x.reshape(len(s.S),s.nG)
        return [base[i]@expm(sum(X[i,a]*s.B[a] for a in range(s.nG))) for i in range(len(s.S))]
    def energy_u(s,u):
        E=0.
        for (i,t2,j,w,t1) in s.plaq:
            W=u[j] if j is not None else w
            Up=u[i]@t2@W.conj().T@t1.conj().T
            E+=1-np.trace(Up).real/s.N
        return E
    def A(s,u): return sum(s.P[i]@u[i]@s.Q[i] for i in range(len(s.S)))/len(s.S)
    def Pi(s,A):
        W,H=polar(A); d=np.linalg.det(W)
        return W*d**(-1/s.N)
    def cons_u(s,u,V):
        M=s.Pi(s.A(u))@V.conj().T
        K=(M-M.conj().T)/2
        return np.array([-np.trace(K@b).real for b in s.B])
    def good_u(s,u):
        return 1/(4*s.N)-np.linalg.norm(s.A(u)-s.P[s.idx[(0,0,0)]]@u[s.idx[(0,0,0)]]@s.Q[s.idx[(0,0,0)]])
