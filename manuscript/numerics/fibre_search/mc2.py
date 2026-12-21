import numpy as np
from scipy.linalg import expm, polar
d=np.load('tb.npz'); M1,M2,edges,a=d['M1'],d['M2'],[tuple(e) for e in d['edges']],d['a']; cross=[tuple(e) for e in d['cross']]
n=19; nn=38
e1=[(i,j) for i,j in edges if i<n and j<n]; a1=np.array([6-sum(1 for (x,y) in e1 if i in (x,y)) for i in range(n)],float)
def basis(N):
    B=[]
    for i in range(N):
        for j in range(i+1,N):
            Mx=np.zeros((N,N),complex);Mx[i,j]=1;Mx[j,i]=-1;B.append(Mx/np.sqrt(2))
            Mx=np.zeros((N,N),complex);Mx[i,j]=1j;Mx[j,i]=1j;B.append(Mx/np.sqrt(2))
    for k in range(1,N):
        Mx=np.zeros((N,N),complex)
        for i in range(k):Mx[i,i]=1j
        Mx[k,k]=-1j*k;B.append(Mx/np.sqrt(k*(k+1)))
    return B
def Pi(A):
    W,_=polar(A); return W*np.linalg.det(W)**(-1/A.shape[0])
def sig(U,N): return 1-np.trace(U).real/N
def ip(A,B): return -np.trace(A@B).real
def psi(X,blocks):
    u=[expm(x) for x in X]
    for bl in blocks:
        h=np.linalg.inv(Pi(sum(u[i] for i in bl)/len(bl)))
        for i in bl: u[i]=h@u[i]
    return u
def E(u,N,edg,aa): return sum(sig(u[i]@u[j].conj().T,N) for i,j in edg)+sum(aa[i]*sig(u[i],N) for i in range(len(u)))
def Q(X,M,N): return sum(M[i,j]*ip(X[i],X[j]) for i in range(len(X)) for j in range(len(X)))/(2*N)
def E4(X,N,M,edg,aa,blocks,t=0.02):
    Xt=[t*x for x in X]; return (E(psi(Xt,blocks),N,edg,aa)-t*t*Q(X,M,N))/t**4
def sampler(M,blocks,m):
    P=np.eye(m)
    for bl in blocks:
        v=np.zeros(m); v[bl]=1; P-=np.outer(v,v)/len(bl)
    w,V=np.linalg.eigh(P@M@P); k=w>1e-8
    return V[:,k]@np.diag(1/np.sqrt(w[k]))@V[:,k].T
rng=np.random.default_rng(1)
for N in (2,3):
    Bs=basis(N); S1=sampler(M1,[list(range(n))],n); S2=sampler(M2,[list(range(n)),list(range(n,nn))],nn)
    v1=[];v2=[]
    for s in range(600):
        G=rng.normal(size=(n,len(Bs))); C=np.sqrt(N)*S1@G; X=[sum(C[r,k]*Bs[k] for k in range(len(Bs))) for r in range(n)]
        v1.append(E4(X,N,M1,e1,a1,[list(range(n))]))
        G=rng.normal(size=(nn,len(Bs))); C=np.sqrt(N)*S2@G; X=[sum(C[r,k]*Bs[k] for k in range(len(Bs))) for r in range(nn)]
        v2.append(E4(X,N,M2,edges,a,[list(range(n)),list(range(n,nn))]))
    m1=np.mean(v1); m2=np.mean(v2); se=np.std(v2)/np.sqrt(len(v2))+2*np.std(v1)/np.sqrt(len(v1))
    print(f'N={N}: E[E4] one block {m1:.3f}, two blocks {m2:.3f}, connected (two - 2*one) {m2-2*m1:.3f} +- {se:.3f}  => zeta_conn^(4) ~ {abs(m2-2*m1):.2f}/beta ; E|E4| two-block {np.mean(np.abs(v2)):.2f}')
