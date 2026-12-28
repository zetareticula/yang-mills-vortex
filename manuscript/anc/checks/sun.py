"""SU(N) helpers, Hilbert-Schmidt norm."""
import numpy as np, itertools
rng=np.random.default_rng(20261228)
def haar(N):
    q,r=np.linalg.qr(rng.normal(size=(N,N))+1j*rng.normal(size=(N,N)));q=q*(np.diag(r)/abs(np.diag(r)));return q/np.linalg.det(q)**(1/N)
def alg(N):
    A=rng.normal(size=(N,N))+1j*rng.normal(size=(N,N));A=(A-A.conj().T)/2;return A-np.trace(A)/N*np.eye(N)
def ex(X):
    e,v=np.linalg.eigh(-1j*X);return (v*np.exp(1j*e))@v.conj().T
def near(N,eps): A=alg(N);return ex(A*(eps/np.linalg.norm(A)))
hs=np.linalg.norm
def dist(U,V):
    """geodesic distance on SU(N), metric -Tr XY: least norm of a traceless logarithm"""
    t=np.angle(np.linalg.eigvals(U@V.conj().T));N=len(t);m=round(t.sum()/(2*np.pi));best=9e9
    for k in itertools.product((-1,0,1),repeat=N):
        if sum(k)==-m: best=min(best,np.linalg.norm(t+2*np.pi*np.array(k)))
    return best
def udist(U,V): return np.linalg.norm(np.angle(np.linalg.eigvals(U@V.conj().T)))
def Pi(A):
    u,s,v=np.linalg.svd(A);w=u@v;return w*np.exp(-1j*np.angle(np.linalg.det(A))/len(A))
def basis(N):
    B=[]
    for i in range(N):
        for j in range(i):
            X=np.zeros((N,N),complex);X[i,j]=1;X[j,i]=-1;B.append(X/2**.5);X=np.zeros((N,N),complex);X[i,j]=X[j,i]=1j;B.append(X/2**.5)
    for k in range(1,N):
        d=np.zeros(N);d[:k]=1;d[k]=-k;B.append(np.diag(1j*d/np.linalg.norm(d)))
    return B
