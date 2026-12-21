import numpy as np, itertools
from scipy.linalg import expm, polar
def Pi(A):
    W,_=polar(A); d=np.linalg.det(W); return W*d**(-1/A.shape[0])
S=[r for r in itertools.product((-1,0,1),repeat=3) if sum(map(abs,r))<=2]; n=19; idx={r:i for i,r in enumerate(S)}
edges=[];a=np.zeros(n)
for r in S:
  for d in range(3):
    for s in (1,-1):
      e=list(r);e[d]+=s;e=tuple(e)
      if e in idx:
        if idx[r]<idx[e]: edges.append((idx[r],idx[e]))
      else: a[idx[r]]+=1
M=np.zeros((n,n))
for i,j in edges: M[i,i]+=1;M[j,j]+=1;M[i,j]-=1;M[j,i]-=1
M+=np.diag(a)
def sig(U,N): return 1-np.trace(U).real/N
def ip(A,B): return -np.trace(A@B).real
def E(u,N): return sum(sig(u[i]@u[j].conj().T,N) for i,j in edges)+sum(a[i]*sig(u[i],N) for i in range(n))
def psi(X):
    e=[expm(x) for x in X]; h=np.linalg.inv(Pi(sum(e)/n)); return [h@x for x in e]
def E4(X,N):
    t=0
    for i,j in edges:
        C=X[i]@X[j]-X[j]@X[i]; D=X[i]-X[j]
        t+= ip(C,C)+np.trace(D@D@D@D).real
    t+=sum(a[i]*np.trace(X[i]@X[i]@X[i]@X[i]).real for i in range(n))
    m3=sum(x@x@x for x in X)/n; m3=m3-np.trace(m3)/X[0].shape[0]*np.eye(X[0].shape[0])
    return -t/(24*N) - ip(sum(a[i]*X[i] for i in range(n)), m3)/(6*N)
rng=np.random.default_rng(0)
for N in (2,3,4):
  for trial in range(2):
    Z=rng.normal(size=(n,N,N))+1j*rng.normal(size=(n,N,N)); X=[(z-z.conj().T)/2 for z in Z]; X=[x-np.trace(x)/N*np.eye(N) for x in X]
    mean=sum(X)/n; X=[x-mean for x in X]
    Q=sum(M[i,j]*ip(X[i],X[j]) for i in range(n) for j in range(n))/(2*N)
    for t in (0.1,0.05,0.025):
      Xt=[t*x for x in X]; r=E(psi(Xt),N)-t**2*Q-t**4*E4(X,N)
      print(N,t,'resid/t^6',r/t**6, ' rel to t^4 term', r/(t**4*E4(X,N)))

P=np.eye(n)-np.ones((n,n))/n
w,V=np.linalg.eigh(P@M@P); keep=w>1e-9; w=w[keep]; V=V[:,keep]
Cinv_half=V@np.diag(1/np.sqrt(w))@V.T   # M_T^{-1/2} on T
print('sum 1/lambda over T:',np.sum(1/w))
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
for N in (2,3):
  B=basis(N); vals=[]; absv=[]
  for s in range(4000):
    G=rng.normal(size=(n,len(B)))
    C=np.sqrt(N)*Cinv_half@G   # beta=1 covariance N M_T^{-1}
    X=[sum(C[r,k]*B[k] for k in range(len(B))) for r in range(n)]
    v=E4(X,N); vals.append(v); absv.append(abs(v))
  print('N',N,'E[E4]|beta=1',np.mean(vals),'E|E4|',np.mean(absv),'=> first activity norm ~',np.mean(absv),'/beta')
