# Linearized 19-path blocking, L=3, d=4. rho_n(p) = min{fine energy : Q^n A = B}/coarse Wilson energy(B), eigenvalues on transverse B.
import numpy as np, itertools
L=3;d=4
def path(mu,r):
    P=[];x=[0]*4;tr=[(i,r[i]) for i in range(4) if r[i]]
    for i,s in tr:
        if s>0:P.append((tuple(x),i,1));x[i]+=1
        else:x[i]-=1;P.append((tuple(x),i,-1))
    for k in range(L):P.append((tuple(x),mu,1));x[mu]+=1
    for i,s in reversed(tr):
        if s>0:x[i]-=1;P.append((tuple(x),i,-1))
        else:P.append((tuple(x),i,1));x[i]+=1
    return P
terms={}
for mu in range(4):
    T=[i for i in range(4) if i!=mu]
    for t in itertools.product((-1,0,1),repeat=3):
        if sum(map(abs,t))<=2:
            r=[0]*4
            for i,s in zip(T,t):r[i]=s
            for o,i,s in path(mu,r):terms[(mu,i,o)]=terms.get((mu,i,o),0)+s/19
keys=[k for k,v in terms.items() if abs(v)>1e-14];O=np.array([k[2] for k in keys]);W=np.array([terms[k] for k in keys])
def Dsym(k):                      # k (n,4) fine momenta -> (n,4,4)
    ph=np.exp(1j*k@O.T)*W;D=np.zeros((len(k),4,4),complex)
    for j,(mu,i,o) in enumerate(keys):D[:,mu,i]+=ph[:,j]
    return D
# check gauge covariance: D grad = grad_c
k=np.random.default_rng(0).uniform(-3,3,(5,4));g=np.exp(1j*k)-1;gc=np.exp(1j*L*k)-1
print("D grad = grad_c error",abs(np.einsum('nij,nj->ni',Dsym(k),g)-gc).max())
M=2*np.pi*np.array(list(itertools.product(range(L),repeat=4)))
def G(p,n):                       # propagator of the n-times blocked field, Feynman gauge at the bottom
    if n==0:
        h=(4*np.sin(p/2)**2).sum(-1);return np.eye(4)[None]/h[:,None,None]
    out=np.zeros((len(p),4,4),complex)
    for a in range(0,len(p),2000):
        q=p[a:a+2000];kk=((q[:,None]+M[None])/L).reshape(-1,4)
        kk=(kk+np.pi)%(2*np.pi)-np.pi
        D=Dsym(kk);X=D@G(kk,n-1)@D.conj().transpose(0,2,1)
        out[a:a+2000]=X.reshape(len(q),81,4,4).sum(1)/L**4
    return out
def rho(p,n):
    g=G(p,n);R=[]
    for q,A in zip(p,g):
        v=np.exp(1j*q)-1;u,s,vh=np.linalg.svd(v[:,None]);T=u[:,1:]
        S=np.linalg.inv(T.conj().T@A@T);R.append(np.linalg.eigvalsh((S+S.conj().T)/2)/(abs(v)**2).sum())
    return np.array(R)
e=1e-2
print("small p:",[np.round(rho(np.array([[e,.3*e,-.5*e,.2*e]]),n)[0],4) for n in(1,2)])
gr=np.pi*np.arange(0,5)/4
P=np.array([q for q in itertools.combinations_with_replacement(gr,4) if any(q)])
for n in(1,2):
    r=rho(P,n);i=r.max(1).argmax();print("n=%d  max rho=%.4f at p/pi=%s   min rho=%.4f"%(n,r.max(),P[i]/np.pi,r.min()))
sel=np.pi*np.array([[1,1,1,1],[1,0,0,0],[1,1,0,0],[1,1,1,0],[.5,.5,.5,.5],[.5,0,0,0]],float)
for n in(1,2,3):print(n,np.round(rho(sel,n),4).tolist())
