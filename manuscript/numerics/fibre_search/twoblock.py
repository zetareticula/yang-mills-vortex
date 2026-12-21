import numpy as np, itertools
S=[r for r in itertools.product((-1,0,1),repeat=3) if sum(map(abs,r))<=2]; n=19
# two bonds in direction mu, base points 0 and 3*e1 (L=3), transverse coords (nu=e1,..)
pos=[np.array(r) for r in S]+[np.array(r)+np.array([3,0,0]) for r in S]
nn=len(pos); key={tuple(p):i for i,p in enumerate(pos)}
edges=[];a=np.zeros(nn);cross=[]
for i,p in enumerate(pos):
    for d in range(3):
        for s in (1,-1):
            q=p.copy(); q[d]+=s; j=key.get(tuple(q))
            if j is None: a[i]+=1
            elif i<j:
                edges.append((i,j))
                if (i<n)!=(j<n): cross.append((i,j))
print('edges',len(edges),'cross',len(cross),'sum a',a.sum())
def Mof(edges,a,m):
    M=np.zeros((m,m))
    for i,j in edges: M[i,i]+=1;M[j,j]+=1;M[i,j]-=1;M[j,i]-=1
    return M+np.diag(a)
M2=Mof(edges,a,nn)
# single block M
e1=[(i,j) for i,j in edges if i<n and j<n]; a1=np.zeros(n)
for i in range(n): a1[i]=6-sum(1 for (x,y) in e1 if i in (x,y))
M1=Mof(e1,a1,n)
# tangent projections: per-block sum zero
def proj(m,blocks):
    P=np.eye(m)
    for bl in blocks:
        v=np.zeros(m); v[bl]=1; P-=np.outer(v,v)/len(bl)
    return P
P1=proj(n,[list(range(n))]); P2=proj(nn,[list(range(n)),list(range(n,nn))])
w1=np.linalg.eigvalsh(P1@M1@P1); w1=w1[w1>1e-9]
w2=np.linalg.eigvalsh(P2@M2@P2); w2=w2[w2>1e-9]
print('single block lam_min',w1.min(),'two-block lam_min',w2.min(),'dims',len(w1),len(w2))
# Schur: diag block D = M2[:n,:n] restricted, off-diag
B=P2@M2@P2
Dbl=B[:n,:n]; Off=B[:n,n:]
wd=np.linalg.eigvalsh(Dbl); print('diag block (with cross field removed) lam_min on T:',min(x for x in wd if x>1e-9))
print('||off-diagonal block|| =',np.linalg.norm(Off,2))
G=np.linalg.pinv(B)
print('cross covariance norm ||(M2_T^-1)_{bb\'}|| =',np.linalg.norm(G[:n,n:],2),' diag norm',np.linalg.norm(G[:n,:n],2))
np.savez('tb.npz',M1=M1,M2=M2,edges=np.array(edges),a=a,cross=np.array(cross))
w,V=np.linalg.eigh(B); k=w>1e-8; Vk=V[:,k]; wk=w[k]
G=Vk@np.diag(1/wk)@Vk.T
print('cross covariance norm',np.linalg.norm(G[:n,n:],2),'diag-block norm',np.linalg.norm(G[:n,:n],2),'tr diag',np.trace(G[:n,:n]),'tr M_T^-1 single',np.sum(1/w1))
print('Weyl/Schur lower bound',min(x for x in wd if x>1e-9)-np.linalg.norm(Off,2))
# connected Gaussian activity: log det ratio
ld2=np.sum(np.log(wk)); ld1=np.sum(np.log(w1))
print('Gaussian connected log-det per su(N) dim: -(1/2)[logdet M2_T - 2 logdet M_T] =',-0.5*(ld2-2*ld1))
