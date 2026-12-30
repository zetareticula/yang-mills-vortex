"""Guards the algebra of Section 20.68 against slips. It proves nothing.
Gamma=Z^4, C=M Z^4 (multiplication by 2+i in both planes), s=reflection of C in its own frame."""
import itertools, numpy as np
J=np.array([[0,-1],[1,0]]);M=np.kron(np.eye(2,dtype=int),2*np.eye(2,dtype=int)+J)
sg=np.diag([1,-1,1,-1]);Mi=np.linalg.inv(M);sC=M@sg@Mi;R=sC@sg
print('M^T M = 5:',(M.T@M==5*np.eye(4)).all(),' R = turn, cos =',R[0,0],R[2,2],' s maps C to C:',np.allclose(Mi@sC@M,sg))
G=[]
for p in itertools.permutations(range(4)):
    for e in itertools.product([1,-1],repeat=4):
        g=np.zeros((4,4));g[range(4),p]=e;G.append(g)
isint=lambda A:np.allclose(A,np.round(A))
H=[g for g in G if isint(Mi@g@M)]
print('order of H =',len(H),' -1 in H:',any(np.allclose(g,-np.eye(4)) for g in H),' H monomial in U(2):',sum(np.allclose(g@M,M@g) for g in H))
pr=list(itertools.combinations(range(4),2))
L2=lambda g:np.array([[g[a,c]*g[b,d]-g[a,d]*g[b,c] for c,d in pr] for a,b in pr])
def odd(rep,grp,s):
    n=rep(s).shape[0];P=sum(rep(g) for g in grp)/len(grp)
    return round(np.trace(P)),round(np.trace(P@rep(s)))
def s2(A):  # character on Sym^2 via matrix
    n=len(A);ix=[(i,j) for i in range(n) for j in range(i,n)]
    return np.array([[ (A[i,k]*A[j,l]+(A[i,l]*A[j,k] if k!=l else 0)) for k,l in ix] for i,j in ix])
t,c=odd(lambda g:s2(L2(g)),H,sC);print('F F: invariants',t,' odd under s:',(t-c)//2)
t,c=odd(lambda g:s2(np.kron(g,L2(g))),H,sC);print('DF DF (before Bianchi): invariants',t,' odd under s:',(t-c)//2)
def O6(dF): return sum(dF[m,m,n]**2 for m in range(4) for n in range(4))
dF=np.zeros((4,4,4));dF[0,0,2]=1;dF[0,2,0]=-1
dR=np.einsum('ai,bj,ck,ijk',R,R,R,dF);print('O6 =',O6(dF),' turned:',O6(dR),' 337/625 =',337/625)
# interpolation formula on a finite toy space with an involution
rng=np.random.default_rng(1);n=40;pm=np.arange(n).reshape(-1,2)[:,::-1].ravel()
A=rng.normal(size=n);Gf=rng.normal(size=n);GR=rng.normal(size=n);Ap=(A+A[pm])/2;Am=(A-A[pm])/2
def nu(t): w=np.exp(-Ap-t*Am);return w/w.sum()
x,w=np.polynomial.legendre.leggauss(40);I=0
for t,c in zip(x,w):
    p=nu(t);G_t=(1+t)/2*Gf+(1-t)/2*GR;I+=c*(p@(Gf-GR)/2-(p@(G_t*Am)-(p@G_t)*(p@Am)))
print('formula 20.363, both sides:',nu(1)@Gf-nu(-1)@GR,I,' endpoint: nu(-1)=s nu(1):',np.allclose(nu(-1),nu(1)[pm]))
# O_6 on shell: p^2=0, p.A=p.A'=0
def B(p,A,Ap): 
    f=np.outer(p,A)-np.outer(A,p);g=np.outer(p,Ap)-np.outer(Ap,p);return sum(p[m]**2*f[m,v]*g[m,v] for m in range(4) for v in range(4))
p=np.array([1,0,1j,0]);e=np.array([0,1,0,0]);q=R@p;h=R@e
print('on shell p^2, p.A:',p@p,p@e,' O6 =',B(p,e,e),' turned:',np.round(B(q,h,h),6),' 674/625 =',674/625)
# one-step insertion identity (Section 20.79) on a finite toy: A'_-(V') = (1/2) int E_t[A_- | V'] dt, and its cubic remainder
m=6;pr=np.arange(m).reshape(-1,2)[:,::-1].ravel();K=rng.random((m,n))+.05;K=(K+K[pr][:,pm])/2;K/=K.sum(0)
eff=lambda t:-np.log(K@np.exp(-Ap-t*Am));Aprime=eff(1);odd=(Aprime-Aprime[pr])/2
def cond(t,p): W=K*np.exp(-Ap-t*Am);W/=W.sum(1,keepdims=True);return W@(Am**p)
rhs=sum(c*cond(t,1) for t,c in zip(x,w))/2
print('one step: max|difference| =',abs(odd-rhs).max(),' sup norms',abs(odd).max(),'<=',abs(Am).max())
for eps in(1,.5,.25):
    B0=Am;Am=eps*B0;o=(eff(1)-eff(1)[pr])/2;print('  scale',eps,' |odd - E_0[A_-|V\']| =',abs(o-cond(0,1)).max());Am=B0
