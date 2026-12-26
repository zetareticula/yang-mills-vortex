# SU(2) numerical test of the nonlinear refinement S, of Q^(m) S^m, and of the full lifting (contraction). d=4, L=3.
import numpy as np, itertools, sys
sys.path.insert(0,'.')
L=3
def mul(a,b):
    r=np.empty(np.broadcast(a,b).shape);a0,a1,a2,a3=[a[...,i] for i in range(4)];b0,b1,b2,b3=[b[...,i] for i in range(4)]
    r[...,0]=a0*b0-a1*b1-a2*b2-a3*b3;r[...,1]=a0*b1+a1*b0+a2*b3-a3*b2;r[...,2]=a0*b2-a1*b3+a2*b0+a3*b1;r[...,3]=a0*b3+a1*b2-a2*b1+a3*b0;return r
inv=lambda a:a*np.array([1,-1,-1,-1.])
def exp(v):
    t=np.linalg.norm(v,axis=-1,keepdims=True);return np.concatenate([np.cos(t),np.sinc(t/np.pi)*v],-1)
def log(q):
    n=np.linalg.norm(q[...,1:],axis=-1,keepdims=True);return q[...,1:]*np.where(n>1e-300,np.arctan2(n,q[...,:1])/np.where(n>0,n,1),1)
E4=np.eye(4,dtype=int)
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
def sten(mu):
    T=[i for i in range(4) if i!=mu]
    for t in itertools.product((-1,0,1),repeat=3):
        if sum(map(abs,t))<=2:
            r=[0]*4
            for i,s in zip(T,t):r[i]=s
            yield r
def grid(n):return np.stack(np.meshgrid(*[np.arange(n)]*4,indexing='ij'),-1)
def Q(U):
    n=U.shape[1];g=grid(n//3)*3;V=[]
    for mu in range(4):
        s=0
        for r in sten(mu):
            q=None
            for o,i,sg in path(mu,r):
                ix=tuple((g[...,a]+o[a])%n for a in range(4));l=U[(i,)+ix];l=l if sg>0 else inv(l);q=l if q is None else mul(q,l)
            s=s+q
        V.append(s/np.linalg.norm(s,axis=-1,keepdims=True))
    return np.stack(V)
# --- S: in the axial gauge on the unit cube at c. 32 links (s,nu) of the cube
cubeL=[(s,nu) for s in itertools.product((0,1),repeat=4) for nu in range(4) if s[nu]==0]
idx={k:i for i,k in enumerate(cubeL)}
def pathsum(a,b):           # ascending-direction path from corner a to b (b>=a)
    v=np.zeros(32);x=list(a)
    for i in range(4):
        if b[i]>x[i]:v[idx[(tuple(x),i)]]+=1;x[i]+=1
    return v
def hat(z,x):return np.prod([1-abs(z[a]-3*x[a])/3 if abs(z[a]-3*x[a])<3 else 0 for a in range(4)])
COEF=np.zeros((81,4,32));CROSS=np.zeros((81,4),bool)
for zi,z in enumerate(itertools.product(range(3),repeat=4)):
    for mu in range(4):
        co=np.zeros(32)
        for s in itertools.product((0,1),repeat=4):
            if s[mu]==0:
                w=np.prod([(1-z[a]/3) if s[a]==0 else z[a]/3 for a in range(4) if a!=mu]);co[idx[(s,mu)]]+=w/3
        mz=sum(hat(z,x)*pathsum((0,)*4,x) for x in itertools.product((0,1),repeat=4))
        z2=list(z);z2[mu]+=1;c2=[0]*4
        if z2[mu]==3:c2[mu]=1;CROSS[zi,mu]=True
        mz2=sum(hat(z2,x)*pathsum(tuple(c2),x) for x in itertools.product((0,1),repeat=4) if all(x[a]>=c2[a] for a in range(4)) and hat(z2,x)>0)
        co=co-(mz2-mz)
        if CROSS[zi,mu]:co[idx[((0,)*4,mu)]]-=1
        COEF[zi,mu]=co
def S(W):
    n=W.shape[1];g=grid(n);get=lambda s,nu:W[(nu,)+tuple((g[...,a]+s[a])%n for a in range(4))]
    one=np.zeros(g.shape);one[...,0]=1;h={(0,)*4:one}
    for s in sorted(itertools.product((0,1),repeat=4),key=sum):
        if sum(s):
            i=max(a for a in range(4) if s[a]);p=list(s);p[i]=0;h[s]=mul(h[tuple(p)],get(tuple(p),i))
    B=np.stack([log(mul(mul(h[s],get(s,nu)),inv(h[tuple(s[a]+(a==nu) for a in range(4))]))) for s,nu in cubeL],-2)  # (...,32,3)
    U=np.empty((4,)+(3*n,)*4+(4,))
    for zi,z in enumerate(itertools.product(range(3),repeat=4)):
        for mu in range(4):
            X=exp(np.einsum('l,...lc->...c',COEF[zi,mu],B))
            if CROSS[zi,mu]:X=mul(X,W[mu])
            U[(mu,)+tuple(slice(z[a],None,3) for a in range(4))]=X
    return U
def plaq(U):
    m=0;e=0
    for a in range(4):
        for b in range(a+1,4):
            p=mul(mul(U[a],np.roll(U[b],-1,a)),inv(mul(U[b],np.roll(U[a],-1,b))));s=1-p[...,0];m=max(m,s.max());e+=s.sum()
    return np.sqrt(4*max(m,0)),e            # max |U_p-1|_HS , energy sum sigma
def gauge(U,g):return np.stack([mul(mul(g,U[d]),inv(np.roll(g,-1,d))) for d in range(4)])
if __name__=="__main__":
    rng=np.random.default_rng(3)
    N=3;B=rng.normal(size=(4,)+(N,)*4+(3,));B/=abs(B).max()
    W=exp(.1*B);g=rng.normal(size=(N,)*4+(4,));g/=np.linalg.norm(g,axis=-1,keepdims=True)
    gb=g[tuple(grid(3*N)[...,a]//3 for a in range(4))]
    print("covariance S(W^g)=S(W)^gbar:",abs(S(gauge(W,g))-gauge(S(W),gb)).max(),"  Q covariance:",abs(Q(gauge(S(W),gb))-gauge(Q(S(W)),g)).max())
    pure=gauge(np.broadcast_to(np.array([1.,0,0,0]),W.shape),g);print("flat in -> flat out: max|U_p-1| =",plaq(S(pure))[0],"  Q(S(flat))=flat:",abs(Q(S(pure))-pure).max())
    N=2;B=rng.normal(size=(4,)+(N,)*4+(3,));B/=abs(B).max()
    print("\n eps  m  max|p| ratio*9^m   energy ratio   |Phi_m(B)|/|B|   |odd-part test: Phi_m(B)+Phi_m(-B)|/eps^2")
    for eps in (.2,.1,.05,.025):
        W=exp(eps*B);k0,e0=plaq(W);U=W;Um=exp(-eps*B)
        for m in (1,2,3):
            U=S(U);k,e=plaq(U);out="";
            if m<=(3 if eps in(.1,.05) else 2):
                Y=U;Um=S(Um);Ym=Um
                for _ in range(m):Y=Q(Y);Ym=Q(Ym)
                a=log(Y);b=log(Ym);out="%.4f   %.4f"%(abs(a).max()/eps,abs(a+b).max()/eps**2)
            print("%.3f %d   %.4f   %.4f   %s"%(eps,m,k*9**m/k0,e/e0,out),flush=True)
