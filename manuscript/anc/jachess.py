"""Sharp numerics for Hess log j of the 19-path coarse map, SU(2) (quaternions).
Q(g) = A/|A|, A = (1/19) sum g_a.  Closed form: with P = I - QQ^T and G = (1/19) sum g_a g_a^T,
  M M^T = (19|A|^2)^(-1) P (I-G) P  on Q-perp,   so  log j = -3 log|A| + 1/2 log det_{Q-perp}(I-G) + const.
Hessian in normal coordinates g_a exp(s_a), s_a imaginary; converted to Frobenius-unit tangents
(||X||_F^2 = 2|s|^2, so H_F = H_quat/2).  Good set: |A| >= 3/4."""
import numpy as np, sys
rng=np.random.default_rng(7)
def qmul(p,q):
    a1,b1,c1,d1=np.moveaxis(p,-1,0); a2,b2,c2,d2=np.moveaxis(q,-1,0)
    return np.stack([a1*a2-b1*b2-c1*c2-d1*d2,a1*b2+b1*a2+c1*d2-d1*c2,
                     a1*c2-b1*d2+c1*a2+d1*b2,a1*d2+b1*c2-c1*b2+d1*a2],-1)
def qexp(v):                           # v (...,3) imaginary
    th=np.linalg.norm(v,axis=-1,keepdims=True); s=np.where(th>0,np.sin(th)/np.where(th>0,th,1),1.0)
    return np.concatenate([np.cos(th),s*v],-1)
def logj(g):                           # g (...,19,4)
    A=g.mean(-2); r=np.linalg.norm(A,axis=-1); Q=A/r[...,None]
    G=np.einsum('...ai,...aj->...ij',g,g)/g.shape[-2]
    I=np.eye(4); P=I-np.einsum('...i,...j->...ij',Q,Q)
    Mx=P@(I-G)@P+np.einsum('...i,...j->...ij',Q,Q)
    return -3*np.log(r)+0.5*np.log(np.linalg.det(Mx))
def hess(g,h=1e-4):
    n=57; E=np.zeros((n,19,3))
    for k in range(n): E[k,k//3,k%3]=1
    f0=logj(g)
    # diagonal and off-diagonal by central differences, vectorized
    idx=[(i,j) for i in range(n) for j in range(i,n)]
    S=np.zeros((len(idx),4,19,3))
    for m,(i,j) in enumerate(idx):
        for t,(si,sj) in enumerate([(1,1),(1,-1),(-1,1),(-1,-1)]):
            S[m,t]=h*(si*E[i]+sj*E[j])
    gp=qmul(g[None,None],qexp(S))
    F=logj(gp)
    H=np.zeros((n,n))
    for m,(i,j) in enumerate(idx):
        val=(F[m,0]-F[m,1]-F[m,2]+F[m,3])/(4*h*h)
        H[i,j]=H[j,i]=val
    return H/2.0                       # Frobenius-unit tangents
def sample(tau,V=None):
    xi=rng.normal(size=(19,3))*tau/np.sqrt(3)       # E|xi|^2 = tau^2 per path (quaternion angle)
    g=qexp(xi)
    if V is not None: g=qmul(V[None],g)
    return g
mode=sys.argv[1]
if mode=="dist":
    for tau in [0.1,0.3,0.5,0.7,0.9]:
        vals=[];rs=[]
        while len(vals)<int(sys.argv[2]):
            g=sample(tau); r=np.linalg.norm(g.mean(0))
            if r<0.75: continue
            ev=np.linalg.eigvalsh(hess(g)); vals.append(np.abs(ev).max()); rs.append(r)
        v=np.array(vals)
        print(f"tau={tau}: |A| mean {np.mean(rs):.3f}  ||Hess log j||_op: median {np.median(v):.3f}  95% {np.quantile(v,.95):.3f}  max {v.max():.3f}",flush=True)
elif mode=="worst":
    # random search near the good-set boundary |A| ~ 3/4, then greedy perturbation ascent
    best=0;bestg=None
    for trial in range(int(sys.argv[2])):
        tau=rng.uniform(0.8,1.6); g=sample(tau); r=np.linalg.norm(g.mean(0))
        if not (0.75<=r<0.8): continue
        val=np.abs(np.linalg.eigvalsh(hess(g))).max()
        if val>best: best,bestg=val,g
    print(f"random boundary search: max ||Hess log j||_op = {best:.3f}",flush=True)
    g=bestg; cur=best; step=0.2
    for it in range(int(sys.argv[3])):
        cand=qmul(g,qexp(rng.normal(size=(19,3))*step))
        r=np.linalg.norm(cand.mean(0))
        if r<0.75: continue
        val=np.abs(np.linalg.eigvalsh(hess(cand))).max()
        if val>cur: g,cur=cand,val
        if it%50==49: step*=0.8
    print(f"after ascent: {cur:.3f} at |A|={np.linalg.norm(g.mean(0)):.4f}",flush=True)
