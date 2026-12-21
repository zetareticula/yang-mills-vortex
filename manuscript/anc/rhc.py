"""Relative-holonomy covariance near the reducible locus (SU(2)).
Reduced potential  U(w) = -beta * sum_i a_i . R(w) b_i   (frame-mismatch couplings,
jointly conjugation invariant), law mu ~ exp(-U) dHaar(w).
C_kl = Cov(d_k U, d_l U) over the three conjugation directions (= E[D^2 U] by Theorem G).
lambda_red per Definition def:stab for the family {A_i=i a_i.sigma, B_i=i b_i.sigma}."""
import numpy as np, sys
rng=np.random.default_rng(1)
def rotmats(q):                       # unit quaternions (n,4) -> SO(3) (n,3,3)
    w,x,y,z=q.T
    return np.stack([np.stack([1-2*(y*y+z*z),2*(x*y-z*w),2*(x*z+y*w)],-1),
                     np.stack([2*(x*y+z*w),1-2*(x*x+z*z),2*(y*z-x*w)],-1),
                     np.stack([2*(x*z-y*w),2*(y*z+x*w),1-2*(x*x+y*y)],-1)],1)
L=np.zeros((3,3,3))
for k in range(3):
    for i in range(3):
        for j in range(3):
            L[k,i,j]=-np.sum([1 for _ in [0]]) if False else 0
L[0,1,2],L[0,2,1]=-1,1; L[1,0,2],L[1,2,0]=1,-1; L[2,0,1],L[2,1,0]=-1,1
NS=int(sys.argv[1]) if len(sys.argv)>1 else 2000000
q=rng.normal(size=(NS,4)); q/=np.linalg.norm(q,axis=1)[:,None]
R=rotmats(q)
def C_of(Nmat,beta):
    t=np.einsum('nij,ji->n',R,Nmat)              # tr(R N)
    lw=beta*t; w=np.exp(lw-lw.max()); w/=w.sum()
    # d_k U = -beta tr(R [N, L_k])  (conjugation by exp(s L_k) on SO(3))
    D=np.stack([-beta*np.einsum('nij,ji->n',R,Nmat@L[k]-L[k]@Nmat) for k in range(3)],1)
    m=(w[:,None]*D).sum(0); Dc=D-m
    C=np.einsum('n,ni,nj->ij',w,Dc,Dc)
    ess=1/np.sum(w**2)
    return C,ess
def lam_red(vecs):                    # min_n sum ||[P_n, i v.sigma]||_HS^2, P_n=(1+n.sigma)/2
    best=np.inf
    th=np.linspace(0,np.pi,181); ph=np.linspace(0,2*np.pi,361)
    T,P=np.meshgrid(th,ph); n=np.stack([np.sin(T)*np.cos(P),np.sin(T)*np.sin(P),np.cos(T)],-1).reshape(-1,3)
    # [n.sigma/2, i v.sigma] = i*(i (n x v).sigma) = -(n x v).sigma ; ||u.sigma||_HS^2 = 2|u|^2
    val=sum(2*np.sum(np.cross(n,v)**2,axis=1) for v in vecs)
    k=np.argmin(val); n0=n[k]
    from scipy.optimize import minimize
    f=lambda x: sum(2*np.sum(np.cross(x/np.linalg.norm(x),v)**2) for v in vecs)
    r=minimize(f,n0,method='Nelder-Mead',options=dict(xatol=1e-12,fatol=1e-16,maxiter=4000))
    return r.fun
u=np.array([0,0,1.])
P=rng.normal(size=(3,3)); P-= (P@u)[:,None]*u; P/=np.linalg.norm(P,axis=1)[:,None]
Qv=rng.normal(size=(3,3)); Qv-=(Qv@u)[:,None]*u; Qv/=np.linalg.norm(Qv,axis=1)[:,None]
print("family: 3 pairs (a_i,b_i) = cos t u + sin t p_i, cos t u + sin t q_i")
print(f"{'t':>8} {'lam_red':>11} | " + " | ".join(f"beta={b}: lmin/beta^2  ESS" for b in (0.5,2,8)))
rows=[]
for t in [1.0,0.5,0.25,0.125,0.0625,0.03125,0.015625]:
    a=np.cos(t)*u+np.sin(t)*P; b=np.cos(t)*u+np.sin(t)*Qv
    a/=np.linalg.norm(a,axis=1)[:,None]; b/=np.linalg.norm(b,axis=1)[:,None]
    Nm=sum(np.outer(b[i],a[i]) for i in range(3))
    lr=lam_red(list(a)+list(b))
    out=[]
    for beta in (0.5,2,8):
        C,ess=C_of(Nm,beta); ev=np.linalg.eigvalsh(C)
        out.append((ev[0]/beta**2,ess))
    rows.append((t,lr,out))
    print(f"{t:8.5f} {lr:11.4e} | "+" | ".join(f"{x:.3e} {e:9.0f}" for x,e in out))
# fitted exponents lmin ~ lam_red^p
import math
for k,beta in enumerate((0.5,2,8)):
    xs=[math.log(r[1]) for r in rows[-4:]]; ys=[math.log(r[2][k][0]) for r in rows[-4:]]
    p=np.polyfit(xs,ys,1)[0]; print(f"beta={beta}: lmin ~ lam_red^{p:.3f} (last 4 points)")
# isotropic irreducible counterexample: a_i=b_i=e_i
E=np.eye(3); Nm=sum(np.outer(E[i],E[i]) for i in range(3))
lr=lam_red(list(E)+list(E)); C,ess=C_of(Nm,2.0)
print(f"isotropic family a_i=b_i=e_i: lam_red={lr:.4f}, eigenvalues of C at beta=2: {np.linalg.eigvalsh(C)}")
