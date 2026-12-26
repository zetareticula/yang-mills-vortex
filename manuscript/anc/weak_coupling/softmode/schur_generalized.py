"""Gaussian (small-field) Schur margin for the 19-path coarse map, 4D, one colour component.
Fine periodic lattice of side n=L*nc, quadratic Wilson action S=1/2 A^T K A, K=D^T D (D=curl).
Coarse map linearized: v_b = (1/19) sum_r (path sum of A along gamma_{b,r}).
Chart lift u_b = one private (interior) link on each of the 19 lines (Lemma w:lem:chart).
Exact Gaussian effective form  K_eff = H - B,  H = U^T K U,  B = U^T K P (PKP)^+ P K U  (P: proj. onto ker C).
Scalar route: B_sc = gamma^{-1} U^T K P K U, gamma = smallest positive eigenvalue of PKP.
Directions: transverse to coarse gauge orbits and to coarse flat (harmonic) modes.  All quantities scale with beta."""
import numpy as np, itertools, sys
L=int(sys.argv[1]); nc=int(sys.argv[2]); n=L*nc; d=4
sites=list(itertools.product(range(n),repeat=4)); sid={s:i for i,s in enumerate(sites)}
def lk(x,mu): return 4*sid[tuple(c%n for c in x)]+mu
def add(x,mu,s=1): y=list(x); y[mu]+=s; return tuple(c%n for c in y)
NL=4*len(sites)
plaq=[]
for x in sites:
    for mu in range(4):
        for nu in range(mu+1,4):
            row={}
            for l,s in [(lk(x,mu),1),(lk(add(x,mu),nu),1),(lk(add(x,nu),mu),-1),(lk(x,nu),-1)]: row[l]=row.get(l,0)+s
            plaq.append(row)
D=np.zeros((len(plaq),NL))
for i,r in enumerate(plaq):
    for l,s in r.items(): D[i,l]+=s
K=D.T@D
def path_vec(x,steps):
    v=np.zeros(NL); y=x
    for mu,s in steps:
        if s>0: v[lk(y,mu)]+=1; y=add(y,mu,1)
        else: y=add(y,mu,-1); v[lk(y,mu)]-=1
    return v,y
csites=list(itertools.product(range(nc),repeat=4)); cid={s:i for i,s in enumerate(csites)}
C=[];Ul=[]
for X in csites:
    x=tuple(L*c for c in X)
    for mu in range(4):
        T=[nu for nu in range(4) if nu!=mu]
        S=[r for r in itertools.product([-1,0,1],repeat=3) if sum(abs(t) for t in r)<=2]
        assert len(S)==19
        c=np.zeros(NL); u=np.zeros(NL)
        for r in S:
            tr=[(T[i],r[i]) for i in range(3) if r[i]!=0]
            steps=[(nu,s) for nu,s in tr]+[(mu,1)]*L+[(nu,-s) for nu,s in reversed(tr)]
            pv,end=path_vec(x,steps); assert end==add(x,mu,L) or L%n==0
            c+=pv/19
            y=x
            for nu,s in tr: y=add(y,nu,s)
            u[lk(add(y,mu,1),mu)]+=1          # private interior link k=1 of this line
        C.append(c);Ul.append(u)
C=np.array(C);Ul=np.array(Ul).T
assert np.allclose(C@Ul,np.eye(len(C)))
P=np.eye(NL)-C.T@np.linalg.solve(C@C.T,C)
PKP=P@K@P
w,V=np.linalg.eigh(PKP)
tol=1e-8*w.max(); pos=w>tol
gamma=w[pos].min()
PKPp=(V[:,pos]/w[pos])@V[:,pos].T
H=Ul.T@K@Ul
MK=P@K@Ul
B=MK.T@PKPp@MK
Bsc=MK.T@MK/gamma
Keff=H-B
# coarse gauge (gradients) and flat modes
nC=len(csites); G=np.zeros((4*nC,nC))
for X in csites:
    for mu in range(4):
        Y=list(X);Y[mu]=(Y[mu]+1)%nc
        G[4*cid[X]+mu,cid[tuple(Y)]]+=1; G[4*cid[X]+mu,cid[X]]-=1
Hm=np.zeros((4*nC,4))
for X in csites:
    for mu in range(4): Hm[4*cid[X]+mu,mu]=1
Bad=np.hstack([G,Hm]); Uu,sv,_=np.linalg.svd(Bad); r=int((sv>1e-9*sv.max()).sum())
Tr=Uu[:,r:]                                   # orthonormal complement of gauge+flat directions
def mineig(Mx): return np.linalg.eigvalsh(Tr.T@Mx@Tr).min()
print(f"L={L} nc={nc}: fine links {NL}, coarse links {4*nC}, transverse dim {Tr.shape[1]}")
print(f"  gauge/flat directions: max |K_eff| entry there = {np.abs(Keff@Bad).max():.2e}")
print(f"  fibre gamma (smallest positive eig of PKP) = {gamma:.4f}; largest = {w.max():.3f}")
print(f"  h      = lambda_min(H)       on transverse = {mineig(H):.4f}   (lambda_max {np.linalg.eigvalsh(Tr.T@H@Tr).max():.2f})")
print(f"  exact  = lambda_min(H-B)      = {mineig(Keff):.4f}")
print(f"  scalar = lambda_min(H-B_sc)   = {mineig(H-Bsc):.4f}")
print(f"  ||B||  = {np.linalg.eigvalsh(Tr.T@B@Tr).max():.3f},  ||B_sc|| = {np.linalg.eigvalsh(Tr.T@Bsc@Tr).max():.3f}")
# coarse Wilson comparison: coarse curl form
Dc=[]
for X in csites:
    for mu in range(4):
        for nu in range(mu+1,4):
            row=np.zeros(4*nC); Xm=list(X);Xm[mu]=(Xm[mu]+1)%nc; Xn=list(X);Xn[nu]=(Xn[nu]+1)%nc
            row[4*cid[X]+mu]+=1; row[4*cid[tuple(Xm)]+nu]+=1; row[4*cid[tuple(Xn)]+mu]-=1; row[4*cid[X]+nu]-=1
            Dc.append(row)
Dc=np.array(Dc); Kc=Dc.T@Dc
ev=np.linalg.eigvalsh(Tr.T@Kc@Tr); eK=np.linalg.eigvalsh(Tr.T@Keff@Tr)
print(f"  K_eff / coarse-curl ratio on transverse: min {np.min(eK/np.maximum(ev,1e-12)):.4f}  (coarse curl eigs {np.unique(np.round(ev,6))})")
# background-field lift: chart lift corrected by the Gaussian conditional mean
Uh=Ul-PKPp@MK
MKh=P@K@Uh; Hh=Uh.T@K@Uh
print(f"  background lift: ||P K u_h|| = {np.abs(MKh).max():.2e},  lambda_min(H_h) on transverse = {mineig(Hh):.4f}  (= exact margin)")
print(f"  background lift norms ||u_h||^2: {np.round(np.linalg.eigvalsh(Tr.T@Uh.T@Uh@Tr)[[0,-1]],3)} vs chart 19")
import scipy.linalg as sl
g=sl.eigh(Tr.T@Keff@Tr,Tr.T@Kc@Tr,eigvals_only=True)
print("GENERALIZED K_eff vs coarse curl: min",round(g.min(),4),"max",round(g.max(),4))
print("sorted eK",np.unique(np.round(eK,3)),"sorted ev",np.unique(np.round(ev,3)))
