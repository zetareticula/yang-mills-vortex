# Linearized 19-path constraint for ALL fluctuating links on Z^4, Bloch-reduced over coarse momentum K.
# Abelian per colour component (exact linearization at U=1). Cell = {0..L-1}^4, coarse site at local 0.
import numpy as np, itertools, sys
L=int(sys.argv[1]) if len(sys.argv)>1 else 3
loc=list(itertools.product(range(L),repeat=4)); si={a:i for i,a in enumerate(loc)}; ns=len(loc)
def wrap(x):  # global site -> (cell, local)
    c=tuple(xi//L for xi in x); a=tuple(xi%L for xi in x); return c,a
links=[(a,m) for a in loc for m in range(4)]; li={l:i for i,l in enumerate(links)}; nl=len(links)
plaqs=[(a,m,n) for a in loc for m in range(4) for n in range(m+1,4)]; npq=len(plaqs)
def e(m): v=[0]*4; v[m]=1; return v
def add(x,v,s=1): return tuple(xi+s*vi for xi,vi in zip(x,v))
def linkvec(entries,K,dim):  # entries: list of (global start site, dir, sign) -> Bloch row
    row=np.zeros(dim,complex)
    for x,m,s in entries:
        c,a=wrap(x); row[li[(a,m)]]+=s*np.exp(1j*np.dot(K,c))
    return row
def step(x,m,s):  # oriented step from x by s*e_m ; returns (entry, new x)
    if s>0: return (x,m,1),add(x,e(m))
    y=add(x,e(m),-1); return (y,m,-1),y
def paths(mu):
    tr=[n for n in range(4) if n!=mu]; out=[]
    for r in itertools.product((-1,0,1),repeat=3):
        if sum(map(abs,r))>2: continue
        x=(0,0,0,0); ent=[]; mv=[(tr[i],r[i]) for i in range(3) if r[i]!=0]
        for m,s in mv: en,x=step(x,m,s); ent.append(en)
        for k in range(L): en,x=step(x,mu,1); ent.append(en)
        for m,s in reversed(mv): en,x=step(x,m,-s); ent.append(en)
        assert x==add((0,)*4,e(mu),L); out.append(ent)
    return out
P=[paths(mu) for mu in range(4)]
def ops(K):
    K=np.asarray(K,float)
    D=np.zeros((nl,ns),complex)
    for (a,m),i in li.items():
        c,b=wrap(add(a,e(m))); D[i,si[b]]+=np.exp(1j*np.dot(K,c)); D[i,si[a]]-=1
    C=np.zeros((npq,nl),complex)
    for j,(a,m,n) in enumerate(plaqs):
        C[j]=linkvec([(a,m,1),(add(a,e(m)),n,1),(add(a,e(n)),m,-1),(a,n,-1)],K,nl)
    Q=np.array([sum(linkvec(p,K,nl) for p in P[mu])/19 for mu in range(4)])
    return D,C,Q
def nullspace(A,tol=1e-10):
    u,s,vh=np.linalg.svd(A); r=(s>tol).sum(); return vh[r:].conj().T
def bp_gap(K):
    D,C,Q=ops(K)
    Kq=nullspace(Q)                               # ker DQ
    G0=D[:,[i for i,a in enumerate(loc) if a!=(0,)*4]]   # gauge dw with w(coarse)=0
    # orthonormal basis of ker DQ minus G0
    Gk=np.linalg.qr(Kq.conj().T@G0)[0]            # G0 lies in ker DQ: coordinates in Kq basis
    V=Kq@nullspace(Gk.conj().T)                   # ker DQ ∩ G0^perp
    H=V.conj().T@(C.conj().T@C)@V
    return np.linalg.eigvalsh(H)[0], Kq.shape[1], V.shape[1]
def coarse_eff(K,eps=1e-9):
    D,C,Q=ops(K); A=C.conj().T@C+eps*np.eye(nl)
    G=Q@np.linalg.solve(A,Q.conj().T); return np.sort(np.linalg.eigvalsh(np.linalg.inv(G)))
if __name__=='__main__':
    print('L',L,'sites/cell',ns,'links/cell',nl)
    g0,dk,dv=bp_gap((0,0,0,0)); print(f'K=0: dim ker DQ={dk}, dim(ker DQ / gauge)={dv}, gap={g0:.6f}')
    best=9
    ks=np.linspace(0,np.pi,5)
    for K in itertools.product(ks,repeat=4):
        if list(K)!=sorted(K): continue      # cubic symmetry: K sorted, nonnegative
        g=bp_gap(K)[0]; best=min(best,g)
        if g<=best+1e-12: arg=K
    print('min gap over symmetric grid',round(best,6),'at',np.round(arg,3))
    for t in (0.4,0.2,0.1,0.05):
        print(f'K=({t},0,0,0): gap={bp_gap((t,0,0,0))[0]:.6f}; coarse effective precision eigenvalues {np.round(coarse_eff((t,0,0,0)),5)}; /|2sin(t/2)|^2 ={np.round(coarse_eff((t,0,0,0))/(2*np.sin(t/2))**2,4)}')
