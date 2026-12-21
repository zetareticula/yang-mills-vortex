"""Dislocation check: cool a BPST instanton under the SU(2) Wilson action until it falls through the lattice.
Box of side n with a frozen shell carrying the exact lattice pure gauge g(x)^{-1}g(x+mu), g(x)=x/|x| (winding 1).
Interior links start from the regular-gauge instanton A_mu=(xbar e_mu - x_mu)/(|x|^2+rho^2), U=exp(A(midpoint)).
Action in units s = sum_p (1 - 1/2 tr U_p) / (2 pi^2): continuum instanton s=1; S_W/(8pi^2/g^2) = s.
Records s per sweep, the maximal plaquette angle, and the last value before the fall-through."""
import numpy as np, sys, json
n=int(sys.argv[1]); rho=float(sys.argv[2]); nsweep=int(sys.argv[3])
def qmul(p,q):
    a1,b1,c1,d1=p; a2,b2,c2,d2=q
    return np.stack([a1*a2-b1*b2-c1*c2-d1*d2,a1*b2+b1*a2+c1*d2-d1*c2,a1*c2-b1*d2+c1*a2+d1*b2,a1*d2+b1*c2-c1*b2+d1*a2])
def qdag(p): return np.stack([p[0],-p[1],-p[2],-p[3]])
def qexp(v):
    th=np.sqrt((v**2).sum(0)); s=np.where(th>1e-15,np.sin(th)/np.where(th>1e-15,th,1),1.0)
    return np.concatenate([np.cos(th)[None],s*v])
c=(n-1)/2.0
X=np.stack(np.meshgrid(*[np.arange(n)-c]*4,indexing='ij'))   # (4,n,n,n,n): quaternion components = coordinates
def gfield(Y): return Y/np.sqrt((Y**2).sum(0))
E=np.eye(4)
U=np.zeros((4,4)+(n,)*4)
shell=np.zeros((n,)*4,bool)
for mu in range(4): shell|=(np.arange(n)[[None if k!=mu else slice(None) for k in range(4)]]%(n-1)==0) if False else False
idx=np.indices((n,)*4); shell=((idx==0)|(idx==n-1)).any(0)
for mu in range(4):
    Ym=X.copy(); Ym[mu]+=0.5
    xb=Ym*np.array([1,-1,-1,-1])[:,None,None,None,None]
    em=E[mu][:,None,None,None,None]*np.ones_like(Ym)
    A=qmul(xb,em); A[0]-=Ym[mu]; A/=((Ym**2).sum(0)+rho**2)
    Uin=qexp(A[1:])
    Yp=X.copy(); Yp[mu]+=1
    Ubd=qmul(qdag(gfield(X)),gfield(Yp))
    fro=shell|np.roll(shell,-1,axis=mu)            # link touches the shell
    U[mu]=np.where(fro[None],Ubd,Uin)
frozen=[shell|np.roll(shell,-1,axis=mu) for mu in range(4)]
par=idx.sum(0)%2
def sh(A,mu,k): return np.roll(A,-k,axis=mu+1)
def staple(mu):
    S=np.zeros_like(U[mu])
    for nu in range(4):
        if nu==mu: continue
        S+=qmul(qmul(sh(U[nu],mu,1),qdag(sh(U[mu],nu,1))),qdag(U[nu]))
        b=sh(U[nu],nu,-1)
        S+=qmul(qmul(qdag(sh(b,mu,1)),qdag(sh(U[mu],nu,-1))),b)
    return S
def plaqs():
    out=[];inner=[]
    for mu in range(4):
        for nu in range(mu+1,4):
            P=qmul(qmul(U[mu],sh(U[nu],mu,1)),qmul(qdag(sh(U[mu],nu,1)),qdag(U[nu])))
            out.append(P[0])
            # plaquette counted if it is not entirely in the frozen region and does not wrap
            inner.append(~(shell|np.roll(shell,-1,axis=mu)|np.roll(shell,-1,axis=nu)|np.roll(np.roll(shell,-1,axis=mu),-1,axis=nu)) | True)
    return out
def action():
    tot=0.0; mx=0.0
    for mu in range(4):
        for nu in range(mu+1,4):
            P=qmul(qmul(U[mu],sh(U[nu],mu,1)),qmul(qdag(sh(U[mu],nu,1)),qdag(U[nu])))
            # exclude plaquettes that wrap around the periodic array (they touch both x=0 and x=n-1)
            ok=np.ones((n,)*4,bool)
            ok&=np.arange(n)[(slice(None),)+(None,)*3].swapaxes(0,mu)<n-1 if False else True
            m=np.ones((n,)*4,bool); 
            sl=[slice(None)]*4; sl[mu]=n-1; m[tuple(sl)]=False; sl=[slice(None)]*4; sl[nu]=n-1; m[tuple(sl)]=False
            tot+=(1-P[0])[m].sum(); mx=max(mx,np.arccos(np.clip(P[0][m],-1,1)).max())
    return tot/(2*np.pi**2), mx
def qclover():
    # clover field strength F_mn(x) = Im part of average of 4 leaves; q ~ eps_{mnrs} F_mn . F_rs
    F={}
    for mu in range(4):
        for nu in range(mu+1,4):
            P=qmul(qmul(U[mu],sh(U[nu],mu,1)),qmul(qdag(sh(U[mu],nu,1)),qdag(U[nu])))      # leaf at x
            P2=sh(P,mu,-1); P3=sh(sh(P,mu,-1),nu,-1); P4=sh(P,nu,-1)
            # leaves based at x-mu, x-mu-nu, x-nu are parallel-transported only approximately (clover): adequate away from the core
            Cl=(P+P2+P3+P4)/4
            F[(mu,nu)]=Cl[1:]
    m=np.ones((n,)*4,bool)
    for k in range(4):
        sl=[slice(None)]*4; sl[k]=0; m[tuple(sl)]=False; sl[k]=n-1; m[tuple(sl)]=False
    d=lambda a,b:(F[a]*F[b]).sum(0)
    q=8*(d((0,1),(2,3))-d((0,2),(1,3))+d((0,3),(1,2)))
    return q[m].sum()/(16*np.pi**2)
hist=[]
s0,m0=action(); hist.append((0,s0,m0,qclover())); print(f"sweep 0: s={s0:.4f} maxangle={m0:.3f}",flush=True)
for sw in range(1,nsweep+1):
    for mu in range(4):
        for p in (0,1):
            S=staple(mu); Un=qdag(S); Un/=np.sqrt((Un**2).sum(0))
            upd=(par==p)&~frozen[mu]
            U[mu]=np.where(upd[None],Un,U[mu])
    if True:
        s,m=action(); hist.append((sw,s,m,qclover()))
        if sw%100==0: print(f"sweep {sw}: s={s:.4f} maxangle={m:.3f}",flush=True)
json.dump(hist,open(f"coolq_{n}_{rho}.json","w"))
h=np.array(hist); ds=np.diff(h[:,1]); k=np.argmin(ds)
print(f"largest drop between sweeps {h[k,0]:.0f}->{h[k+1,0]:.0f}: s {h[k,1]:.4f} -> {h[k+1,1]:.4f}; max angle before {h[k,2]:.3f}")
