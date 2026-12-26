"""Reference field U0(V): intra-block links 1, every link crossing from block X to X+mu equals V_{X,mu} (centred blocks).
Checks Phi(U0)=V with all 19 paths equal to V_b, plaquettes, and the explicit Hessian bound for S."""
import sys,itertools,numpy as np,scipy.linalg as la
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','fibre')); sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','jacobian')); from fib import path,S
def basis(N):
    B=[]
    for i in range(N):
        for j in range(i+1,N):
            a=np.zeros((N,N),complex);a[i,j]=1;a[j,i]=-1;B.append(a/2**.5); a=np.zeros((N,N),complex);a[i,j]=a[j,i]=1j;B.append(a/2**.5)
    for k in range(1,N): B.append(np.diag([1j]*k+[-1j*k]+[0]*(N-k-1))/np.sqrt(k*(k+1)))
    return np.array(B)
H_=lambda A:np.swapaxes(A.conj(),-1,-2); rng=np.random.default_rng(4)
def field(V,Lc,N):
    n=3*Lc; U=np.zeros((n,)*4+(4,N,N),complex); U[...]=np.eye(N)
    for x in itertools.product(range(n),repeat=4):
        for m in range(4):
            if x[m]%3==1: U[x][m]=V[tuple(((c+1)//3)%Lc for c in x)][m]
    return U
def plaqs(U):
    out=[]
    for a in range(4):
        for b in range(a+1,4): out.append(U[...,a,:,:]@np.roll(U[...,b,:,:],-1,a)@H_(np.roll(U[...,a,:,:],-1,b))@H_(U[...,b,:,:]))
    return np.array(out)
act=lambda U:(1-np.trace(plaqs(U),axis1=-2,axis2=-1).real/U.shape[-1]).sum()
for N in ((2,3) if __name__=="__main__" else ()):
    Bs=basis(N); Lc=2; n=6
    V=la.expm(np.tensordot(rng.normal(size=(Lc,)*4+(4,N*N-1))*1.5,Bs,1)); U=field(V,Lc,N); e=0
    for X in itertools.product(range(Lc),repeat=4):
        for m in range(4):
            for o in S:
                g=np.eye(N,dtype=complex)
                for (y,k,s) in path(m,o):
                    l=U[tuple((3*a+b)%n for a,b in zip(X,y))][k]; g=g@(l if s>0 else l.conj().T)
                e=max(e,abs(g-V[X][m]).max())
    nf=np.linalg.norm(plaqs(U)-np.eye(N),ord=2,axis=(-2,-1)).ravel(); nc=np.linalg.norm(plaqs(V)-np.eye(N),ord=2,axis=(-2,-1)).ravel()
    print("SU(%d): max |g_{b,r}-V_b| = %.1e over all bonds, 19 paths; fine plaquettes: %d nontrivial of %d (coarse %d); same max: %.6f %.6f"%(N,e,(nf>1e-9).sum(),nf.size,nc.size,nf.max(),nc.max()))
    # Hessian of S/beta along geodesics vs  (1/N)[(1-e^2/2)|d_U H|^2 - 18 e |H|^2]
    for eps in (.02,.1,.3):
        W=la.expm(eps*np.tensordot(rng.normal(size=(n,)*4+(4,N*N-1)),Bs,1)); h=np.tensordot(rng.normal(size=(n,)*4+(4,N*N-1)),Bs,1); h/=np.sqrt((abs(h)**2).sum()); t=1e-3
        f=[act(W@la.expm(s*h)) for s in (t,0,-t)]; hs=(f[0]+f[2]-2*f[1])/t**2; ep=np.linalg.norm(plaqs(W)-np.eye(N),ord=2,axis=(-2,-1)).max()
        dP=(plaqs(W@la.expm(t*h))-plaqs(W@la.expm(-t*h)))/(2*t); dH=(abs(dP)**2).sum()
        print("   eps_p=%.3f  Hess S/beta=%.4f  lower bound=%.4f"%(ep,hs,((1-ep**2/2)*dH-18*ep)/N))
