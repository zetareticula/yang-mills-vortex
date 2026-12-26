"""Second derivative of log J, J=sqrt det(DQ DQ^*), full overlapping 19-path map, SU(2), at U=1, in an abelian direction h(l) sigma_3.
At U=1 the Hessian is Ad-invariant, hence delta_ab times a scalar form for SU(2), so one colour suffices."""
import os,sys,itertools,numpy as np; os.environ['JAX_PLATFORMS']='cpu'
import jax,jax.numpy as jnp; jax.config.update('jax_enable_x64',True)
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','fibre')); from fib import path,S
def setup(Lc):
    n=3*Lc; sid=lambda x:int(np.ravel_multi_index(tuple(c%n for c in x),(n,)*4)); nl=4*n**4
    B=[(X,mu) for X in itertools.product(range(Lc),repeat=4) for mu in range(4)]; M=len(B)
    L=np.full((M,19,7),0); G=np.zeros((M,19,7))
    for b,(X,mu) in enumerate(B):
        for r,o in enumerate(S):
            for j,(y,m,s) in enumerate(path(mu,o)): L[b,r,j]=4*sid(3*np.array(X)+np.array(y))+m; G[b,r,j]=s
    return n,nl,B,L,G
def make(Lc):
    n,nl,B,L,G=setup(Lc); M=len(B); L_=jnp.array(L);G_=jnp.array(G); row=np.repeat(np.arange(M),19*7)
    u,inv=np.unique(L[G!=0],return_inverse=True); col=np.zeros(L.shape,int); col[G!=0]=inv.ravel()
    def f(h):
        a=h[L_]*G_; cum=jnp.cumsum(a,2); th=cum[...,-1]; head=jnp.where(G_>0,cum,cum-a)   # angle at the head vertex of the link
        z=jnp.exp(1j*th).mean(1); rho=jnp.abs(z); d=th-jnp.angle(z)[:,None]
        w3=G_*(jnp.cos(d)/rho[:,None])[...,None]/19; wc=G_*(jnp.exp(-1j*d)/rho[:,None])[...,None]*jnp.exp(2j*head)/19
        T3=jnp.zeros((M,len(u))).at[row,col.ravel()].add(w3.ravel()); Tc=jnp.zeros((M,len(u)),complex).at[row,col.ravel()].add(wc.ravel())
        return .5*jnp.linalg.slogdet(T3@T3.T)[1]+jnp.linalg.slogdet(Tc@Tc.conj().T)[1]      # complex pair counts twice, times 1/2
    return n,nl,B,L,G,f
if __name__=="__main__":
    import scipy.sparse as sp,scipy.sparse.linalg as sl
    for Lc in map(int,sys.argv[1:]):
        n,nl,B,L,G,f=make(Lc); M=len(B); g=jax.grad(f); z=jnp.zeros(nl)
        hv=jax.jit(lambda v:jax.jvp(g,(z,),(v,))[1])
        D=sp.coo_matrix(((G/19).ravel(),(np.repeat(np.arange(M),133),L.ravel())),shape=(M,nl)).tocsr()
        DD=np.linalg.inv((D@D.T).toarray()); P=lambda v:v-D.T@(DD@(D@v))
        print("Lc",Lc,"|grad|",float(jnp.abs(g(z)).max()),"min eig DD^*",round(np.linalg.eigvalsh((D@D.T).toarray())[0],5),"1/19=",round(1/19,5))
        A=sl.LinearOperator((nl,nl),matvec=lambda v:np.asarray(hv(jnp.array(v.ravel()))),dtype=float); F=sl.LinearOperator((nl,nl),matvec=lambda v:P(np.asarray(hv(jnp.array(P(v.ravel()))))),dtype=float)
        # |H|^2=-Tr H^2=2 h^2 for H=i h sigma_3 : divide by 2
        for nm,O in (("all directions",A),("fibre directions",F)):
            print("  ",nm,"min",round(sl.eigsh(O,k=1,which='SA',tol=1e-5)[0][0]/2,4),"max",round(sl.eigsh(O,k=1,which='LA',tol=1e-5)[0][0]/2,4),flush=True)
