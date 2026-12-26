"""Exact quadratic form of log J at U=1 (SU(2), one colour), matrix-free.  value = Hess log J(H,H)/|H|^2, |H|^2=-Tr H^2.
q = 3 sum_b v_b - 1/2 sum_r xh_r d_r^2 - sum_e x_e phi_e^2 + Tr(G^-1 A A^T) + 1/2 Tr(G^-1(K-K^T)G^-1(K-K^T)),  K=A D^T
(derived from T_3=D+delta_3, T_c=D+iA+B; see the note)."""
import sys,itertools,numpy as np,scipy.sparse as sp,scipy.sparse.linalg as sl
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','fibre')); from fib import path,S
class Q:
    def __init__(s,Lc):
        n=3*Lc; w=n**np.arange(3,-1,-1); s.nl=nl=4*n**4; Bs=[(X,m) for X in itertools.product(range(Lc),repeat=4) for m in range(4)]; s.M=M=len(Bs)
        P=[[path(m,o) for o in S] for m in range(4)]; E=[];rows=[];cols=[];vals=[]; dr=[];dc=[];dv=[]; e=0
        for b,(X,m) in enumerate(Bs):
            for r,pp in enumerate(P[m]):
                lk=[(4*int(((3*np.array(X)+np.array(y))%n)@w)+k,g) for y,k,g in pp]; R=19*b+r
                for j,(l,g) in enumerate(lk):
                    E.append((b,R,l,g)); up=lk[:j+1] if g>0 else lk[:j]
                    for (q,a) in up: rows.append(e);cols.append(q);vals.append(2.*a)
                    e+=1
                for (q,a) in lk: dr.append(R);dc.append(q);dv.append(float(a))
        E=np.array(E); s.b,s.R,s.l,s.g=E.T; Ne=len(E)
        Th=sp.csr_matrix((dv,(dr,dc)),shape=(19*M,nl)); Av=sp.csr_matrix((np.ones(19*M)/19,(np.arange(19*M),np.arange(19*M)//19)),shape=(19*M,M))
        s.De=(Th-sp.csr_matrix((np.ones(19*M),(np.arange(19*M),np.arange(19*M)//19)),shape=(19*M,M))@(Av.T@Th)).tocsr()
        s.Ph=(sp.csr_matrix((vals,(rows,cols)),shape=(Ne,nl))-s.De[s.R]).tocsr()
        s.D=sp.csr_matrix((s.g/19.,(s.b,s.l)),shape=(M,nl)); s.D.sum_duplicates(); G=(s.D@s.D.T).toarray(); s.G=G; s.Gi=np.linalg.inv(G)
        X=(s.D.T@s.Gi).T                 # M x nl
        s.x=s.g/19.*np.asarray(X)[s.b,s.l]; s.xh=np.bincount(s.R,s.x,19*M); s.X=np.asarray(X)
    def hv(s,h):                         # gradient of q
        d=s.De@h; p=s.Ph@h; g=s.De.T@(3*d/19-s.xh*d)-2*(s.Ph.T@(s.x*p))
        A=sp.csr_matrix((s.g/19.*p,(s.b,s.l)),shape=(s.M,s.nl)); K=(s.D@A.T).T.toarray() if sp.issparse(s.D@A.T) else (s.D@A.T).T
        GA=(A.T@s.Gi).T; N=s.Gi@(K-K.T)@s.Gi          # Tr(G^-1 (K-K^T) G^-1 (K-K^T))/2 ; d/dK = 2 N^T... N antisymmetric
        dA=2*np.asarray(GA)-2*np.asarray((s.D.T@N.T).T)
        g+=s.Ph.T@(s.g/19.*dA[s.b,s.l]); return g
    def q(s,h): return .5*h@s.hv(h)
if __name__=="__main__":
    import time
    for Lc in map(int,sys.argv[1:]):
        o=Q(Lc); t=time.time(); P=lambda v:v-o.D.T@(o.Gi@(o.D@v))
        if Lc<=1:
            from jhess import make; import jax.numpy as jnp
            f=make(Lc)[-1]; h=np.random.default_rng(0).normal(size=o.nl); e=1e-3
            print("check q vs log J:",(float(f(jnp.array(e*h)))+float(f(jnp.array(-e*h)))-2*float(f(jnp.zeros(o.nl))))/(2*e*e),o.q(h))
        cnt=np.zeros(o.nl,int); 
        for (b,l) in set(zip(o.b.tolist(),o.l.tolist())): cnt[l]+=1
        F=sl.LinearOperator((o.nl,)*2,matvec=lambda v:P(o.hv(P(v.ravel())))/2,dtype=float); A=sl.LinearOperator((o.nl,)*2,matvec=lambda v:o.hv(v.ravel())/2,dtype=float)
        k=dict(k=1,return_eigenvectors=False,tol=1e-4,ncv=30)
        print("Lc",Lc,"min eig G",round(np.linalg.eigvalsh(o.G)[0],5),"kappa=max bonds per link",cnt.max(),"| all: max",round(sl.eigsh(A,which='LA',**k)[0],4),"| fibre: max",round(sl.eigsh(F,which='LA',**k)[0],4),flush=True)
        for nm,O in (("all",A),("fibre",F)):
            try: print("    min on",nm,round(sl.eigsh(O,which='SA',k=1,return_eigenvectors=False,tol=1e-3,ncv=60,maxiter=6)[0],5),flush=True)
            except sl.ArpackNoConvergence as x: print("    min on",nm,"not converged",x.eigenvalues)
        print("   time",round(time.time()-t))
