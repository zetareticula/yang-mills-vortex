"""Do the bounds for Phi depend on the reference links?  SU(2), Lc=2.  Compares U_ref(1) with U_ref(V), V random (any plaquettes) and V flat with large holonomy.
Reports: min/max eig of reduced DPhi DPhi^*, l_infty norm of G^-1, max of sum_b|Hess Phi_b(H,H)|/|H|^2 over random H, and reduced stiffness min |d_U H|^2/|H|^2 on ker (flat V only)."""
from ref import *
import scipy.sparse as sp,scipy.sparse.linalg as sl
N=2;Bs=basis(2);Lc=2;n=6;d=3; w=n**np.arange(3,-1,-1)
lid=lambda x,k:4*int((np.array(x)%n)@w)+k
XS=list(itertools.product(range(Lc),repeat=4))
tree=set()
for X in XS:
    for r in itertools.product((-1,0,1),repeat=4):
        if any(r):
            nu=max(i for i in range(4) if r[i]); q=list(r)
            if r[nu]==1:q[nu]=0
            tree.add(lid(3*np.array(X)+np.array(q),nu))
keep=np.array([l for l in range(4*n**4) if l not in tree]); kc=(3*keep[:,None]+np.arange(3)).ravel()
def Tmat(U):
    U=U.reshape(-1,N,N); T=np.zeros((len(XS)*4*d,4*n**4*d)); 
    for bx,X in enumerate(XS):
        for m in range(4):
            A=0;ins=[]
            for o in S:
                g=np.eye(N,dtype=complex);seg=[]
                for (y,k,s) in path(m,o):
                    l=lid(3*np.array(X)+np.array(y),k)
                    if s>0:g=g@U[l];seg.append((l,1,g))
                    else:seg.append((l,-1,g));g=g@U[l].conj().T
                A=A+g/19;ins+=[(l,s,q,q.conj().T@g) for l,s,q in seg]
            x,sg,yh=np.linalg.svd(A);den=sg[:,None]+sg[None];r0=3*(4*bx+m)
            for (l,s,q,rest) in ins:
                M=x.conj().T@(q@Bs@rest)@yh.conj().T*s/19;Y=x@((M-H_(M))/den)@x.conj().T;T[r0:r0+3,3*l:3*l+3]+=-np.einsum('aij,bji->ab',Bs,Y).real
    return T
def Phi(U):
    U=U.reshape(-1,N,N);out=[]
    for X in XS:
        for m in range(4):
            A=0
            for o in S:
                g=np.eye(N,dtype=complex)
                for (y,k,s) in path(m,o):
                    l=U[lid(3*np.array(X)+np.array(y),k)];g=g@(l if s>0 else l.conj().T)
                A=A+g/19
            u,_,vh=np.linalg.svd(A);W=u@vh;out.append(W/np.sqrt(np.linalg.det(W)))
    return np.array(out)
def curlU(U):
    U=U.reshape((n,)*4+(4,N,N));rows=[];cols=[];vals=[];p=0;Ad=lambda g:-np.einsum('aij,bji->ab',Bs,g@Bs@g.conj().T).real
    for x in itertools.product(range(n),repeat=4):
        for a in range(4):
            for b in range(a+1,4):
                e=lambda y,m:tuple((c+(i==m))%n for i,c in enumerate(y)); g=np.eye(N,dtype=complex)
                for (y,k,s) in ((x,a,1),(e(x,a),b,1),(e(x,b),a,-1),(x,b,-1)):
                    if s>0:g=g@U[y][k];M=Ad(g)
                    else:M=-Ad(g);g=g@U[y][k].conj().T
                    l=lid(y,k)
                    for i in range(3):
                        for j in range(3):rows.append(3*p+i);cols.append(3*l+j);vals.append(M[i,j])
                p+=1
    return sp.csr_matrix((vals,(rows,cols)),shape=(3*p,3*4*n**4))
def report(name,V,stiff):
    U=field(V,Lc,N);T=Tmat(U)[:,kc];G=T@T.T;ev=np.linalg.eigvalsh(G);Gi=np.linalg.inv(G);best=0;P0=Phi(U);R=np.random.default_rng(7)
    for t in range(4):
        c=np.zeros(3*4*n**4);sup=[kc,kc[:3],kc[R.permutation(len(kc))[:60]],kc[3000:3090]][t];c[sup]=R.normal(size=len(sup));c/=np.linalg.norm(c);h=np.tensordot(c.reshape(-1,3),Bs,1).reshape((n,)*4+(4,N,N));e=1e-2
        a=Phi(U@la.expm(e*h));b=Phi(U@la.expm(-e*h));acc=(a@H_(P0)-P0@H_(b));acc=(acc-H_(acc))/2;  # second difference in the Lie algebra
        s2=(a@H_(P0)+b@H_(P0));s2=(s2-H_(s2))/2/e**2;best=max(best,np.sqrt((abs(s2)**2).sum((-1,-2))).sum())
    line="%-28s |links-1| max %.2f  G in [%.4f, %.4f]  |G^-1|_inf %.1f  sum_b|HessPhi(H,H)| %.3f"%(name,np.linalg.norm(U-np.eye(N),ord=2,axis=(-2,-1)).max(),ev[0],ev[-1],abs(Gi).sum(1).max(),best)
    if stiff:
        C=curlU(U)[:,kc];K=(C.T@C).toarray();q,_=np.linalg.qr(T.T);PK=K-q@(q.T@K);PK=PK-(PK@q)@q.T;PK=(PK+PK.T)/2+50*q@q.T;line+="  reduced stiffness %.4f"%sl.eigsh(PK,k=1,sigma=0.,which='LM',return_eigenvectors=False)[0]
    print(line,flush=True)
if __name__=="__main__":
    one=np.zeros((Lc,)*4+(4,N,N),complex);one[...]=np.eye(N);rg=np.random.default_rng(11)
    report("V=1",one,True)
    fl=one.copy()
    for m,t in enumerate((.9,-1.3,.4,2.1)):fl[...,m,:,:]=np.diag([np.exp(1j*t),np.exp(-1j*t)])
    k=la.expm(np.tensordot(rg.normal(size=(Lc,)*4+(3,))*2,Bs,1))
    for m in range(4):fl[...,m,:,:]=k@fl[...,m,:,:]@H_(np.roll(k,-1,m))
    report("V flat, large holonomy",fl,True)
    for i in range(2):report("V random (large plaquettes)",la.expm(np.tensordot(rg.normal(size=(Lc,)*4+(4,3))*1.5,Bs,1)),False)
