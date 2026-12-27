"""One-loop coefficient of the 19-path blocking map (L=3, d=4), constant Cartan flux.
Cell: q x 1 x 1 x 1 coarse sites (q along plane direction m), Bloch momenta k, fine flux f per plaquette in plane (m,n).
Charged mode (root charge 1) in the frame U' = exp(X_l) U_l; neutral mode with reweighted plaquettes/paths."""
import numpy as np, itertools, scipy.sparse as sp, scipy.linalg as sl
L=3
OFF=lambda mu:[r for r in itertools.product([-1,0,1],repeat=3) if sum(map(abs,r))<=2]
def tree_links():
    T=set()
    for r in itertools.product([-1,0,1],repeat=4):
        y=[0]*4
        for mu in range(4):
            if r[mu]:
                z=list(y); z[mu]+=r[mu]; a=min(y[mu],z[mu]); w=list(y); w[mu]=a; T.add((tuple(w),mu)); y=z
    return T
TREE=tree_links(); assert len(TREE)==80
class Cell:
    def __init__(s,q,plane):
        s.q=q; s.m,s.n=plane; s.dim=[3]*4; s.dim[s.m]=3*q
        s.idx={}; 
        for x in itertools.product(*[range(d) for d in s.dim]):
            for mu in range(4):
                c=tuple(((xi+1)%3)-1 for xi in x)   # position in centred block
                if (c,mu) not in TREE: s.idx[(x,mu)]=len(s.idx)
        assert len(s.idx)==244*q
    def A(s,x,mu,f):                    # Landau gauge on the covering lattice: A_n = f x_m
        return f*x[s.m] if mu==s.n else 0.
    def red(s,x,f,k):
        """w(x) = phase * w(x reduced)"""
        x=list(x); ph=0.
        for mu in range(4):
            t=x[mu]//s.dim[mu]; x[mu]-=t*s.dim[mu]; ph+=k[mu]*t*(s.dim[mu]//3)
            if mu==s.m: tm=t
        # translation by W=dim[m]*t in m changes A_n by f W: compensating gauge function exp(-i f W x_n)
        return tuple(x),ph,tm
    def path(s,x,steps,f,out,c,ch):
        """ordered list of (dof, coefficient) of Xtilde along a path; background phase; ch charge of the mode"""
        y=list(x); P=0.; terms=[]
        def add(y,mu,sgn,P):
            xr,ph,tm=s.red(y,f,out)
            # gauge function for the m-wrap evaluated at the (unwrapped) starting site
            g=-ch*f*tm*s.dim[s.m]*y[s.n]
            j=s.idx.get((xr,mu))
            if j is not None: terms.append((j,sgn*np.exp(1j*(ch*P+ph+g))))
        for mu,sg in steps:
            if sg>0:
                add(y,mu,1,P); P+=s.A(y,mu,f); y[mu]+=1
            else:
                y[mu]-=1; P-=s.A(y,mu,f); add(y,mu,-1,P)
        return terms,P
    def build(s,f,k,ch=1,dw=0.):
        """returns H (action form: S2 = 1/2 w^* H w up to beta/N), D (4q x dof). ch=1: charged with charge 1 flux f.
        ch=0: neutral; dw = eigenvalue theta, weights cos(theta F), cos(theta phi)."""
        nd=len(s.idx); H=sp.lil_matrix((nd,nd),dtype=complex); R=[];C=[];V=[]
        for x in itertools.product(*[range(d) for d in s.dim]):
            for mu in range(4):
                for nu in range(mu+1,4):
                    t,P=s.path(x,[(mu,1),(nu,1),(mu,-1),(nu,-1)],f,k,None,ch)
                    if ch==0: wd=wo=np.cos(dw*P)
                    else: wd=np.cos(P/2); wo=np.exp(1j*P/2)
                    # Re sum_{l<m} wo w_l conj(w_m)
                    for a in range(len(t)):
                        for b in range(len(t)):
                            j1,c1=t[a]; j2,c2=t[b]
                            z = wd if a==b else (wo if a<b else np.conj(wo))
                            R.append(j2);C.append(j1);V.append(z*c1*np.conj(c2))
        H=sp.csr_matrix((V,(R,C)),shape=(nd,nd)).toarray()
        D=np.zeros((4*s.q,nd),complex)
        for i in range(s.q):
            X=[0]*4; X[s.m]=3*i
            # block centres sit at multiples of 3; reduced coordinates 0,1,2 with 2 = -1
            for mu in range(4):
                T=[nu for nu in range(4) if nu!=mu]; Z=0.
                _,P0=s.path(X,[(mu,1)]*3,f,k,None,ch)
                for r in OFF(mu):
                    tr=[(T[a],r[a]) for a in range(3) if r[a]]
                    t,P=s.path(X,tr+[(mu,1)]*3+[(nu,-g) for nu,g in reversed(tr)],f,k,None,ch)
                    phi=P-P0
                    if ch==0: w=np.cos(dw*phi); Z+=w
                    else: w=np.exp(-1j*phi/2); Z+=np.cos(phi/2)
                    for j,c in t: D[4*i+mu,j]+=w*c
                D[4*i+mu]/=Z
        assert abs(H-H.conj().T).max()<1e-12
        return H,D
def logdet(H,D,t=4.):
    M=H+t*D.conj().T@D
    c=sl.cholesky(M,lower=True); ld=2*np.log(np.diag(c).real).sum()
    Y=sl.solve_triangular(c,D.conj().T,lower=True); G=Y.conj().T@Y
    return ld+np.linalg.slogdet(G)[1]
