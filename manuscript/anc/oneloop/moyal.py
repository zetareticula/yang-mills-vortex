"""Second method: symbols with the Moyal product, exact to O(flux^2); works at any blocking depth.
s(x->y) = (x_m+y_m)/2 (y_n-x_n): straight-line transport coefficient (Landau gauge A_n = f x_m).
Series are in the flux g through a plaquette of the current site lattice; block series in fc = 9 g."""
import numpy as np, itertools, sys, time
from ol import TREE, OFF
R3=list(itertools.product(range(3),repeat=4))
POS=[p for p in itertools.product([-1,0,1],repeat=4)]
DOF={}
for p in POS:
    for mu in range(4):
        if (p,mu) not in TREE: DOF[(p,mu)]=len(DOF)
ND=len(DOF); assert ND==244
def blk(y): return tuple((c+1)//3 for c in y)
class G:
    def __init__(s,plane): s.m,s.n=plane
    def s(s,x,y): return 0.5*(x[s.m]+y[s.m])*(y[s.n]-x[s.n])
    def path(s,x,steps):
        y=list(x);P=0.;t=[]
        for mu,sg in steps:
            if sg>0: t.append((tuple(y),mu,1,P)); P+= y[s.m] if mu==s.n else 0; y[mu]+=1
            else: y[mu]-=1; P-= y[s.m] if mu==s.n else 0; t.append((tuple(y),mu,-1,P))
        return t,P
def ser(h): return np.array([1,1j*h,-h*h/2])
def wilson_kernel(g,mode='ch'):
    """list (mu2,mu1,r) -> series; element conj(w_l2) K w_l1, r = x1-x2, straight transport removed.
    mode 'ne': neutral with weights cos F -> series 1 - g^2 F^2/2."""
    K={}
    for mu in range(4):
        for nu in range(mu+1,4):
            t,P=g.path((0,0,0,0),[(mu,1),(nu,1),(mu,-1),(nu,-1)])
            for a,(x1,m1,s1,P1) in enumerate(t):
                for b,(x2,m2,s2,P2) in enumerate(t):
                    if mode=='ch':
                        # translate so that link 2 is generic: the coefficient is gauge invariant
                        h=P1-P2-g.s(x2,x1)
                        c=ser(h+(0.5*P if a<b else -0.5*P)) if a!=b else ser(h)*1.0+np.array([0,0,-P*P/8])
                    else: c=np.array([1,0,-P*P/2],complex)
                    key=(m2,m1,tuple(np.subtract(x1,x2))); K[key]=K.get(key,0)+s1*s2*c
    return K
def block_H(g,K,mode='ch'):
    I=[];J=[];Rr=[];V=[]
    dofs=list(DOF); 
    by={}
    for (m2,m1,r),c in K.items(): by.setdefault(m2,[]).append((m1,r,c))
    P=np.array([p for p,_ in dofs]); 
    idx=-np.ones((3,3,3,3,4),int)
    for (p,mu),j in DOF.items(): idx[p[0]+1,p[1]+1,p[2]+1,p[3]+1,mu]=j
    for m2,L in by.items():
        m1=np.array([l[0] for l in L]); r=np.array([l[1] for l in L]); c=np.array([l[2] for l in L])
        for (p,mu),i in DOF.items():
            if mu!=m2: continue
            y=np.array(p)+r; Y=(y+1)//3; q=y-3*Y
            j=idx[q[:,0]+1,q[:,1]+1,q[:,2]+1,q[:,3]+1,m1]; ok=j>=0
            y=y[ok];Yk=Y[ok];cc=c[ok]
            I.append(np.full(ok.sum(),i));J.append(j[ok]);Rr.append(Yk)
            if mode=='ch':
                S=lambda a,b:0.5*(a[...,g.m]+b[...,g.m])*(b[...,g.n]-a[...,g.n])
                x2=np.array(p);Z=np.zeros(4)
                A=S(x2,y)+S(y,3*Yk)-S(x2,Z)-S(Z,3*Yk)
                cc=np.stack([cc[:,0],cc[:,1]+1j*A*cc[:,0],cc[:,2]+1j*A*cc[:,1]-A*A/2*cc[:,0]],1)
            V.append(cc)
    V=np.concatenate(V)*np.array([1,1/9,1/81])
    return np.concatenate(I),np.concatenate(J),np.concatenate(Rr),V
def block_D(g,mode='ch'):
    I=[];J=[];Rr=[];V=[]
    for mu in range(4):
        T=[nu for nu in range(4) if nu!=mu]; o=(0,)*4
        _,P0=g.path(o,[(mu,1)]*3); ph=[]; loc=[]
        for r in OFF(mu):
            tr=[(T[a],r[a]) for a in range(3) if r[a]]
            t,P=g.path(o,tr+[(mu,1)]*3+[(nu,-s) for nu,s in reversed(tr)]); phi=P-P0; ph.append(phi)
            for (y,m1,s,Pl) in t:
                Y=blk(y); q=tuple(a-3*b for a,b in zip(y,Y)); j=DOF.get((q,m1))
                if j is None: continue
                Y3=tuple(3*b for b in Y)
                c=ser(Pl-phi/2+g.s(y,Y3)-g.s(o,Y3)) if mode=='ch' else np.array([1,0,-phi*phi/2],complex)
                loc.append((mu,j,Y,s*c))
        ph=np.array(ph); assert abs(ph.sum())<1e-12
        z2=(ph**2).sum()/19*(1/8 if mode=='ch' else 1/2)      # 1/Z = (1+ z2 g^2)/19
        for i,j,Y,c in loc:
            c=c.copy(); c[2]+=z2*c[0]; I.append(i);J.append(j);Rr.append(Y);V.append(c/19)
    return np.array(I),np.array(J),np.array(Rr),np.array(V)*np.array([1,1/9,1/81])
def sym(op,shape,k,order,der,g):
    I,J,Rr,V=op; w=V[:,order]*np.exp(1j*(Rr@k))
    for a in der: w=w*1j*Rr[:,(g.m,g.n)[a]]
    f=I*shape[1]+J; N=shape[0]*shape[1]
    return (np.bincount(f,w.real,N)+1j*np.bincount(f,w.imag,N)).reshape(shape)
SG=-0.5j            # star: ab + SG fc (a_m b_n - a_n b_m) + ...
KEYS=[(0,()),(0,(0,)),(0,(1,)),(0,(0,0)),(0,(0,1)),(0,(1,1)),(1,()),(1,(0,)),(1,(1,)),(2,())]
def tables(op,shape,k,g): return {q:sym(op,shape,k,q[0],q[1],g) for q in KEYS}
def add_DdD(H,D,t):
    """symbol tables of H + t D^+ * D (star product, first factor D^+)"""
    d=lambda o,x: D[(o,x)]; dg=lambda o,x: D[(o,x)].conj().T
    def star(da,db):  # table with derivatives da,db distributed by Leibniz handled below
        pass
    out={}
    def prod(o1,x1,o2,x2): return dg(o1,x1)@d(o2,x2)
    import itertools as it
    def leib(terms,x):   # apply derivative list x to sum of (coef,o1,x1,o2,x2)
        for a in x: terms=[(c,o1,x1+(a,),o2,x2) for c,o1,x1,o2,x2 in terms]+[(c,o1,x1,o2,x2+(a,)) for c,o1,x1,o2,x2 in terms]
        return terms
    base={0:[(1,0,(),0,())],
          1:[(1,1,(),0,()),(1,0,(),1,()),(SG,0,(0,),0,(1,)),(-SG,0,(1,),0,(0,))],
          2:[(1,2,(),0,()),(1,0,(),2,()),(1,1,(),1,()),(SG,1,(0,),0,(1,)),(-SG,1,(1,),0,(0,)),(SG,0,(0,),1,(1,)),(-SG,0,(1,),1,(0,)),
             (-1/8,0,(0,0),0,(1,1)),(1/4,0,(0,1),0,(0,1)),(-1/8,0,(1,1),0,(0,0))]}
    for (o,x) in KEYS:
        s=0
        for c,o1,x1,o2,x2 in leib(base[o],x): s=s+c*prod(o1,tuple(sorted(x1)),o2,tuple(sorted(x2)))
        out[(o,x)]=H[(o,x)]+t*s
    return out
def Dtables(op,k,g):
    extra=[(1,(0,0)),(1,(0,1)),(1,(1,1)),(0,(0,0,0)),(0,(0,0,1)),(0,(0,1,1)),(0,(1,1,1))]
    return {q:sym(op,(4,ND),k,q[0],q[1],g) for q in KEYS+extra}
GLx,GLw=np.polynomial.legendre.leggauss(44)
def logdet2(A,npt=None,s=None):
    """fc^2 coefficient of tr log_star A at one k (to be averaged over k); interpolation (1-u) s + u A with u=1/(1+e^{-y}) substitution"""
    x,w=GLx,GLw; A0=A[(0,())]; n=len(A0); one=np.eye(n)
    s=1.0; Yc=14.   # reference must be the same constant at every k
    y=Yc*x; u=1/(1+np.exp(-y)); w=w*Yc*u*(1-u); tot=0.
    for ui,wi in zip(u,w):
        B0=np.linalg.inv(ui*A0+(1-ui)*s*one); p=lambda o,x: ui*(A[(o,x)]@B0)
        Pm,Pn,Pmm,Pmn,Pnn=[p(0,x) for x in KEYS_x]; Q,Qm,Qn,Rr=p(1,()),p(1,(0,)),p(1,(1,)),p(2,())
        E=Q-SG*(Pm@Pn-Pn@Pm)
        # derivatives: d_i P_j = P_ij - P_j P_i
        d=lambda Pij,Pj,Pi: Pij-Pj@Pi
        mPm=d(Pmm,Pm,Pm); mPn=d(Pmn,Pn,Pm); nPm=d(Pmn,Pm,Pn); nPn=d(Pnn,Pn,Pn)
        Em=Qm-Q@Pm-SG*(mPm@Pn+Pm@mPn-mPn@Pm-Pn@mPm)
        En=Qn-Q@Pn-SG*(nPm@Pn+Pm@nPn-nPn@Pm-Pn@nPm)
        F=-Q@E+Rr+SG*(Pm@(Pn@E-En)-Pn@(Pm@E-Em)-Qm@Pn+Qn@Pm)-(Pmm@(2*Pn@Pn-Pnn)-2*Pmn@(Pm@Pn+Pn@Pm-Pmn)+Pnn@(2*Pm@Pm-Pmm))/8
        AB=(A0-s*one)@B0
        tot+=wi*(np.trace(Rr)/ui-np.einsum('ij,ji',Q/ui,E)-np.einsum('ij,ji',AB,F)).real
    return tot
KEYS_x=[(0,),(1,),(0,0),(0,1),(1,1)]
def fder(X,a,g):       # spectral derivative on the odd grid, X shape (n,n,n,n,...)
    n=X.shape[0]; ax=(g.m,g.n)[a]; r=np.fft.fftfreq(n,1/n); sh=[1]*X.ndim; sh[ax]=n
    return np.fft.fft(np.fft.ifft(X,axis=ax)*0+np.fft.ifft(X,axis=ax)*(1j*(-r).reshape(sh)),axis=ax) if False else np.fft.ifft(np.fft.fft(X,axis=ax)*(1j*r).reshape(sh),axis=ax)
def gstar(a,b,g):      # series star product on the grid
    f=lambda X,x: X if x==() else f(fder(X,x[0],g),x[1:])
    o0=a[0]@b[0]; am,an,bm,bn=f(a[0],(0,)),f(a[0],(1,)),f(b[0],(0,)),f(b[0],(1,))
    o1=a[1]@b[0]+a[0]@b[1]+SG*(am@bn-an@bm)
    o2=a[2]@b[0]+a[1]@b[1]+a[0]@b[2]+SG*(f(a[1],(0,))@bn-f(a[1],(1,))@bm+am@f(b[1],(1,))-an@f(b[1],(0,))) \
       -(f(a[0],(0,0))@f(b[0],(1,1))-2*f(a[0],(0,1))@f(b[0],(0,1))+f(a[0],(1,1))@f(b[0],(0,0)))/8
    return [o0,o1,o2]
def ginv(a,g):
    b0=np.linalg.inv(a[0]); z=np.zeros_like(b0)
    b1=-b0@gstar(a,[b0,z,z],g)[1]; b2=-b0@gstar(a,[b0,b1,z],g)[2]
    return [b0,b1,b2]
def gtables(a,g):
    f=lambda X,x: X if x==() else f(fder(X,x[0],g),x[1:])
    return {q:f(a[q[0]],q[1]) for q in KEYS}
T=4.
def step(g,K,nk,want_kernel=True,verbose=False):
    """one blocking step for the charged mode. returns (fc^2 coefficient of log det per block, new kernel, zero-flux data)"""
    Hop=block_H(g,K); Dop=block_D(g); n=nk; ks=2*np.pi*np.arange(n)/n
    X=[np.zeros((n,)*4+(ND,4),complex) for _ in range(3)]; Dd=[np.zeros((n,)*4+(ND,4),complex) for _ in range(3)]
    Dg=[np.zeros((n,)*4+(4,ND),complex) for _ in range(3)]
    tot=0.; store={}
    M1=np.zeros((n,)*4+(ND,4),complex)
    import tempfile,os
    B0s=np.lib.format.open_memmap(tempfile.mktemp(dir='/tmp'),'w+',np.complex64 if False else complex,(n**4,ND,ND)) if n<=5 else None
    # pass 1: log det and X0
    lst=list(itertools.product(range(n),repeat=4)); tabs={}
    for q in lst:
        k=ks[list(q)]; D=Dtables(Dop,k,g); H=tables(Hop,(ND,ND),k,g); M=add_DdD(H,D,T)
        if q<=tuple((-a)%n for a in q):
            w=1 if q==tuple((-a)%n for a in q) else 2; tot+=w*logdet2(M)
        for o in range(3): Dg[o][q]=D[(o,())]; Dd[o][q]=D[(o,())].conj().T
        X[0][q]=np.linalg.solve(M[(0,())],Dd[0][q])
    ld=tot/n**4
    # pass 2, 3: X1, X2 by order-by-order solution of M*X = D^+
    f=lambda Y,x: Y if x==() else f(fder(Y,x[0],g),x[1:])
    X0m,X0n=f(X[0],(0,)),f(X[0],(1,)); X0mm,X0mn,X0nn=f(X[0],(0,0)),f(X[0],(0,1)),f(X[0],(1,1))
    for p in (1,2):
        if p==2: X1m,X1n=f(X[1],(0,)),f(X[1],(1,))
        for q in lst:
            k=ks[list(q)]; D=Dtables(Dop,k,g); M=add_DdD(tables(Hop,(ND,ND),k,g),D,T); a=lambda o,x=():M[(o,x)]
            if p==1: rhs=Dd[1][q]-a(1)@X[0][q]-SG*(a(0,(0,))@X0n[q]-a(0,(1,))@X0m[q])
            else: rhs=Dd[2][q]-a(2)@X[0][q]-a(1)@X[1][q]-SG*(a(1,(0,))@X0n[q]-a(1,(1,))@X0m[q]+a(0,(0,))@X1n[q]-a(0,(1,))@X1m[q]) \
                      +(a(0,(0,0))@X0nn[q]-2*a(0,(0,1))@X0mn[q]+a(0,(1,1))@X0mm[q])/8
            X[p][q]=np.linalg.solve(a(0),rhs)
    N=gstar(Dg,X,g); tb=gtables(N,g)
    ldN=np.mean([logdet2({kk:v[q] for kk,v in tb.items()}) for q in lst])
    Kn=ginv(N,g); Kn[0]=Kn[0]-T*np.eye(4)
    ker={}
    r=np.fft.fftfreq(n,1/n).astype(int)
    if want_kernel:
        Kr=[np.fft.fftn(x,axes=(0,1,2,3))/n**4 for x in Kn]   # K(k)=sum_r K_r e^{ikr}
        for q in lst:
            rr=tuple(r[a] for a in q)
            for m2 in range(4):
                for m1 in range(4): ker[(m2,m1,rr)]=np.array([Kr[o][q][m2,m1] for o in range(3)])
    return ld+ldN,ld,ldN,ker,Kn
