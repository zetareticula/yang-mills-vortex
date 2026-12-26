# SU(2), d=4, L=3: checks the fibre competitor used in the good-coarse-field large-field theorem
import numpy as np, itertools, math
L=3
def mul(a,b):
    a0,a1,a2,a3=np.moveaxis(a,-1,0);b0,b1,b2,b3=np.moveaxis(b,-1,0)
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3,a0*b1+a1*b0+a2*b3-a3*b2,a0*b2-a1*b3+a2*b0+a3*b1,a0*b3+a1*b2-a2*b1+a3*b0],-1)
inv=lambda a:a*np.array([1,-1,-1,-1.])
ONE=np.array([1.,0,0,0])
nrm=lambda q:np.sqrt(2)*np.linalg.norm(q,axis=-1)   # Hilbert-Schmidt
def off(r):return [r]
def stencil(mu):
    T=[i for i in range(4) if i!=mu]; out=[]
    for t in itertools.product((-1,0,1),repeat=3):
        if sum(map(abs,t))<=2:
            v=[0]*4
            for i,s in zip(T,t): v[i]=s
            out.append(tuple(v))
    return out
def path(mu,r):   # list of (offset of base, dir, orientation, is_designated)
    P=[];x=[0]*4;tr=[(i,r[i]) for i in range(4) if r[i]]
    for i,s in tr:
        if s>0:P.append((tuple(x),i,1,0));x[i]+=1
        else:x[i]-=1;P.append((tuple(x),i,-1,0))
    for k in range(L):P.append((tuple(x),mu,1,int(k==1)));x[mu]+=1
    for i,s in reversed(tr):
        if s>0:x[i]-=1;P.append((tuple(x),i,-1,0))
        else:P.append((tuple(x),i,1,0));x[i]+=1
    y=[0]*4;y[mu]=L;assert x==y
    return P
def run(m,eps,seed,R=0,smooth=False):
    n=L*m;rng=np.random.default_rng(seed)
    S=np.stack(np.meshgrid(*[np.arange(n)]*4,indexing='ij'),-1)
    U=ONE+eps*rng.normal(size=(4,n,n,n,n,4)) if eps<9 else rng.normal(size=(4,n,n,n,n,4))
    U/=np.linalg.norm(U,axis=-1,keepdims=True)
    # random gauge transformation, and one violently bad patch at the origin cell
    U[:,1,1,1,1]=(lambda q:q/np.linalg.norm(q,axis=-1,keepdims=True))(rng.normal(size=(4,4)))
    g=rng.normal(size=(n,n,n,n,4));g/=np.linalg.norm(g,axis=-1,keepdims=True)
    for d in range(4):U[d]=mul(mul(g,U[d]),inv(np.roll(g,-1,d)))
    cs=np.stack(np.meshgrid(*[np.arange(m)*L]*4,indexing='ij'),-1)
    def hol(U,mu,r):
        q=np.broadcast_to(ONE,cs.shape[:-1]+(4,)).copy()
        for o,d,s,_ in path(mu,r):
            i=tuple(((cs+np.array(o))%n)[...,k] for k in range(4))
            q=mul(q,U[(d,)+i] if s>0 else inv(U[(d,)+i]))
        return q
    def Q(U):
        V=np.stack([sum(hol(U,mu,r) for r in stencil(mu)) for mu in range(4)])
        return V/np.linalg.norm(V,axis=-1,keepdims=True)
    V=Q(U)
    h=np.zeros((n,n,n,n,4));h[...]=ONE
    corner=(S//L)*L
    cur=corner.copy()
    for d in range(4):
        for k in range(L-1):
            go=cur[...,d]<S[...,d]
            i=tuple(cur[...,j] for j in range(4))
            h=np.where(go[...,None],mul(h,U[(d,)+i]),h);cur[...,d]+=go
    G=lambda h,U:np.stack([mul(mul(h,U[d]),inv(np.roll(h,-1,d))) for d in range(4)])
    U1=G(h,U)
    F=np.zeros_like(U);F[...]=ONE
    ci=tuple((S//L)[...,j] for j in range(4))
    for d in range(4):
        cr=(S[...,d]%L)==L-1
        F[d]=np.where(cr[...,None],V[(d,)+ci],ONE)
    # region N_R
    c=S//L;dist=np.max(np.minimum(c,m-c),-1);inC=dist<=R
    N=np.stack([inC|np.roll(inC,-1,d) for d in range(4)])
    N0=N.copy();touched=np.zeros((4,m,m,m,m),bool)
    for mu in range(4):
        for r in stencil(mu):
            for o,d,s,_ in path(mu,r):
                i=tuple(((cs+np.array(o))%n)[...,k] for k in range(4));touched[mu]|=N0[(d,)+i]
    for mu in range(4):
        for r in stencil(mu):
            for o,d,s,z in path(mu,r):
                if z:
                    i=tuple(((cs+np.array(o))%n)[...,k] for k in range(4));N[(d,)+i]|=touched[mu]
    v1=np.where(N[...,None],F,U1)
    for mu in range(4):
        for r in stencil(mu):
            P=path(mu,r);q=hol(v1,mu,r)
            # g=A u B ; want A u' B=V  => u'=A^-1 V B^-1
            A=np.broadcast_to(ONE,q.shape).copy();B=A.copy();seen=0
            for o,d,s,z in P:
                i=tuple(((cs+np.array(o))%n)[...,k] for k in range(4))
                if z:seen=1;I=(d,)+i;continue
                l=v1[(d,)+i] if s>0 else inv(v1[(d,)+i])
                if seen:B=mul(B,l)
                else:A=mul(A,l)
            new=mul(mul(inv(A),V[mu]),inv(B))
            v1[I]=np.where(touched[mu][...,None],new,v1[I])
    v=G(inv(h),v1)
    def plaq(U):
        o=[]
        for a in range(4):
            for b in range(a+1,4):
                p=mul(mul(mul(U[a],np.roll(U[b],-1,a)),inv(np.roll(U[a],-1,b))),inv(U[b]));o.append(1-p[...,0])
        return np.stack(o)
    sU,sv=plaq(U),plaq(v);PN=[];lay=[]
    k=0
    near=dist<=R+4
    for a in range(4):
        for b in range(a+1,4):
            PN.append(N[a]|np.roll(N[b],-1,a)|np.roll(N[a],-1,b)|N[b])
    PN=np.stack(PN)
    out=np.abs(v-U).max(-1)[~N];  sc=[]
    for a in range(4):
        for b in range(a+1,4):
            p=mul(mul(mul(V[a],np.roll(V[b],-1,a)),inv(np.roll(V[a],-1,b))),inv(V[b]));sc.append(1-p[...,0])
    sc=np.stack(sc)
    Pset=[]
    for a in range(4):
        for b in range(a+1,4):
            Pset.append(inC|np.roll(inC,-1,a)|np.roll(inC,-1,b)|np.roll(np.roll(inC,-1,a),-1,b))
    Pset=np.stack(Pset)
    layer=(sU*(~Pset)).sum()
    print(f"m={m} eps={eps}: |Q(v)-V|={np.abs(Q(v)-V).max():.1e}  v=U outside N: {out.max() if out.size else 0:.1e}  "
          f"E_N(U)={(sU*PN).sum():.4g} E_N(v)={(sv*PN).sum():.4g}  layer={layer:.4g} coarse={sc.sum():.4g}  ratio={(sv*PN).sum()/(layer+sc.sum()):.3f} |N|={N.sum()}")
    # F_V path holonomies: number of r whose holonomy involves 1,3,5 coarse bonds
    return
for m,e,s in [(4,0.003,1),(4,0.03,2),(4,0.1,3),(4,0.3,4),(4,10,5),(5,0.03,6)]: run(m,e,s)
cnt={}
for mu in range(4):
    for r in stencil(mu):
        k=sum(1 for o,d,s,z in path(mu,r) if o[d]%L==L-1);cnt[k]=cnt.get(k,0)+1
print("paths by number of crossing links:",{k:v/4 for k,v in cnt.items()})
b=1/80;bp=8*math.log(1+2*math.exp(b))
print("TDSDstrong:",bp,96*math.expm1(1e-21)*math.exp(4*(2+bp))," P1strongall:",96*math.expm1(2e-6)*math.exp(8.4),32*2.1,"<=68", " (2-e^.25)^2=",(2-math.exp(.25))**2, -math.log(2-math.exp(.25)))
