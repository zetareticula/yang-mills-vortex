# Check the strip identity  E_{non-private links}[ prod_{p in T} Tr U_p ] = N^{-2} Tr( boundary loop with private links -> path holonomies G )
# for every translation class of 3-plaquette strips with a bond cycle (36 classes), SU(2), G fixed Haar.
import numpy as np, sys, itertools, pickle
from mc_strip import *
import mc_strip
sols=pickle.load(open('/tmp/w/sols3.pkl','rb'))
def bonds_of(S):
    B=set()
    for p in S:
        for (y,mu) in plaq_links(*p):
            if is_private(y,mu): x0,r=owner(y,mu); B.add((x0,mu))
    return B
def has_cycle(B):
    par={}
    def f(x):
        while par.setdefault(x,x)!=x: par[x]=par[par[x]]; x=par[x]
        return x
    for (x0,mu) in B:
        y0=add(x0,E(mu,3)); a,b=f(x0),f(y0)
        if a==b: return True
        par[a]=b
    return False
def canon(S):
    best=None
    for p in S:
        sh=tuple(-3*(c//3) for c in p[0]); T=tuple(sorted((add(q[0],sh),q[1],q[2]) for q in S))
        if best is None or T<best: best=T
    return best
classes=sorted(set(canon(S) for S in sols if has_cycle(bonds_of(S))))
def boundary(T):
    # oriented plaquette loops; cancel interior links
    cnt={}
    order=[]
    for (x,a,b) in T:
        for (l,s) in [((x,a),1),((add(x,E(a)),b),1),((add(x,E(b)),a),-1),((x,b),-1)]:
            cnt.setdefault(l,0); cnt[l]+=s
    bd={l:s for l,s in cnt.items() if s!=0}
    return bd
def boundary_cycle(bd):
    # chain the boundary links into a cyclic oriented sequence
    def ends(l,s):
        (y,mu)=l; a,b=y,add(y,E(mu))
        return (a,b) if s>0 else (b,a)
    items=list(bd.items()); start=items[0]; seq=[start]; cur=ends(*start)[1]; used={start[0]}
    while len(seq)<len(items):
        for l,s in items:
            if l in used: continue
            if ends(l,s)[0]==cur: seq.append((l,s)); used.add(l); cur=ends(l,s)[1]; break
        else: raise Exception('no chain')
    return seq
class Fixed(mc_strip.Sampler):
    def bond_g(self,bd):
        if bd in self.g: return self.g[bd]
        x0,mu=bd; tr=[n for n in range(4) if n!=mu]; rs=[]
        for t in itertools.product((-1,0,1),repeat=3):
            if sum(map(abs,t))<=2: rs.append({tr[i]:t[i] for i in range(3)})
        gs=[np.broadcast_to(haar(1),(self.M,2,2)).copy() for _ in rs]
        self.g[bd]=(rs,gs); return self.g[bd]
M=int(float(sys.argv[1])) if len(sys.argv)>1 else 100000
bad=0
for T in classes:
    S=Fixed(M,{})
    prod=np.ones(M)
    for p in T: prod=prod*np.real(np.trace(S.plaq(p),axis1=1,axis2=2))
    est,err=prod.mean(),prod.std()/np.sqrt(M)
    seq=boundary_cycle(boundary(T))
    word=np.eye(2,dtype=complex)[None]
    npriv=0
    for l,s in seq:
        if is_private(*l):
            npriv+=1
            G=S.u(*l)  # substituted value of the private link itself, not G: need path holonomy G
    # path holonomy G of the private boundary links: G = P u Q  -> read it from bond_g
    word=np.eye(2,dtype=complex)[None]
    for l,s in seq:
        if is_private(*l):
            x0,r=owner(*l); rs,gs=S.bond_g((x0,l[1])); k=[i for i,rr in enumerate(rs) if all(rr[n]==r[n] for n in rr)][0]
            G=gs[k][:1]; word=word@(G if s>0 else np.conj(np.swapaxes(G,1,2)))
    pred=np.real(np.trace(word[0]))/4.0
    ok=abs(est-pred)<4*err
    bad+= (not ok)
    print(T[0],'..', 'nprivate boundary',npriv,'MC %.4f+-%.4f  pred %.4f  %s'%(est,err,pred,'ok' if ok else 'MISMATCH'))
print('mismatches:',bad,'of',len(classes))
