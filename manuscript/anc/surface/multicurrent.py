# Exact checks on 2D tori. (1) identity G(j)=sum_{dc=j}Rh/sum_{dc=0}Rh for ALL 1-chains j (contractible, winding, not closed), two different extensions of R; N composite.
# (2) annihilator(ker delta)=im boundary. (3) planar filling number a(j)=min_k #{p: n w(p)+k != 0}.
import numpy as np, itertools
rng=np.random.default_rng(0)
def run(N,L1,L2):
    S=[(x,y) for x in range(L1) for y in range(L2)]; lk={(s,m):i for i,(s,m) in enumerate((s,m) for s in S for m in (0,1))}; n=len(lk); D=np.zeros((len(S),n),int)
    for p,(x,y) in enumerate(S):
        D[p,lk[((x,y),0)]]+=1; D[p,lk[(((x+1)%L1,y),1)]]+=1; D[p,lk[((x,(y+1)%L2),0)]]-=1; D[p,lk[((x,y),1)]]-=1
    z=np.exp(2j*np.pi/N); T=np.array(list(itertools.product(range(N),repeat=n)),np.int16); C2=np.array(list(itertools.product(range(N),repeat=len(S))),np.int16)
    key=lambda A,b: (A.astype(np.int64)@(N**np.arange(A.shape[1])))
    F=(T@D.T)%N; kF=key(F,N); k2=key(C2,N); img=np.zeros(N**len(S),bool); img[kF]=True
    base=np.exp(rng.normal(size=N**len(S))); ch=z**((C2@C2.T)%N)
    res=[]
    for ext in range(2):
        R=np.where(img,base,rng.normal(size=len(base))+1j*rng.normal(size=len(base))) # arbitrary complex extension off coboundaries
        Rk=R[k2]; Rh=ch@Rk/len(C2); res.append(Rh)
    bd=(C2@D)%N; kb=key(bd,N); ker=T[~F.any(1)]; err=0; kinds={'boundary':0,'closed nonboundary':0,'not closed':0}; w=base[kF]; Z=w.sum()
    ims=set(kb.tolist()); V=np.zeros((len(S),n),int)
    for (s,m),i in lk.items(): V[S.index(s),i]-=1; V[S.index(((s[0]+(m==0))%L1,(s[1]+(m==1))%L2)),i]+=1
    J=[bd[rng.integers(len(bd))] for _ in range(12)]+[rng.integers(0,N,n) for _ in range(6)]
    wind=np.zeros(n,int); 
    for x in range(L1): wind[lk[((x,0),0)]]=1
    J+=[wind,(wind+bd[5])%N,(2*wind)%N]
    for j in J:
        kj=int(key(np.array([j]),N)[0]); lhs=(z**((T@j)%N)*w).sum()/Z
        t='boundary' if kj in ims else ('not closed' if ((V@j)%N).any() else 'closed nonboundary'); kinds[t]+=1
        ann=not ((ker@j)%N).any(); assert ann==(kj in ims)
        for Rh in res: err=max(err,abs(lhs-Rh[kb==kj].sum()/Rh[kb==0].sum()))
    # planar filling numbers
    nz=(C2!=0).sum(1); best={}
    for k,c in zip(kb,nz): best[k]=min(best.get(k,99),c)
    ok=all(best[int(key(np.array([(w0@D)%N]),N)[0])]==min(int(((w0+k)%N!=0).sum()) for k in range(N)) for w0 in C2)
    print("N",N,(L1,L2),"max error %.1e"%err,kinds,"planar filling formula",ok,"min |Rh| negative/complex:",bool((res[0].real<0).any()))
run(2,3,3); run(3,3,2); run(4,2,2); run(6,2,1) if False else None
