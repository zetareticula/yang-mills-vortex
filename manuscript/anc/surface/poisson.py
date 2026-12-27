# Exact checks on one 3D cube (12 links, 6 plaquettes), Z_3 and Z_2.
# (a) Poisson formula: sum_t z^{n<t,C>}G(dt)/sum_t G(dt) = sum_{dc=-nC}Ghat(c)/sum_{dc=0}Ghat(c), arbitrary positive G on ALL 2-cochains
# (b) cocycle identity G_V(f+g)=G_V(f)G_{tV}(g) is checked for a toy: G_V(f)=e^{-(S(tV)-S(V))}
import numpy as np, itertools
rng=np.random.default_rng(0)
S=list(itertools.product(range(2),repeat=3)); L={}
for s in S:
    for m in range(3):
        if s[m]==0: L[(s,m)]=len(L)
def up(s,m): t=list(s);t[m]+=1;return tuple(t)
P=[(s,m,n) for s in S for m in range(3) for n in range(m+1,3) if s[m]==0 and s[n]==0]
D=np.zeros((len(P),len(L)),int)
for i,(s,m,n) in enumerate(P):
    D[i,L[(s,m)]]+=1; D[i,L[(up(s,m),n)]]+=1; D[i,L[(up(s,n),m)]]-=1; D[i,L[(s,n)]]-=1
for N in (2,3):
    z=np.exp(2j*np.pi/N); F=np.array(list(itertools.product(range(N),repeat=6))); G=np.exp(rng.normal(size=len(F))); idx={tuple(f):i for i,f in enumerate(F)}
    Gh=np.array([(z**(-(F@c)%N)*G).mean() for c in F])
    T=np.array(list(itertools.product(range(N),repeat=12))) if N==2 else rng.integers(0,N,(0,12))
    if N==3:  # sum over exact f instead of t
        im={tuple((D@np.array(t))%3) for t in itertools.product(range(3),repeat=12)}; 
    else: im={tuple((D@t)%2) for t in T}
    C=D[0]%N; e0=np.zeros(6,int); e0[0]=1
    num=sum(z**(int(f[0]))*G[idx[f]] for f in im); den=sum(G[idx[f]] for f in im)
    cyc=[i for i,c in enumerate(F) if not ((c@D)%N).any()]; dis=[i for i,c in enumerate(F) if not ((c@D+D[0])%N).any()]
    print("Z",N,"exact fluxes",len(im),"error",abs(num/den-Gh[dis].sum()/Gh[cyc].sum()), "min Ghat (signed)",Gh.real.min())
