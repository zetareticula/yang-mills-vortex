# random test of the covering claim in Theorem mw:thm:exc (2D blocks), and MC test of the colour lemma
import random, numpy as np
L=9; random.seed(1); nb=lambda x:[(x[0]+a,x[1]+b) for a,b in((1,0),(-1,0),(0,1),(0,-1)) if 0<=x[0]+a<L and 0<=x[1]+b<L]
def conn(m):
    s={(random.randrange(L),random.randrange(L))}
    while len(s)<m: s.add(random.choice(nb(random.choice(sorted(s)))))
    return frozenset(s)
def rooted(F,J):
    U=set(J);R=set();ch=True
    while ch:
        ch=False
        for i,X in enumerate(F):
            if i not in R and X&U: R.add(i);U|=X;ch=True
    return R,U
def comps(B):
    B=set(B);o=[]
    while B:
        st=[B.pop()];c=set(st)
        while st:
            for y in nb(st.pop()):
                if y in B:B.remove(y);c.add(y);st.append(y)
        o.append(c)
    return o
bad=0;non=0
for tr in range(40000):
    G=[conn(random.randint(1,7)) for _ in range(random.randint(1,12))]
    T=set(conn(random.randint(1,6)))
    B={(i,j) for i in range(L) for j in range(L) if random.random()<random.choice((.1,.3,.6))}-T
    F=[X for X in G if X-T-B]+[frozenset(D|{y for x in D for y in nb(x)}) for D in comps(B)]
    _,U=rooted(F,T);A,V=rooted(G,T);non+=len(A)>0;bad+=not V<=U
print('covering claim: failures',bad,'of',non,'nontrivial cases')
rng=np.random.default_rng(1);n=400000;q=rng.normal(size=(3,n,4));q/=np.linalg.norm(q,axis=2)[:,:,None]
th=[.7,1.1,.4]
def mul(a,b):
    r=np.empty_like(a);r[:,0]=a[:,0]*b[:,0]-(a[:,1:]*b[:,1:]).sum(1);r[:,1:]=a[:,:1]*b[:,1:]+b[:,:1]*a[:,1:]+np.cross(a[:,1:],b[:,1:]);return r
P=None
for g,t in zip(q,th):
    d=np.zeros((n,4));d[:,0]=np.cos(t);d[:,3]=np.sin(t);c=g.copy();c[:,1:]*=-1;M=mul(mul(g,d),c);P=M if P is None else mul(P,M)
print('colour lemma: MC %.4f(%.4f) product %.4f coherent %.4f'%(P[:,0].mean(),P[:,0].std()/n**.5,np.prod(np.cos(th)),np.cos(sum(th))))
