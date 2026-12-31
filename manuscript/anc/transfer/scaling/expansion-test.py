"""Test of Theorem 20.487: anchored bound for local free-energy terms, complex pair interactions, free boundary, 2x3 sites, 3-state spins.
For free boundary psi_X is the Moebius transform of log Z over site sets (every term lies in one minimal set)."""
import itertools,numpy as np,cmath
rng=np.random.default_rng(3);S=[(i,j) for i in range(2) for j in range(3)];n=6;q=3
adj=lambda a,b:max(abs(S[a][0]-S[b][0]),abs(S[a][1]-S[b][1]))==1
P=[(a,b) for a in range(n) for b in range(a+1,n) if adj(a,b)]
def conn(X):
    X=set(X);s=[next(iter(X))];seen=set(s)
    while s:
        a=s.pop()
        for b in X-seen:
            if adj(a,b): seen.add(b);s.append(b)
    return seen==X
subs=[tuple(i for i in range(n) if m>>i&1) for m in range(1,1<<n)]
T={X:min(len(Y)-1 for Y in subs if set(X)<=set(Y) and conn(Y)) for X in subs}
bad=0;worst=0
for t in range(200):
    kap=rng.uniform(0,1.5);h=rng.normal(size=(len(P),q,q))+1j*rng.normal(size=(len(P),q,q));h/=np.abs(h).max(axis=(1,2),keepdims=True)
    deg=max(sum(x in p for p in P) for x in range(n));eta=rng.uniform(.3,1);amp=np.log(1+eta/(deg*np.exp(4+kap)))
    h*=amp;L={():0}
    for X in subs:
        w=0
        for s in itertools.product(range(q),repeat=len(X)):
            d=dict(zip(X,s));w+=np.exp(-sum(h[k][d[a],d[b]] for k,(a,b) in enumerate(P) if a in d and b in d))
        L[X]=np.log(w/q**len(X))
    psi={X:sum((-1)**(len(X)-len(Y))*L[Y] for r in range(len(X)+1) for Y in itertools.combinations(X,r)) for X in subs}
    v=max(sum(abs(psi[X])*np.exp(kap*T[X]) for X in subs if x in X) for x in range(n))
    worst=max(worst,v/eta);bad+=v>eta
print("violations",bad,"largest ratio to bound %.3f"%worst)
