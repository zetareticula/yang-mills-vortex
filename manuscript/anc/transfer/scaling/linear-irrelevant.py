"""Gaussian blocking of a lattice gauge field (linear, one color), d=4, factor 2.
K=d*d on fine links; Q=mean over block of straight line sums; V coarse. Minimizer A_V of <A,KA> at QA=V.
Claims: K A_V=Q^T K' V; ||Q Q^T||<=2^{-2}; for |<A,RA>|<=b||KA||^2: |<A_V,R A_V>|<=b/4 ||K'V||^2."""
import numpy as np, itertools
def build(n,d=4):
    S=list(itertools.product(range(n),repeat=d));ix={s:i for i,s in enumerate(S)};E=lambda s,m:ix[s]*d+m
    sh=lambda s,m,k=1:tuple((s[i]+(k if i==m else 0))%n for i in range(d))
    rows=[]
    for s in S:
        for m in range(d):
            for v in range(m+1,d):
                r=np.zeros(len(S)*d);r[E(s,m)]+=1;r[E(sh(s,m),v)]+=1;r[E(sh(s,v),m)]-=1;r[E(s,v)]-=1;rows.append(r)
    return S,E,sh,np.array(rows)
def Qmat(n,d=4):
    S,E,sh,_=build(n,d);nc=n//2;C=list(itertools.product(range(nc),repeat=d));Q=np.zeros((len(C)*d,len(S)*d))
    for i,c in enumerate(C):
        for m in range(d):
            for o in itertools.product(range(2),repeat=d):
                x=tuple(2*c[j]+o[j] for j in range(d))
                for k in range(2): Q[i*d+m,E(sh(x,m,k),m)]+=2.0**-d
    return Q
n=4;F=build(n)[3];K=F.T@F;Q=Qmat(n)
print("||QQ^T|| =",np.linalg.norm(Q@Q.T,2))
# constrained minimum through the KKT system (pseudo-inverse handles gauge modes)
N,Mc=K.shape[0],Q.shape[0];KKT=np.block([[K,Q.T],[Q,np.zeros((Mc,Mc))]]);P=np.linalg.pinv(KKT,rcond=1e-10)
MA=P[:N,N:];Kp=MA.T@K@MA
rng=np.random.default_rng(0);V=rng.standard_normal(Mc)
print("Q A_V=V:",np.allclose(Q@MA,np.eye(Mc)),"  K A_V=Q^T K'V:",np.allclose(K@MA,Q.T@Kp))
B=rng.standard_normal((N,N));B=(B+B.T)/2;B/=np.linalg.norm(B,2);R=K@B@K
lhs=MA.T@R@MA;print("R'=K'(QBQ^T)K':",np.allclose(lhs,Kp@(Q@B@Q.T)@Kp),"  ||QBQ^T|| random B: %.4f, B=1: %.4f"%(np.linalg.norm(Q@B@Q.T,2),np.linalg.norm(Q@Q.T,2)))
Fc=build(2)[3];print("coarse gauge invariance K' vs d*d kernel dims:",np.sum(np.linalg.eigvalsh(Kp)<1e-9),np.sum(np.linalg.eigvalsh(Fc.T@Fc)<1e-9))
