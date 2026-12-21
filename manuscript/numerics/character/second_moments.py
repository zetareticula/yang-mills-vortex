# Exact structure + Monte Carlo values of the second conditional moments of R_{b,r}=V^{-1}g_{b,r}.
# Fact used (verified by privacy_check): each path of the bond owns exactly one private link, so (g_r)_{r} are iid Haar,
# and V=Pi(mean g_r) (determinant-normalised polar part).  g_r^{-1}g_r' does not involve V.
import numpy as np, sys, itertools
rng=np.random.default_rng(1)
def haar_su(N,M):
    Z=(rng.normal(size=(M,N,N))+1j*rng.normal(size=(M,N,N)))/np.sqrt(2)
    Q,R=np.linalg.qr(Z); d=np.diagonal(R,axis1=1,axis2=2); Q=Q*(d/np.abs(d))[:,None,:]
    det=np.linalg.det(Q); return Q/(det**(1.0/N))[:,None,None]
def dag(X): return np.conj(np.swapaxes(X,1,2))
def Pi(A,N):
    U,s,Vh=np.linalg.svd(A); P=U@Vh; ph=np.angle(np.linalg.det(P)); return P*np.exp(-1j*ph/N)[:,None,None]
def run(N,n,M,seed):
    global rng; rng=np.random.default_rng(seed)
    gs=[haar_su(N,M) for _ in range(n)]; V=Pi(sum(gs)/n,N); Vd=dag(V)
    R=[Vd@g for g in gs]
    tr=np.array([np.einsum('mii->m',r) for r in R])        # n x M
    tr2=np.array([np.einsum('mij,mji->m',r,r) for r in R])  # Tr R^2 (same path)
    out={}
    out['rho']=tr.mean().real/N
    out['rho_imag']=tr.mean().imag/N
    S=tr.sum(axis=0); Sabs=np.abs(tr)**2
    # r != r' averages via sums
    # E[TrR_r TrR_r'] , r!=r'
    t1=((S*S).mean()-(tr*tr).sum(axis=0).mean())/(n*(n-1))
    u2=((np.abs(S)**2).mean()-Sabs.sum(axis=0).mean())/(n*(n-1))
    # E Tr(R_r R_r'), r!=r' : sum_r R_r = n Vd A =: T ;  sum_{r,r'}Tr(R_r R_r')=Tr(T T)
    T=sum(R); TT=np.einsum('mij,mji->m',T,T); diag=sum(np.einsum('mij,mji->m',r,r) for r in R)
    t2=(TT.mean()-diag.mean())/(n*(n-1))
    out.update(t1=t1,t2=t2,u2=u2,s1=(tr*tr).mean(),s2=tr2.mean(),us=Sabs.mean())
    return out
if __name__=='__main__':
    for n in (19,7):
        for N,M,B in ((2,400000,6),(3,200000,6),(4,100000,6)):
            res=[run(N,n,M,100*B+b+n) for b in range(B)]
            keys=res[0].keys(); line='n=%2d N=%d '%(n,N)
            for k in keys:
                v=np.array([r[k] for r in res]); m=v.mean(); e=v.std(ddof=1)/np.sqrt(B)
                line+=' %s=%.5f(%.5f)'%(k,m.real,abs(e))
            print(line,flush=True)
