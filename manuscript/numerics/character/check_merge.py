# Verify E[Tr(W R_r X) Tr(R_r'^dag W^-1 Y)] = gamma Tr(XW)Tr(W^-1 Y) + alpha Tr(XY),  gamma=u2/(N^2-1), alpha=-gamma/N,
# for fixed random SU(N) matrices W,X,Y, with R from the exact law (g iid Haar, R_r = V^-1 g_r).
import numpy as np, sys
import second_moments as SM
N=int(sys.argv[1]); n=int(sys.argv[2]); M=int(float(sys.argv[3])); B=6
SM.rng=np.random.default_rng(3)
W=SM.haar_su(N,1)[0]; X=SM.haar_su(N,1)[0]; Y=SM.haar_su(N,1)[0]
vals=[]; u2s=[]
for b in range(B):
    gs=[SM.haar_su(N,M) for _ in range(n)]; V=SM.Pi(sum(gs)/n,N); Vd=SM.dag(V)
    R=Vd@gs[0]; Rp=Vd@gs[1]
    t1=np.einsum('ij,mjk,kl->m',W,R,X).copy() if False else None
    A=np.einsum('ij,mjk,kl,li->m',W,R,X,np.eye(N))   # placeholder shape fix below
    T1=np.einsum('ab,mbc,ca->m',W,R,X)               # Tr(W R X)
    T2=np.einsum('mba,bc,ca->m',np.conj(Rp),np.linalg.inv(W),Y)  # Tr(R'^dag W^-1 Y)
    vals.append((T1*T2).mean())
    u2s.append((np.einsum('mii->m',R)*np.conj(np.einsum('mii->m',Rp))).mean())
v=np.array(vals); u2=np.mean(u2s); g=u2/(N*N-1); al=-g/N
pred=g*np.trace(X@W)*np.trace(np.linalg.inv(W)@Y)+al*np.trace(X@Y)
print('N=%d n=%d  MC=%.5f%+.5fj +- %.5f   formula=%.5f%+.5fj   (u2=%.5f)'%(N,n,v.mean().real,v.mean().imag,v.std(ddof=1)/np.sqrt(B),pred.real,pred.imag,u2.real))
