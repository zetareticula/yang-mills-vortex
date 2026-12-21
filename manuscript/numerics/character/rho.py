# rho_N = (1/N) E Tr(V^{-1} g_1),  V = Pi(avg of 19 iid Haar SU(N)), principal branch of det^{1/N}.
# Check: E[R] = rho * 1 (scalar), and the chain E Tr(G1 G2 G3^-1 G4^-1 | W) = rho^4 Tr(W1 W2 W3^-1 W4^-1) for SU(2).
import numpy as np, sys
rng=np.random.default_rng(7)
def haar_su(N,M):
    Z=(rng.normal(size=(M,N,N))+1j*rng.normal(size=(M,N,N)))/np.sqrt(2)
    Q,R=np.linalg.qr(Z); d=np.diagonal(R,axis1=1,axis2=2); Q=Q*(d/np.abs(d))[:,None,:]
    det=np.linalg.det(Q); Q=Q/(det**(1.0/N))[:,None,None]   # principal root
    return Q
def Pi(A,N):
    U,s,Vh=np.linalg.svd(A); P=U@Vh; det=np.linalg.det(P)
    ph=np.angle(det)          # principal arg in (-pi,pi]
    return P*np.exp(-1j*ph/N)[:,None,None]
def dag(X): return np.conj(np.swapaxes(X,1,2))
for N,M in ((2,400000),(3,300000),(4,200000)):
    gs=[haar_su(N,M) for _ in range(19)]
    A=sum(gs)/19; V=Pi(A,N)
    R=[dag(V)@g for g in gs]
    tr=np.array([np.einsum('mii->m',r) for r in R])   # 19 x M
    rho=tr.mean()/N; err=tr.mean(axis=0).std()/np.sqrt(M)/N
    # scalar check: E[R] matrix
    ER=np.mean(R[0],axis=0)
    off=np.linalg.norm(ER-np.trace(ER)/N*np.eye(N))
    print('N=%d  rho=%.4f (+-%.4f)  |offscalar part of E[R]|=%.4f  imag=%.4f'%(N,rho.real,err,off,rho.imag))
    # Hoelder lower bound
    import math
    EX2=N/19; EX4=(361*N*N+342+(342 if N==2 else 0))/19**4
    lb=(1/N)*(math.cos(math.pi/N) if N>2 else 1.0)*EX2**1.5/EX4**0.5
    print('   Hoelder lower bound on rho_N:',round(lb,4))
# chain check SU(2)
N=2;M=2000000
def su2(): return haar_su(2,1)[0]
Ws=[su2() for _ in range(4)]
G=[]
for b in range(4):
    gs=[haar_su(N,M) for _ in range(19)]; V=Pi(sum(gs)/19,N)
    h=Ws[b][None]@dag(V); G.append(h@gs[0])
loop=G[0]@G[1]@dag(G[2])@dag(G[3])
WP=Ws[0]@Ws[1]@dag(Ws[2])@dag(Ws[3])
print('chain: E Tr(loop)=%.5f +- %.5f ; rho^4 TrW_P with rho from above would be ~ %.5f'%(np.einsum('mii->m',loop).mean().real,np.einsum('mii->m',loop).real.std()/np.sqrt(M),0.0))
print('Tr W_P =',np.trace(WP).real)
