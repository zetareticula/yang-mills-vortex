# exact test of the infrared bound on a chain (d=1), SU(2) and U(1), loop length p, L sites
import numpy as np
from scipy.special import ive,iv
def su2(beta,p,L,J=80):
    lam=np.array([ (2*ive(j+1,beta)/beta) for j in range(J)])**p  # j=0..: dim j+1
    lam/=lam[0]
    # P=chi_{1/2}: matrix elements 1 between j,j+1 in the orthonormal basis of characters
    Z=(lam**L).sum(); G=np.zeros(L)
    for s in range(L):
        G[s]=sum(lam[i]**(L-s)*lam[j]**s for i in range(J) for j in (i-1,i+1) if 0<=j<J)/Z
    return G,(1+8/beta)**p-1
def u1(beta,p,L,M=80):
    lam=(ive(np.abs(np.arange(-M,M+1)),beta))**p; lam/=lam.max()
    Z=(lam**L).sum(); G=np.array([(lam[:-1]**(L-s)*lam[1:]**s).sum() for s in range(L)])/Z
    return G,(1+2/beta)**p-1
worst={}
for nm,f in(('SU2',su2),('U1',u1)):
    w=0
    for beta in(.3,1,3,10,40):
        for p in(1,2,3,6):
            for L in(2,3,5,8,16):
                G,D=f(beta,p,L); assert G[0]>=1-1e-12
                k=2*np.pi*np.arange(1,L)/L
                for q in k:
                    v=(1-np.cos(q))*(G*np.cos(q*np.arange(L))).sum()/D; w=max(w,v); assert v>-1e-9
    worst[nm]=w
print('max of (1-cos k)Ghat/D (must be <=1):',worst)
