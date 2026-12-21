import numpy as np, sys
import mc_strip as m
from mc_strip import *
T1=((0,0,0,1),0,3),((1,0,0,1),0,3),((2,0,0,1),0,3)
T2=((0,0,0,-2),0,3),((1,0,0,-2),0,3),((2,0,0,-2),0,3)
class WB(dict):
    def __init__(s,M,rg): super().__init__(); s.M=M; s.rg=rg
    def __missing__(s,k):
        W=rand_su2(); s[k]=np.broadcast_to(W,(s.M,2,2)).copy(); return s[k]
M=100000
for trial in range(4):
    vals=[]
    for b in range(6):
        S=Sampler(M,WB(M,None))
        # reuse the same W across batches: fix via seed trick
        pass
    break
# fixed W per trial: build once
for trial in range(4):
    Wfix={}
    def getW(k):
        if k not in Wfix: Wfix[k]=rand_su2()
        return Wfix[k]
    rows=[]
    for b in range(6):
        class D(dict):
            def __missing__(s,k): s[k]=np.broadcast_to(getW(k),(M,2,2)).copy(); return s[k]
        S=Sampler(M,D())
        X1=np.ones(M); X2=np.ones(M)
        for p in T1: X1=X1*np.real(np.trace(S.plaq(p),axis1=1,axis2=2))
        for p in T2: X2=X2*np.real(np.trace(S.plaq(p),axis1=1,axis2=2))
        rows.append((X1.mean(),X2.mean(),(X1*X2).mean()))
    r=np.array(rows); e1,e2,e12=r.mean(axis=0)
    cov=r[:,2]-r[:,0]*r[:,1]
    print('trial %d: E[X1]=%.4f E[X2]=%.4f E[X1X2]=%.4f  connected=%.5f +- %.5f  (product E1E2=%.5f)'%(trial,e1,e2,e12,cov.mean(),cov.std(ddof=1)/np.sqrt(len(cov)),e1*e2),flush=True)
