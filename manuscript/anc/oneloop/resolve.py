import os; os.environ['OMP_NUM_THREADS']='1'
import deep, ol, numpy as np, itertools, multiprocessing as mp, sys, time
from moyal import *
pl=(int(sys.argv[1][0]),int(sys.argv[1][1]))
def ld2(H,D,t=4.):
    M=H+t*D.conj().T@D; c=ol.sl.cholesky(M,lower=True); Y=ol.sl.solve_triangular(c,D.conj().T,lower=True)
    return np.array([2*np.log(np.diag(c).real).sum(),np.linalg.slogdet(Y.conj().T@Y)[1]])
nk=6
def f0(kk): return ld2(*ol.Cell(1,pl).build(0.,[2*np.pi*(a+.5)/nk for a in kk],1))
o=[a for a in range(4) if a not in pl]
def f1(a):
    q,x,y=a; k=[0.]*4; k[o[0]]=2*np.pi*(x+.5)/nk; k[o[1]]=2*np.pi*(y+.5)/nk
    return ld2(*ol.Cell(q,pl).build(2*np.pi/q/9,k,1))/q
if __name__=="__main__":
    L=[k for k in itertools.product(range(nk),repeat=4) if k<=tuple(nk-1-a for a in k)]
    with mp.get_context('fork').Pool(2) as P:
        z=np.mean(P.map(f0,L),0)
        for q in (4,6,8): print("finite q",q,(np.mean(P.map(f1,[(q,x,y) for x in range(nk) for y in range(nk) if (x,y)<=(nk-1-x,nk-1-y)]),0)-z)/(2*np.pi/q)**2,flush=True)
    g=deep.GG=G(pl); deep.HD_=deep.dense(block_H(g,wilson_kernel(g)),(ND,ND)); deep.DD_=deep.dense(block_D(g),(4,ND))
    for n in (2,3,4):
        t0=time.time(); t=2*np.pi*(np.arange(n)+.5)/n
        K=[k for k in itertools.product(t,repeat=4) if k<=tuple(2*np.pi-a+1e-9 for a in k)]; w=np.array([1 if max(abs(2*np.pi-2*a) for a in k)<1e-9 else 2 for k in K])
        r=np.array(deep.pool(deep.job_ld,[np.array(k) for k in K])); print("moyal M part grid",n,(r*w).sum()/w.sum(),"spread",r.min(),r.max(),"%.0fs"%(time.time()-t0),flush=True)
