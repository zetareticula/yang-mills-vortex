import os; os.environ['OMP_NUM_THREADS']='1'
import deep, numpy as np, itertools, sys, time, pickle
from moyal import *
f,pl,ns=sys.argv[1],(int(sys.argv[2][0]),int(sys.argv[2][1])),[int(x) for x in sys.argv[3].split(',')]
K=pickle.load(open(f,'rb'))[0]; g=deep.GG=G(pl); deep.HD_=deep.dense(block_H(g,K),(ND,ND)); deep.DD_=deep.dense(block_D(g),(4,ND))
print(f,"kernel terms",len(K),"cells",len(deep.HD_[0]),"GB",deep.HD_[1].nbytes/1e9,flush=True)
for n in ns:
    t0=time.time(); t=2*np.pi*(np.arange(n)+.5)/n
    k_=[k for k in itertools.product(t,repeat=4) if k<=tuple(2*np.pi-a+1e-9 for a in k)]; w=np.array([1 if max(abs(2*np.pi-2*a) for a in k)<1e-9 else 2 for k in k_])
    r=np.array(deep.pool(deep.job_ld,[np.array(k) for k in k_])); print(" M part grid",n,"%.6f"%((r*w).sum()/w.sum()),"%.0fs"%(time.time()-t0),flush=True)
