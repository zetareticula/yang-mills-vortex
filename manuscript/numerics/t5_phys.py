import numpy as np,sys,json,time,itertools
from su2 import *
beta=float(sys.argv[1]); L=int(sys.argv[2]); b=int(sys.argv[3]); ds=[int(x) for x in sys.argv[4].split(',')]; seeds=[int(x) for x in sys.argv[5].split(',')]
nmeas=int(sys.argv[6]) if len(sys.argv)>6 else 1500
def add(x,mu,k): y=list(x); y[mu]=(y[mu]+k)%L; return tuple(y)
def freeze_block(lat,c,b):
    for e in itertools.product(range(b+1),repeat=4):
        x=tuple((c[i]+e[i])%L for i in range(4))
        for mu in range(4):
            if e[mu]<b: lat.frozen[(mu,)+x]=True
def update(lat,nor=3):
    lat.sweep()
    for i in range(nor): lat.or_sweep()
    lat.renorm()
out=[]
for d in ds:
  for seed in seeds:
    t0=time.time(); rng=np.random.default_rng(seed); lat=Lattice(L,beta,rng)
    for i in range(150): update(lat)
    A=(0,0,0,0); B=add(A,0,b+d); freeze_block(lat,A,b); freeze_block(lat,B,b)
    for i in range(50): update(lat)
    start=add(A,0,b); ws=[]
    for i in range(nmeas):
        update(lat); w=np.array([1.,0,0,0]).reshape(4,1); y=start
        for k in range(d): w=qmul(w,lat.U[(slice(None),0)+y].reshape(4,1)); y=add(y,0,1)
        ws.append(w[:,0])
    ws=np.array(ws); a,b_,c,dd=ws.T
    R=np.stack([[a*a+b_*b_-c*c-dd*dd,2*(b_*c-a*dd),2*(b_*dd+a*c)],[2*(b_*c+a*dd),a*a-b_*b_+c*c-dd*dd,2*(c*dd-a*b_)],[2*(b_*dd-a*c),2*(c*dd+a*b_),a*a-b_*b_-c*c+dd*dd]])
    R=np.moveaxis(R,2,0); nb=25; Rb=R[:len(R)//nb*nb].reshape(nb,-1,3,3).mean(1); ER=Rb.mean(0)
    sv=np.linalg.svd(ER,compute_uv=False); r2=np.random.default_rng(seed+7); nulls=[]
    for t in range(300):
        sg=r2.choice([-1,1],size=(nb,1,1)); nulls.append(np.linalg.svd(((Rb-ER)*sg).mean(0),compute_uv=False))
    nulls=np.array(nulls)
    res=dict(beta=beta,L=L,b=b,d=d,seed=seed,sv=[round(float(x),4) for x in sv],mean=round(float(sv.mean()),4),
             null95_mean=round(float(np.quantile(nulls.mean(1),0.95)),4),null95_max=round(float(np.quantile(nulls[:,0],0.95)),4),
             plaq=round(float(lat.plaq()),4),minutes=round((time.time()-t0)/60,1))
    out.append(res); print(res,flush=True)
json.dump(out,open(f"phys_{beta}_{L}_{b}.json","w"))
