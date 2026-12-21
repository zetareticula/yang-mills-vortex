import numpy as np,sys,json,time,itertools,copy
from su2 import *
beta=float(sys.argv[1]); L=int(sys.argv[2]); b=int(sys.argv[3]); d=int(sys.argv[4]); seeds=[int(x) for x in sys.argv[5].split(',')]
nape=int(sys.argv[6]); nmeas=int(sys.argv[7]); every=int(sys.argv[8]); alpha=0.5
def add(x,mu,k): y=list(x); y[mu]=(y[mu]+k)%L; return tuple(y)
def freeze_block(lat,c,b):
    for e in itertools.product(range(b+1),repeat=4):
        x=tuple((c[i]+e[i])%L for i in range(4))
        for mu in range(4):
            if e[mu]<b: lat.frozen[(mu,)+x]=True
def update(lat):
    lat.sweep(); [lat.or_sweep() for _ in range(3)]; lat.renorm()
def ape(lat,n):
    sm=Lattice.__new__(Lattice); sm.L=lat.L; sm.U=lat.U.copy()
    for k in range(n):
        new=np.empty_like(sm.U)
        for mu in range(4):
            St=sm.staple(mu)                    # backward staples: weight Re tr(U St)
            V=(1-alpha)*sm.U[:,mu]+(alpha/6.0)*qdag(St)
            new[:,mu]=V/np.sqrt((V**2).sum(0))
        sm.U=new
    return sm.U
def holo(U,start):
    w=np.array([1.,0,0,0]).reshape(4,1); y=start
    for k in range(d): w=qmul(w,U[(slice(None),0)+y].reshape(4,1)); y=add(y,0,1)
    return w[:,0]
def stat(ws,seed):
    ws=np.array(ws); a,b_,c,dd=ws.T
    R=np.stack([[a*a+b_*b_-c*c-dd*dd,2*(b_*c-a*dd),2*(b_*dd+a*c)],[2*(b_*c+a*dd),a*a-b_*b_+c*c-dd*dd,2*(c*dd-a*b_)],[2*(b_*dd-a*c),2*(c*dd+a*b_),a*a-b_*b_-c*c+dd*dd]])
    R=np.moveaxis(R,2,0); nb=20; Rb=R[:len(R)//nb*nb].reshape(nb,-1,3,3).mean(1); ER=Rb.mean(0)
    sv=np.linalg.svd(ER,compute_uv=False); r2=np.random.default_rng(seed+7)
    nulls=np.array([np.linalg.svd(((Rb-ER)*r2.choice([-1,1],size=(nb,1,1))).mean(0),compute_uv=False).mean() for t in range(300)])
    return [round(float(x),4) for x in sv], round(float(sv.mean()),4), round(float(np.quantile(nulls,0.95)),4)
for seed in seeds:
    t0=time.time(); rng=np.random.default_rng(seed); lat=Lattice(L,beta,rng)
    for i in range(150): update(lat)
    A=(0,0,0,0); freeze_block(lat,A,b); freeze_block(lat,add(A,0,b+d),b)
    for i in range(50): update(lat)
    start=add(A,0,b); raw=[]; sm=[]
    for i in range(nmeas):
        for k in range(every): update(lat)
        raw.append(holo(lat.U,start)); sm.append(holo(ape(lat,nape),start))
    r=stat(raw,seed); s=stat(sm,seed)
    print(dict(beta=beta,L=L,b=b,d=d,seed=seed,nape=nape,raw_sv=r[0],raw_mean=r[1],raw_null=r[2],smeared_sv=s[0],smeared_mean=s[1],smeared_null=s[2],minutes=round((time.time()-t0)/60,1)),flush=True)
