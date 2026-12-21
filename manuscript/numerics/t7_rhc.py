import numpy as np,sys,json,time,itertools
from su2 import *
beta=float(sys.argv[1]); L=int(sys.argv[2]); b=int(sys.argv[3]); d1=int(sys.argv[4]); d2=int(sys.argv[5])
seeds=[int(x) for x in sys.argv[6].split(',')]; nape=int(sys.argv[7]); nmeas=int(sys.argv[8]); every=int(sys.argv[9]); alpha=0.5
tag=sys.argv[10]
def add(x,mu,k): y=list(x); y[mu]=(y[mu]+k)%L; return tuple(y)
def freeze_block(lat,c,b):
    for e in itertools.product(range(b+1),repeat=4):
        x=tuple((c[i]+e[i])%L for i in range(4))
        for mu in range(4):
            if e[mu]<b: lat.frozen[(mu,)+x]=True
def update(lat): lat.sweep(); [lat.or_sweep() for _ in range(3)]; lat.renorm()
def ape(lat,n):
    sm=Lattice.__new__(Lattice); sm.L=lat.L; sm.U=lat.U.copy()
    for k in range(n):
        new=np.empty_like(sm.U)
        for mu in range(4):
            St=sm.staple(mu); V=(1-alpha)*sm.U[:,mu]+(alpha/6.0)*qdag(St); new[:,mu]=V/np.sqrt((V**2).sum(0))
        sm.U=new
    return sm.U
def holo(U,start,d):
    w=np.array([1.,0,0,0]).reshape(4,1); y=start
    for k in range(d): w=qmul(w,U[(slice(None),0)+y].reshape(4,1)); y=add(y,0,1)
    return w[:,0]
def lam_red(lat,c):
    # corner-based plaquette holonomies of the frozen block (b>=1): family F; lambda_red = 2(lam2+lam3) of S=sum a a^T
    S=np.zeros((3,3)); U=lat.U
    for mu in range(4):
        for nu in range(mu+1,4):
            x=c; P=qmul(qmul(U[(slice(None),mu)+x].reshape(4,1),U[(slice(None),nu)+add(x,mu,1)].reshape(4,1)),
                        qmul(qdag(U[(slice(None),mu)+add(x,nu,1)].reshape(4,1)),qdag(U[(slice(None),nu)+x].reshape(4,1))))[:,0]
            a=P[1:]; S+=np.outer(a,a)
    ev=np.sort(np.linalg.eigvalsh(S)); return float(2*(ev[0]+ev[1]))
def adjstat(ws,seed):
    ws=np.array(ws); a,b_,c,dd=ws.T
    R=np.stack([[a*a+b_*b_-c*c-dd*dd,2*(b_*c-a*dd),2*(b_*dd+a*c)],[2*(b_*c+a*dd),a*a-b_*b_+c*c-dd*dd,2*(c*dd-a*b_)],[2*(b_*dd-a*c),2*(c*dd+a*b_),a*a-b_*b_-c*c+dd*dd]])
    R=np.moveaxis(R,2,0); nb=20; Rb=R[:len(R)//nb*nb].reshape(nb,-1,3,3).mean(1); ER=Rb.mean(0)
    sv=np.linalg.svd(ER,compute_uv=False); r2=np.random.default_rng(seed+7)
    nulls=np.array([np.linalg.svd(((Rb-ER)*r2.choice([-1,1],size=(nb,1,1))).mean(0),compute_uv=False) for t in range(300)])
    lam=3*(sv[1]+sv[2]); lam_null=np.quantile(3*(nulls[:,1]+nulls[:,2]),0.95)
    tr=2*sv.sum(); tr_null_mean=float(np.mean(2*nulls.sum(1))); tr_null95=float(np.quantile(2*nulls.sum(1),0.95))
    # jackknife error on lam
    jk=[]
    for i in range(nb):
        m=np.delete(Rb,i,0).mean(0); s=np.linalg.svd(m,compute_uv=False); jk.append(3*(s[1]+s[2]))
    jk=np.array(jk); err=np.sqrt((nb-1)*np.mean((jk-jk.mean())**2))
    return dict(sv=[round(float(x),4) for x in sv],lam_min=round(float(lam),4),lam_err=round(float(err),4),lam_null95=round(float(lam_null),4),trace=round(float(tr),4),trace_null_mean=round(tr_null_mean,4),trace_null95=round(tr_null95,4))
for seed in seeds:
    t0=time.time(); rng=np.random.default_rng(seed); lat=Lattice(L,beta,rng)
    for i in range(150): update(lat)
    A=(0,0,0,0); B=add(A,0,b+d1); C=add(B,0,b+d2)
    for blk in (A,B,C): freeze_block(lat,blk,b)
    lr=[lam_red(lat,blk) for blk in (A,B,C)]
    for i in range(50): update(lat)
    sAB=add(A,0,b); sBC=add(B,0,b); raw={1:[],2:[]}; sm={1:[],2:[]}
    for i in range(nmeas):
        for k in range(every): update(lat)
        Us=ape(lat,nape)
        raw[1].append(holo(lat.U,sAB,d1)); raw[2].append(holo(lat.U,sBC,d2))
        sm[1].append(holo(Us,sAB,d1)); sm[2].append(holo(Us,sBC,d2))
    out=dict(tag=tag,beta=beta,L=L,b=b,seed=seed,nape=nape,lam_red=[round(x,4) for x in lr],plaq=round(float(lat.plaq()),4),minutes=round((time.time()-t0)/60,1))
    for key,dd_ in ((1,d1),(2,d2)):
        out[f"d{dd_}_raw"]=adjstat(raw[key],seed); out[f"d{dd_}_smeared"]=adjstat(sm[key],seed)
    print(json.dumps(out),flush=True)
