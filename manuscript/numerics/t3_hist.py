import numpy as np,sys,os
os.environ.setdefault("LL","8")
from t2_runs import *
beta=float(sys.argv[1]); r=int(sys.argv[2])
rng=np.random.default_rng(7); lat=Lattice(L,beta,rng)
q=site_add(O,0,r); first=(0,O); last=(0,site_add(q,0,-1))
freeze_site(lat,O,except_links=[first]); freeze_site(lat,q,except_links=[last])
for i in range(200): lat.sweep()
ws=[]
for i in range(2500):
    lat.sweep(); w=np.array([1.,0,0,0]).reshape(4,1); y=O
    for k in range(r): w=qmul(w,lat.U[(slice(None),0)+y].reshape(4,1)); y=site_add(y,0,1)
    ws.append(w[:,0])
ws=np.array(ws); nb=20; b=ws[:len(ws)//nb*nb].reshape(nb,-1,4).mean(1)
print("beta",beta,"r",r,"mean quaternion",b.mean(0).round(4),"+-",(b.std(0)/np.sqrt(nb)).round(4))
h,_=np.histogram(ws[:,0],bins=10,range=(-1,1)); print("hist a0 (Haar ∝ sqrt(1-a0^2)):",h)
