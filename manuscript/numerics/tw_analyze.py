import json,glob,numpy as np
x,w=np.polynomial.legendre.leggauss(10); lams=(x+1)/2; wt=dict(zip(np.round(lams,8),w/2))
for beta,L in [(2.3,6),(2.5,12)]:
    pts=[]
    for f in glob.glob(f"tw_{beta}_{L}_*.json"): pts+=json.load(open(f))
    if len(pts)<10: print(beta,L,"incomplete",len(pts)); continue
    pts.sort(key=lambda p:p['lam']); c=0.0  # true twisted action differs from the scaled one by +2beta per P* plaquette, so F=int <D>
    F=sum(wt[round(p['lam'],8)]*(p['D']-c) for p in pts); e=np.sqrt(sum((wt[round(p['lam'],8)]*p['err'])**2 for p in pts))
    print(f"beta={beta} L={L}: F=-log(Z_tw/Z) = {F:.3f} +- {e:.3f}   z = {np.exp(-F):.3f}  (range {np.exp(-F-2*e):.3f}-{np.exp(-F+2*e):.3f})")
    for p in pts: print("   lam=%.4f  <dS/dlam>=%9.3f +- %.3f"%(p['lam'],p['D']-c,p['err']))
