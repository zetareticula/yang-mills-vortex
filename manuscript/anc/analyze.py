import json, sys, numpy as np
from scipy.optimize import brentq
asig={2.3:0.3690,2.4:0.2660,2.5:0.1836,2.6:0.1326}   # a*sqrt(sigma), literature (Teper)
def meff(c,t,T):
    r=c[t]/c[t+1]
    if not np.isfinite(r) or r<=1: return np.nan
    f=lambda m: np.cosh(m*(T/2-t))/np.cosh(m*(T/2-t-1))-r
    try: return brentq(f,1e-6,10)
    except Exception: return np.nan
def blocks(C,nb=20):
    n=len(C)//nb*nb; return C[:n].reshape(nb,-1,C.shape[1]).mean(1)
out=[]
for fn in sys.argv[1:]:
    d=json.load(open(fn)); C=np.array(d['C']); T=d['T']; L=d['L']; b=d['beta']
    B=blocks(C); nb=len(B); full=B.mean(0)
    jk=np.array([(B.sum(0)-B[i])/(nb-1) for i in range(nb)])
    rows=[]
    for t in range(0,T//2-1):
        m0=meff(full,t,T); mj=np.array([meff(j,t,T) for j in jk])
        if np.isnan(m0) or np.isnan(mj).any(): rows.append((t,np.nan,np.nan)); continue
        err=np.sqrt((nb-1)*np.mean((mj-mj.mean())**2)); rows.append((t,m0,err))
    s=asig[b]; Lphys=L*s
    print(f"beta={b} L={L} T={T} meas={len(C)} plaq={np.mean(d['plaq']):.4f} L*sqrt(sigma)={Lphys:.3f}")
    for t,m,e in rows: print(f"   t={t}: am_eff={m:.4f} +- {e:.4f}" if np.isfinite(m) else f"   t={t}: noise")
    # plateau: weighted mean over t in [tmin, last reliable] with relative error < 25%
    ok=[(t,m,e) for t,m,e in rows if np.isfinite(m) and t>=2 and e/m<0.25]
    if ok:
        w=np.array([1/e**2 for _,_,e in ok]); mm=np.array([m for _,m,_ in ok])
        mp=(w*mm).sum()/w.sum(); ep=max(np.sqrt(1/w.sum()), np.std(mm)/np.sqrt(len(mm)))
        ratio=mp/(s*s*L); er=ep/(s*s*L)
        ng=np.sqrt(max(1-2*np.pi/(3*Lphys**2),0)); lu=1-np.pi/(3*Lphys**2)
        print(f"  plateau t={[t for t,_,_ in ok]}: a*Delta={mp:.4f} +- {ep:.4f};  Delta/(sigma L)={ratio:.3f} +- {er:.3f};  Nambu-Goto {ng:.3f}, Luscher {lu:.3f}")
        out.append(dict(beta=b,L=L,T=T,aDelta=mp,err=ep,ratio=ratio,rerr=er,ng=ng,lu=lu,Lphys=Lphys,ts=[t for t,_,_ in ok]))
json.dump(out,open("summary.json","w"),indent=1)
