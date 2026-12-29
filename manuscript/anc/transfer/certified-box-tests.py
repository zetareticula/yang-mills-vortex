# Numerical sanity checks of the two bounds: random and extreme SO(4) fields on the 4-cycle (exact) and on the 4^3 torus (Monte Carlo)
import numpy as np, itertools
from scipy.special import iv as I
rng=np.random.default_rng(0)
Phi=lambda r:np.where(r<1e-8,1,2*I(1,np.maximum(r,1e-12))/np.maximum(r,1e-12))
def exactcycle(b,ca,cb):  # K for a 4-cycle = c0^4 sum_j (I_{2j+1}/I_1)^4 chi_j(a) chi_j(b), angles
    ch=lambda n,t:np.sin((n+1)*t)/np.sin(t) if abs(np.sin(t))>1e-9 else (n+1)*(np.sign(np.cos(t))**n)
    c0=2*I(1,b)/b;return c0**4*sum((I(n+1,b)/I(1,b))**4*ch(n,ca)*ch(n,cb) for n in range(12))
def cycbounds(b): # same argument on a 4-cycle: 2 odd sites with 2 neighbours; even graph: 2 sites, 2 parallel edges
    P=lambda t:float(Phi(np.sqrt(t)));t0=2*b*b;d=(np.log(P(t0+1e-6))-np.log(P(t0-1e-6)))/2e-6;g=2*b*b*d
    U=2*np.log(P(t0))-2*sum(np.log(1-g*l/4) for l in(2,-2));Et=2*b*b;Et2=(4+4/4)*b**4
    return 2*(Et/8-Et2/384),U
for b in(.3,.6,1.):
    v=[np.log(exactcycle(b,x,y)) for x in np.linspace(0,np.pi,41) for y in np.linspace(0,np.pi,41)];l,u=cycbounds(b);print('4-cycle beta %.1f exact range [%.6f,%.6f] bounds [%.6f,%.6f] ok %s'%(b,min(v),max(v),l,u,l<=min(v) and max(v)<=u))
# 4^3 torus: log K by Monte Carlo over even sites, odd sites exact
S=list(itertools.product(range(4),repeat=3));ev=[x for x in S if sum(x)%2==0];ix={x:i for i,x in enumerate(ev)}
odd=[y for y in S if sum(y)%2];nb=np.array([[ix[tuple((y[j]+(s if j==m else 0))%4 for j in range(3))] for m in range(3) for s in(1,-1)] for y in odd])
def est(b,R,n=400000):
    v=[]
    for _ in range(n//4000):
        s=rng.normal(size=(4000,32,4));s/=np.linalg.norm(s,axis=2,keepdims=True)
        J=np.einsum('okab,nokb->noa',R,s[:,nb]);v.append(np.exp(np.log(Phi(b*np.linalg.norm(J,axis=2))).sum(1)))
    v=np.concatenate(v);return np.log(v.mean()),v.std()/v.mean()/len(v)**.5
import sys;sys.path.insert(0,__import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import importlib; cert=importlib.import_module("certified-box")
from mpmath import mpf
E1=np.eye(4)
def rot():
    q,_=np.linalg.qr(rng.normal(size=(4,4)));q[:,0]*=np.sign(np.linalg.det(q));return q
F={'R=1':np.array([[E1]*6]*32),'random':np.array([[rot() for _ in range(6)] for _ in odd]),
 'flux -1 in all planes':np.array([[E1*(-1)**( (0 if m==0 else (y[0] if m==1 else y[0]+y[1])) + (0) ) for m in range(3) for s in(1,-1)] for y in odd])}
for b in(.27,.5):
    lo=32*(.75*b**2-51/384*b**4);o=float(cert.bound(str(b))[0]) if b<.45 else None
    for n,R in F.items():
        e=est(b,R);print('4^3 beta %.2f %-22s logK=%.5f(%.5f)  lower bound %.5f  upper %s'%(b,n,e[0],e[1],lo,'%.5f'%(lo+o) if o else '-'))
