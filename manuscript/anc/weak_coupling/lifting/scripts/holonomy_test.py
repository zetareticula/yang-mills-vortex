# (a) flat fields with commuting holonomies, in a random gauge: S^m and Q^(m) preserve them exactly.
# (b) full lifting of V = (constant diagonal links, far from 1) * (small random field): the covariant right inverse is N^V with its phases.
import numpy as np, itertools, pickle
from nltest import *
from lift_core import Dst, F, N, Ms
rng=np.random.default_rng(5)
th=np.array([.9,-.6,1.3,.4])                         # links exp(i theta_mu sigma_3); holonomies exp(2 i theta_mu sigma_3) on the 2^4 torus
T=np.zeros((4,)+(N,)*4+(4,));
for mu in range(4):T[mu][...,0]=np.cos(th[mu]);T[mu][...,3]=np.sin(th[mu])
g=rng.normal(size=(N,)*4+(4,));g/=np.linalg.norm(g,axis=-1,keepdims=True);V=gauge(T,g)
U=V
for m in (1,2):
    U=S(U);Y=U
    for _ in range(m):Y=Q(Y)
    print("(a) m=%d: curvature of S^m(V) %.1e, |Q^(m)S^m(V)-V| %.1e, max|V-1|=%.2f"%(m,plaq(U)[0],abs(Y-V).max(),np.sqrt(4*(1-T[...,0].min()))))
def Nph(n,sgn):                                      # matrix acting on w_+ = w_1+i w_2 (adjoint charge 2)
    M=Ms[n-1];f=3*N;A=np.zeros((4*N**4,4*f**4),complex);ix=lambda m,x,s:m*s**4+((x[0]%s*s+x[1]%s)*s+x[2]%s)*s+x[3]%s;ker={}
    for (mu,i),st in Dst.items():
        for o,w in st.items():
            for nu in range(4):
                for y,m in M.get((i,nu),{}).items():k=(mu,nu,tuple(o[a]+y[a] for a in range(4)));ker[k]=ker.get(k,0)+w*m
    for (mu,nu,z),v in ker.items():
        ze=[z[a]+(a==nu) for a in range(4)];disp=[ze[a]//3-(a==mu) for a in range(4)]      # cell of the end of e minus end of b
        ph=np.exp(1j*sgn*2*np.dot(th,disp))
        for x in itertools.product(range(N),repeat=4):A[ix(mu,x,N),ix(nu,tuple(3*x[a]+z[a] for a in range(4)),f)]+=v*ph
    return A
B=rng.normal(size=(4,)+(N,)*4+(3,));B/=abs(B).max()
for eps in (.05,.02):
    V=mul(T,exp(eps*B));kV,eV=plaq(V)
    for n in (1,2):
        best=None
        for sgn in (1,-1):
            Rp=np.linalg.pinv(Nph(n,sgn));R0=np.linalg.pinv(Nph(n,0).real);w=np.zeros((4,)+(3*N,)*4+(3,));res=[];FV=F(V)
            for it in range(9):
                U=mul(FV,exp(w))
                for _ in range(n-1):U=S(U)
                Y=U
                for _ in range(n):Y=Q(Y)
                K=log(mul(inv(V),Y));res.append(abs(K).max())
                if res[-1]<1e-13 or res[-1]>1:break
                k=K.reshape(-1,3);p=Rp@(k[:,0]+1j*k[:,1]);w=w-np.stack([p.real,p.imag,R0@k[:,2]],-1).reshape(w.shape)
            if best is None or res[-1]<best[0]:best=(res[-1],sgn,res,plaq(U))
        _,sgn,res,(k,e)=best;print("(b) eps=%.2f n=%d max|V_P-1|=%.3f (sign %+d) residuals %s  energy ratio %.3f  9^n max|U_p-1|/max|V_P-1| = %.2f"%(eps,n,kV,sgn," ".join("%.0e"%r for r in res),e/eV,9**n*k/kV),flush=True)
