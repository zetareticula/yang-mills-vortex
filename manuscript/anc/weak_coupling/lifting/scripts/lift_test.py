# Full lifting: given a coarse SU(2) field V on a 2^4 torus, solve Q^(n)(S^(n-1)(F_V e^w))=V by the contraction of the proof (right inverse at the flat field).
import numpy as np, itertools, pickle, sys
from nltest import *
Ms=pickle.load(open('Ms.pkl','rb'))
Dst={}
for mu in range(4):
    for r in sten(mu):
        for o,i,s in path(mu,r):d=Dst.setdefault((mu,i),{});d[o]=d.get(o,0)+s/19
N=2
def Nmat(n):
    M=Ms[n-1];f=3*N;A=np.zeros((4*N**4,4*f**4))
    ix=lambda m,x,s:m*s**4+((x[0]%s*s+x[1]%s)*s+x[2]%s)*s+x[3]%s
    ker={}
    for (mu,i),st in Dst.items():
        for o,w in st.items():
            for nu in range(4):
                for y,m in M.get((i,nu),{}).items():k=(mu,nu,tuple(o[a]+y[a] for a in range(4)));ker[k]=ker.get(k,0)+w*m
    for x in itertools.product(range(N),repeat=4):
        for (mu,nu,z),v in ker.items():A[ix(mu,x,N),ix(nu,tuple(3*x[a]+z[a] for a in range(4)),f)]+=v
    return A
def F(V):
    U=np.zeros((4,)+(3*N,)*4+(4,));U[...,0]=1;g=grid(3*N)
    for mu in range(4):
        cr=g[...,mu]%3==2;U[mu][cr]=V[(mu,)+tuple(g[cr][:,a]//3 for a in range(4))]
    return U
rng=np.random.default_rng(11);B=rng.normal(size=(4,)+(N,)*4+(3,));B/=abs(B).max()
nmax=int(sys.argv[1])
for eps in (.1,.02):
    V=exp(eps*B);kV,eV=plaq(V)
    for n in range(1,nmax+1):
        A=Nmat(n);s=np.linalg.svd(A,compute_uv=False);R=np.linalg.pinv(A);w=np.zeros((4,)+(3*N,)*4+(3,));FV=F(V);res=[]
        for it in range(12 if n<3 else 7):
            U=mul(FV,exp(w))
            for _ in range(n-1):U=S(U)
            Y=U
            for _ in range(n):Y=Q(Y)
            K=log(mul(inv(V),Y));res.append(abs(K).max())
            if res[-1]<1e-13:break
            w=w-(R@K.reshape(-1,3)).reshape(w.shape)
        k,e=plaq(U);print("eps=%.2f max|V_P-1|=%.3f n=%d  smin(N_n)=%.3f  residuals %s  energy fine/coarse=%.4f  9^n max|U_p-1|/max|V_P-1|=%.3f max|w|/max|V_P-1|=%.3f"%(eps,kV,n,s.min()," ".join("%.0e"%r for r in res),e/eV,9**n*k/kV,abs(w).max()/kV),flush=True)
