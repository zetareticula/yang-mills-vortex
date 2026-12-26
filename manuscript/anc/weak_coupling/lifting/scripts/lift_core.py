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
