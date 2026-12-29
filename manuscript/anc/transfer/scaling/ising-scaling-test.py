# Theorem check in an exactly solvable analogue: 2D Ising, D(L)=2 log Z(L x 2L) - log Z(2L x 2L), Kaufman
import numpy as np
from math import *
def logZ(K,m,n): # n sites around, m rows
    q=np.arange(0,2*n);c=np.cosh(2*K)**2/np.sinh(2*K)-np.cos(pi*q/n)
    g=np.arccosh(np.maximum(c,1.));g[0]=2*K+log(tanh(K))
    ls=0.5*m*n*log(2*sinh(2*K));o,e=g[1::2],g[0::2]
    A=lambda x:np.sum(np.abs(m*x/2)+np.log1p(np.exp(-np.abs(m*x))));
    def B(x):
        y=np.abs(m*x);return np.sum(y/2+np.log(-np.expm1(-y)+1e-300)),np.prod(np.sign(x))
    a,b,cc=A(o),A(e),None;s1,_=B(o);s2,sg=B(e)
    M=max(a,b,s1,s2);return ls+M+log((exp(a-M)+exp(b-M)+exp(s1-M)+sg*exp(s2-M))/2)
# brute check 3x4
import itertools
K=.3;m,n=3,4;Z=0
for s in itertools.product((-1,1),repeat=12):
    s=np.array(s).reshape(m,n);Z+=exp(K*((s*np.roll(s,1,0)).sum()+(s*np.roll(s,1,1)).sum()))
print('brute',log(Z),'kaufman',logZ(K,m,n))
D=lambda K,L:2*logZ(K,L,2*L)-logZ(K,2*L,2*L)
Kc=log(1+sqrt(2))/2
print('critical D:',[round(D(Kc,L),4) for L in(4,16,64,256)])
for d in(.1,.03,.01,.003,.001,.0003):
    K=Kc-d
    Ls=next(L for L in range(1,60000) if D(K,L)<=1/45)
    mass=-log(tanh(K))-2*K
    print('Kc-K=%.3f L_*=%d  mass*L_*=%.3f  D(L_*/2)=%.3f D(2L_*)=%.2e'%(d,Ls,mass*Ls,D(K,max(1,Ls//2)),D(K,2*Ls)))
