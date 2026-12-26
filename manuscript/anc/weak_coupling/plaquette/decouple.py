"""In the block tree gauge every bond's 19 paths use only their own line links, and different bonds (and paths) share none.
Then Phi_V = V.Phi_1 under a -> V_b a V_b^-1 (first links), m -> V_b m (middle links): an isometry."""
from hol import *
use={}
for X in XS:
    for m in range(4):
        for o in S:
            L=[(lid(3*np.array(X)+np.array(y),k)) for y,k,s in path(m,o)]; k=len(L); legs=(k-3)//2
            assert all(l in tree for l in L[:legs]+L[legs+3:])            # legs are tree links
            for l in L[legs:legs+3]:
                if l not in tree: use.setdefault(l,[]).append((X,m,o))
print("non-tree links used:",len(use)," max number of (bond,path) per link:",max(map(len,use.values())))
from collections import Counter
print("free line links per bond by direction:",{m:sum(1 for v in use.values() if v[0][1]==m)//len(XS) for m in range(4)})
rg=np.random.default_rng(3);U=la.expm(np.tensordot(rg.normal(size=(4*n**4,3))*.5,Bs,1));U[list(tree)]=np.eye(2)
V=la.expm(np.tensordot(rg.normal(size=(len(XS)*4,3))*1.5,Bs,1));W=U.copy()
for bx,X in enumerate(XS):
    for m in range(4):
        g=V[4*bx+m]
        for o in S:
            L=[lid(3*np.array(X)+np.array(y),k) for y,k,s in path(m,o)];j=(len(L)-3)//2
            W[L[j]]=g@U[L[j]]@g.conj().T;W[L[j+1]]=g@U[L[j+1]]
P1,P2=Phi(U),Phi(W);print("max |Phi(tau_V U) - V Phi(U)| =",min(abs(P2-V@P1).max(),9), "(sign ambiguity of sqrt det:",max(min(abs(a-b).max(),abs(a+b).max()) for a,b in zip(P2,V@P1)),")")
from math import sqrt
for N_ in (2,3):
    s=.75;f1,f2,f3=.5*s**-3,.75*s**-5,1.875*s**-7;p0,p1,p2,p3=1/s,2*f1,4*(f1+f2),8*(f1+3*f2+f3);v1=p0+p1;v2=p0+2*p1+p2;v3=p0+3*p1+3*p2+p3;B1=v2+v1*v1;B2=v3+3*v1*v2;dd=N_*N_-1;t=sqrt(55*dd)/19
    CJ=3*(sqrt(19*dd)*t*B2+38*(t*B1)**2);print("N",N_,"C_J tree gauge",CJ," 2N C_J/c3",2*N_*CJ*2.1e7)
C1=sqrt((6*sqrt(24))**2+8**2+(B1*7*np.pi/2*sqrt(31*117)/19)**2);print("C1",C1,"delta",1/(C1*sqrt(7400)),"eps1",1/(C1*sqrt(7400))/(3*6208),"cut",2*1286/3100**2*1.0,1/3700)
