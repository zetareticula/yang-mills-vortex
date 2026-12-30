# exact checks for Section 20.61: P'P is the rotation with cos 3/5; group orders for the ratios sqrt2 and 2
from fractions import Fraction as F
import itertools
def mm(A,B): return tuple(tuple(sum(A[i][k]*B[k][j] for k in range(4)) for j in range(4)) for i in range(4))
def T(A): return tuple(zip(*A))
def conj(M,g,n): return tuple(tuple(F(x,n) for x in r) for r in mm(T(M),mm(g,M)))
def dbl(a,b): return ((a,-b,0,0),(b,a,0,0),(0,0,a,-b),(0,0,b,a))
P=((1,0,0,0),(0,-1,0,0),(0,0,1,0),(0,0,0,1))
gens=[P]+[tuple(tuple(int(j==(b if i==a else a if i==b else i)) for j in range(4)) for i in range(4)) for a,b in((0,1),(1,2),(2,3))]
R=mm(conj(dbl(2,1),P,5),P);print([[str(x) for x in r] for r in R])
assert R[0][0]==F(3,5) and R[2]==(0,0,1,0) and R[3]==(0,0,0,1)
def order(gs,cap=4000):
    I=tuple(tuple(F(int(i==j)) for j in range(4)) for i in range(4));S={I};fr=[I]
    while fr:
        nf=[]
        for g in fr:
            for h in gs:
                k=mm(g,h)
                if k not in S: S.add(k);nf.append(k)
        fr=nf
        if len(S)>cap: return '>%d'%cap
    return len(S)
q=((1,-1,-1,-1),(1,1,-1,1),(1,1,1,-1),(1,-1,1,1))
for name,M,n in(("cubic",None,1),("sqrt2",dbl(1,1),2),("2",q,4),("sqrt5",dbl(2,1),5)):
    print(name,order(gens+([conj(M,g,n) for g in gens] if M else [])))
