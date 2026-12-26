from fib import *
rowsA=[[(np.array(y,float),n,w/19.) for (y,n),w in R.items()] for R in rows]
Y=np.array([y-1.5*np.eye(4)[mu] for mu in range(4) for y,n,w in rowsA[mu]]); MU=np.array([mu for mu in range(4) for _ in rowsA[mu]]); NN=np.array([n for mu in range(4) for y,n,w in rowsA[mu]]); WW=np.array([w for mu in range(4) for y,n,w in rowsA[mu]])
def Cs(p):      # 4x4 symbol, bond phases at midpoints, links at base point
    c=np.zeros((4,4),complex); np.add.at(c,(MU,NN),WW*np.exp(1j*Y@p)); return c/9
def G(P,c):
    P=np.array(P,float); W=np.zeros((4,4),complex); Sp=0
    for k in itertools.product((-1,0,1),repeat=4):
        p=(P+2*np.pi*np.array(k))/3; D=np.exp(1j*p)-1; n2=np.vdot(D,D).real; C=Cs(p)
        if not any(k): C0,D0,n0=C,D,n2
        else:
            Pi=np.eye(4)-np.outer(D,D.conj())/n2; W+=C@Pi@C.conj().T/(n2-c); Sp+=1/n2
    # phases: C at different k use midpoint phases exp(i p.mid): relative signs between k matter -> restore common phase
    return C0,D0,n0,W,Sp
