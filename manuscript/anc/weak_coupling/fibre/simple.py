import numpy as np, itertools
from red import Y,MU,NN,WW
Yb=Y+1.5*np.eye(4)[MU]
K=np.array(list(itertools.product((-1,0,1),repeat=4)))
def parts(P):
    p=(np.array(P)+2*np.pi*K)/3; ph=np.exp(1j*p@Yb.T)*WW           # 81 x entries
    C=np.zeros((81,4,4),complex)
    for m in range(4):
        for n in range(4): C[:,m,n]=ph[:,(MU==m)&(NN==n)].sum(1)
    C/=9; D=np.exp(1j*p)-1; n2=(abs(D)**2).sum(1)
    return C,D,n2
def phi(P):
    C,D,n2=parts(P); z=40; hi=np.arange(81)!=z
    CD=np.einsum('kij,kj->ki',C,D)
    W=np.einsum('k,kij,klj->il',hi/n2.clip(1e-30),C,C.conj())-np.einsum('k,ki,kl->il',hi/n2.clip(1e-30)**2,CD,CD.conj())
    X=np.linalg.solve(C[z],W); X=np.linalg.solve(C[z],X.conj().T); return np.linalg.eigvalsh((X+X.conj().T)/2)[-1],np.linalg.svd(C[z])[1][-1]*9,np.linalg.eigvalsh(W)[-1]
if __name__=="__main__":
    g=np.linspace(0,np.pi,9); r=[(phi(P),P) for P in itertools.product(g,repeat=4)]
    m=max(r); print("max phi",m[0][0],np.round(m[1],2),"=> c >=",1/(1+m[0][0])); print("min sv(9 C0)",min(x[0][1] for x in r),"max W",max(x[0][2] for x in r))
    for P in ([0]*4,[np.pi,0,0,0],[np.pi]*4,[np.pi,np.pi,0,0]): print(P,phi(P))
