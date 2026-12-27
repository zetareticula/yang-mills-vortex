from ol import *
import cmath
def Dsym(p):
    D=np.zeros((4,4),complex)
    for mu in range(4):
        T=[n for n in range(4) if n!=mu]
        for r in OFF(mu):
            R=dict(zip(T,r)); D[mu,mu]+=np.exp(1j*sum(R[n]*p[n] for n in T))*sum(np.exp(1j*j*p[mu]) for j in range(3))
            for nu in T:
                s={1:1,0:0,-1:-np.exp(-1j*p[nu])}[R[nu]]
                D[mu,nu]+=s*np.exp(1j*sum(R[q]*p[q] for q in T if q<nu))*(1-np.exp(3j*p[mu]))
    return D/19
def brute(p):   # walk along the paths
    D=np.zeros((4,4),complex)
    for mu in range(4):
        T=[n for n in range(4) if n!=mu]
        for r in OFF(mu):
            tr=[(T[a],r[a]) for a in range(3) if r[a]]; y=np.zeros(4)
            for nu,s in tr+[(mu,1)]*3+[(n,-g) for n,g in reversed(tr)]:
                if s>0: D[mu,nu]+=np.exp(1j*p@y); y[nu]+=1
                else: y[nu]-=1; D[mu,nu]-=np.exp(1j*p@y)
    return D/19
rng=np.random.default_rng(3); e1=e2=0; sm=9
for _ in range(200):
    p=rng.uniform(-np.pi,np.pi,4); D=Dsym(p); d=np.exp(1j*p)-1; g=np.exp(3j*p)-1
    e1=max(e1,abs(D-brute(p)).max()); e2=max(e2,abs(D@d-g).max())
    S=sum(Dsym(p+2*np.pi*np.array(k)/3)@Dsym(p+2*np.pi*np.array(k)/3).conj().T for k in itertools.product(range(3),repeat=4))/81; sm=min(sm,np.linalg.eigvalsh(S)[0])
print("symbol vs paths",e1,"covariance",e2,"min eig DD*",sm,">=1/19=",1/19)
p=rng.uniform(-1,1,4); H,D0=Cell(1,(0,1)).build(0.,3*p,1); w=np.linalg.eigvalsh(H); print("kernel dim of H on 244 tree-gauge links, P!=0:",(w<1e-9).sum()," P=0:",(np.linalg.eigvalsh(Cell(1,(0,1)).build(0.,[0.]*4,1)[0])<1e-9).sum())
# Schur identity: (D M^-1 D+)^-1 = K + t, K soft
for P in (.8,.4,.2):
    H,D=Cell(1,(0,1)).build(0.,[P,0,0,0],1); o=[]
    for t in (1.,4.): M=H+t*D.conj().T@D; o.append(np.linalg.eigvalsh(np.linalg.inv(D@np.linalg.solve(M,D.conj().T))-t*np.eye(4)))
    N=sl.null_space(D); print("P",P,"K eig",np.round(o[0],6),"t-dep",abs(o[0]-o[1]).max(),"fibre min",np.linalg.eigvalsh(N.conj().T@H@N)[0])
u=np.log(3)*11/(12*np.pi**2)
for n in (2,3,4,10): 
  for pl,a,d in (((0,1),-.0772,-.124410),((1,2),-.08513,-.124513),((2,3),-.08757,-.122134)):
    c=2*n*n*a+(n*n-2)*d; print("N",n,pl,"c1 %.4f universal %.4f |R|/univ %.3f"%(c,-u*n*n,abs(c+u*n*n)/(u*n*n)))
