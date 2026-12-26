"""brute-force log J for SU(N) on the smallest torus; checks G>=1/19 and the size of the Hessian along geodesics away from U=1"""
import sys,itertools,numpy as np,scipy.linalg as la
sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','fibre')); from fib import path,S
def basis(N):
    B=[]
    for i in range(N):
        for j in range(i+1,N):
            a=np.zeros((N,N),complex);a[i,j]=1;a[j,i]=-1;B.append(a/2**.5); a=np.zeros((N,N),complex);a[i,j]=a[j,i]=1j;B.append(a/2**.5)
    for k in range(1,N): a=np.diag([1j]*k+[-1j*k]+[0]*(N-k-1));B.append(a/np.sqrt(k*(k+1)))
    return np.array(B)
def T(U,Bs,n=3):
    N=U.shape[-1]; d=len(Bs); w=n**np.arange(3,-1,-1); out=np.zeros((4*d,324*d)); smin=9
    for m in range(4):
        A=0;ins=[]
        for o in S:
            g=np.eye(N,dtype=complex);seg=[]
            for (y,k,s) in path(m,o):
                l=4*int((np.array(y)%n)@w)+k
                if s>0: g=g@U[l]; seg.append((l,1,g))
                else: seg.append((l,-1,g)); g=g@U[l].conj().T
            A=A+g/19; ins+=[(l,s,q,q.conj().T@g) for l,s,q in seg]
        x,sg,yh=np.linalg.svd(A); smin=min(smin,sg[-1]); den=sg[:,None]+sg[None]
        for (l,s,q,rest) in ins:
            M=x.conj().T@(q@Bs@rest)@yh.conj().T*s/19; Om=(M-M.conj().transpose(0,2,1))/den; Y=x@Om@x.conj().T
            out[d*m:d*m+d,d*l:d*l+d]+=-np.einsum('aij,bji->ab',Bs,Y).real
    return out,smin
def f(U,Bs):
    t,s=T(U,Bs); G=t@t.T; return .5*np.linalg.slogdet(G)[1],np.linalg.eigvalsh(G)[0],s
rng=np.random.default_rng(1)
for N in (2,3):
    Bs=basis(N); d=len(Bs)
    for eps in (0.,.1,.2,.3):
        U=np.array([la.expm(eps*np.tensordot(rng.normal(size=d),Bs,1)) for _ in range(324)]); f0,g0,s0=f(U,Bs); r=[]
        for t in range(6):
            sup=rng.permutation(324)[:[324,1,4,20,324,2][t]]; H=np.zeros((324,N,N),complex); H[sup]=np.tensordot(rng.normal(size=(len(sup),d)),Bs,1); H/=np.sqrt((abs(H)**2).sum()); e=1e-2
            v=[f(np.array([u@la.expm(a*h) for u,h in zip(U,H)]),Bs)[0] for a in (e,-e)]; r.append(((v[0]+v[1]-2*f0)/e**2,(v[0]-v[1])/2/e))
        print("N",N,"eps",eps,"s_min",round(s0,3),"min eig G",round(g0,4),"second derivs",[round(a,2) for a,_ in r],"first",[round(b,2) for _,b in r],flush=True)
