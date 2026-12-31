import numpy as np, itertools, math
rng=np.random.default_rng(7)
# 1 heat-bath covariance bound on random Ising chains/graphs (exact enumeration), mu weight, M=max(2,..)
def heat(n,Jm):
    J=np.zeros((n,n))
    for i in range(n):
        for j in range(i+1,n):
            if j-i<=2: J[i,j]=J[j,i]=rng.uniform(-Jm,Jm)
    h=rng.uniform(-.5,.5,n);S=np.array(list(itertools.product([-1,1],repeat=n)));w=np.exp(.5*np.einsum('si,ij,sj->s',S,J,S)+S@h);w/=w.sum()
    idx={tuple(s):i for i,s in enumerate(S)};N=len(S);L=-n*np.eye(N)
    for b in range(n):
        T=S.copy();T[:,b]*=-1;f=np.array([idx[tuple(t)] for t in T]);p=w/(w+w[f]);L[np.arange(N),np.arange(N)]+=p;L[np.arange(N),f]+=1-p
    D=np.sqrt(w);A=D[:,None]*L/D[None,:];lam=-np.sort(np.linalg.eigvalsh((A+A.T)/2))[-2]
    C=np.zeros((n,n))
    for b in range(n):
        pb=1/(1+np.exp(-2*(S@J[b]+h[b])))
        for a in range(n):
            if a!=b:
                T=S.copy();T[:,a]*=-1;f=[idx[tuple(t)] for t in T];C[a,b]=np.max(np.abs(pb-pb[f]))
    return S,w,lam,C
bad=0;worst=0
for _ in range(60):
    n=7;S,w,lam,C=heat(n,rng.uniform(.1,1.2));d=np.abs(np.subtract.outer(np.arange(n),np.arange(n)));mu=1.
    W=C*np.exp(mu*d);M=max(2,W.sum(0).max(),W.sum(1).max());k=2*(M-1)
    for q in range(1,n):
        f,g=S[:,0]*1.,S[:,q]*1.;cov=abs((w*f*g).sum()-(w*f).sum()*(w*g).sum());vf=(w*f*f).sum()-(w*f).sum()**2;vg=(w*g*g).sum()-(w*g).sum()**2
        B=math.exp(-lam*mu*q/k)*math.sqrt(vf*vg)+math.exp(-mu*q/2)/k*4
        bad+=cov>B+1e-12;worst=max(worst,cov/B)
print("heat-bath bound violations",bad,"max ratio %.3f"%worst)
# 2 basin with sharp rate
v=0
for _ in range(4000):
    q,C=rng.uniform(.05,.98),rng.uniform(.1,5);r=(1-q)/C;d=d0=rng.uniform(0,.999)*r;qb=q+C*d0
    for k in range(1,80):
        d=q*d+C*d*d;v+=d>qb**k*d0*(1+1e-9)+1e-300 or d>q**k*d0*math.exp(min(600,C*d0/(q*(1-qb))))*(1+1e-9)+1e-300
print("basin violations",v)
# 3 Gibbs-Bogoliubov ordering and martingale log bound
v=0
for _ in range(4000):
    p=rng.dirichlet(np.ones(6));Y=rng.normal(0,2,6);z=(p*np.exp(-Y)).sum();F=-math.log(z);E1=(p*np.exp(-Y)*Y).sum()/z;v+=not(E1-1e-12<=F<=(p*Y).sum()+1e-12)
    X=rng.uniform(-1.5,1.5,6);e=np.exp(X);blk=[[0,1,2],[3,4,5]];M1=np.empty(6)
    for b in blk:M1[b]=(p[b]*e[b]).sum()/p[b].sum()
    n2=(p*(e-M1)**2).sum();v+=abs(n2-((p*e*e).sum()-(p*M1*M1).sum()))>1e-12;v+=(p*(X-np.log(M1))**2).sum()**.5>math.exp(1.5)*n2**.5+1e-12
print("mean action / martingale violations",v)
print("9z+10:",[round(abs(9*np.exp(2j*np.pi/N)+10)**2-181-180*math.cos(2*math.pi/N),12) for N in (2,3,5)],"window 2/2025 =",1/45-43/2025,2/2025,"-log .977=%.4f"%-math.log(.977))
