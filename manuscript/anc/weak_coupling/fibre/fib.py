import numpy as np, itertools, scipy.linalg as sl
S=[r for r in itertools.product([-1,0,1],repeat=3) if sum(map(abs,r))<=2]
X3=list(itertools.product(range(3),repeat=4)); I={x:i for i,x in enumerate(X3)}
off=np.array([any(x) for x in X3])           # sites that are not coarse sites
ks=np.array(X3)
def path(mu,r):
    T=[n for n in range(4) if n!=mu]; st=[(T[i],r[i]) for i in range(3) if r[i]]
    y=np.zeros(4,int); out=[]
    for (n,s) in st+[(mu,1)]*3+[(n,-s) for n,s in reversed(st)]:
        if s>0: out.append((tuple(y),n,1)); y[n]+=1
        else: y[n]-=1; out.append((tuple(y),n,-1))
    return out
rows=[{} for _ in range(4)]
for mu in range(4):
    for r in S:
        for (y,n,s) in path(mu,r): rows[mu][(y,n)]=rows[mu].get((y,n),0)+s
rows=[{k:v for k,v in R.items() if v} for R in rows]        # integer weights, to be divided by 19
def ops(P):
    """basis a(x) periodic mod 3, A(x)=exp(iP.x/3)a(x).  returns d (6*81 x 324), dstar (81x324), C (4x324) with V_c normalisation"""
    P=np.array(P,float); e=np.exp(1j*P/3)
    d=np.zeros((486,324),complex); G=np.zeros((324,81),complex)
    for x in X3:
        i=I[x]; sh=[I[tuple((x[m]+(m==mu))%3 for m in range(4))] for mu in range(4)]
        for mu in range(4): G[4*i+mu,sh[mu]]+=e[mu]; G[4*i+mu,i]-=1
        for c,(mu,nu) in enumerate(itertools.combinations(range(4),2)):
            q=6*i+c; d[q,4*i+mu]+=1; d[q,4*sh[mu]+nu]+=e[mu]; d[q,4*sh[nu]+mu]-=e[nu]; d[q,4*i+nu]-=1
    C=np.zeros((4,324),complex)
    for mu in range(4):
        for (y,n),w in rows[mu].items(): C[mu,4*I[tuple(c%3 for c in y)]+n]+=w/19*np.exp(1j*P@np.array(y)/3)
    return d,G,C
def fibgap(P,full=False):
    d,G,C=ops(P); Z=np.vstack([C,G[:,off].conj().T]); N=sl.null_space(Z,rcond=1e-10); assert N.shape[1]==240,N.shape
    w=np.linalg.eigvalsh(N.conj().T@d.conj().T@d@N); return w if full else w[0]
if __name__=="__main__":
    print("P=0:",fibgap([0,0,0,0]))
    for q in itertools.permutations([.5,1.1,1.9,2.7]):
        if q[0]<1: print(q,round(fibgap(q),6))
    for nc in (1,2,3,4):
        v=[(fibgap(2*np.pi*np.array(k)/nc),k) for k in itertools.product(range(nc//2+1),repeat=4)]
        print("Lc",nc,"min over all momenta",min(v))
    rng=np.random.default_rng(1); v=sorted((fibgap(p),tuple(np.round(p,2))) for p in rng.uniform(0,np.pi,(300,4))); print(v[:4],v[-1])
