"""Heat-bath Monte Carlo for 4D SU(2) Wilson lattice gauge theory (Creutz heat bath,
checkerboard updates), action beta*sum_p (1 - 1/2 Tr U_p).  Measures the average plaquette
<1/2 Tr U_p> with binned-jackknife errors and integrated autocorrelation times.
Output: mc_su2.json.  Run: python3 mc_su2.py [L] [ntherm] [nmeas]"""
import numpy as np, json, sys, time
L=int(sys.argv[1]) if len(sys.argv)>1 else 6
NTH=int(sys.argv[2]) if len(sys.argv)>2 else 200
NME=int(sys.argv[3]) if len(sys.argv)>3 else 800
rng=np.random.default_rng(20261105)
D=4
def qmul(a,b):
    a0,a1,a2,a3=a[...,0],a[...,1],a[...,2],a[...,3]; b0,b1,b2,b3=b[...,0],b[...,1],b[...,2],b[...,3]
    return np.stack([a0*b0-a1*b1-a2*b2-a3*b3, a0*b1+a1*b0+a2*b3-a3*b2,
                     a0*b2-a1*b3+a2*b0+a3*b1, a0*b3+a1*b2-a2*b1+a3*b0],-1)
def qconj(a): return a*np.array([1,-1,-1,-1])
def sh(x,mu,s): return np.roll(x,-s,axis=mu)   # field at site x+s*mu
parity=np.indices((L,)*D).sum(0)%2
def staple(U,mu):
    V=np.zeros(U.shape[1:]); 
    for nu in range(D):
        if nu==mu: continue
        a=qmul(qmul(sh(U[nu],mu,1),qconj(sh(U[mu],nu,1))),qconj(U[nu]))
        Um=sh(U[nu],nu,-1)
        b=qmul(qmul(qconj(sh(Um,mu,1)),qconj(sh(U[mu],nu,-1))),Um)
        V=V+a+b
    return V
def heatbath(U,beta):
    for mu in range(D):
        for par in (0,1):
            V=staple(U,mu); m=(parity==par)
            Vs=V[m]; k=np.sqrt((Vs**2).sum(-1)); Vt=Vs/k[:,None]; kk=beta*k
            n=len(kk); x0=np.empty(n); todo=np.arange(n)
            while todo.size:
                r=rng.random(todo.size); kt=kk[todo]
                x=1+np.log(r+(1-r)*np.exp(-2*kt))/kt
                acc=rng.random(todo.size)**2 <= 1-x**2
                x0[todo[acc]]=x[acc]; todo=todo[~acc]
            v=rng.normal(size=(n,3)); v/=np.linalg.norm(v,axis=1)[:,None]
            X=np.concatenate([x0[:,None],np.sqrt(1-x0**2)[:,None]*v],1)
            U[mu][m]=qmul(X,qconj(Vt))   # U*Vt = X  =>  U = X*Vt^{-1}
def plaq(U):
    s=0.;c=0
    for mu in range(D):
        for nu in range(mu+1,D):
            P=qmul(qmul(U[mu],sh(U[nu],mu,1)),qmul(qconj(sh(U[mu],nu,1)),qconj(U[nu])))
            s+=P[...,0].mean(); c+=1
    return s/c
def tau_int(x):
    x=np.asarray(x)-np.mean(x); n=len(x); v=x.var(); t=0.5
    for lag in range(1,n//4):
        c=(x[:-lag]*x[lag:]).mean()/v; t+=c
        if lag>=6*t: break
    return t
def jack(x,nb=20):
    x=np.asarray(x); bs=len(x)//nb; b=x[:bs*nb].reshape(nb,bs).mean(1); m=b.mean()
    jk=(b.sum()-b)/(nb-1); return m, np.sqrt((nb-1)*((jk-jk.mean())**2).mean())
betas=[0.05,0.1,0.2,0.4,0.7,1.0,1.4,1.7,1.9,2.1,2.3,2.5,2.8,3.2,4.0]
out=[]; U=np.zeros((D,)+(L,)*D+(4,)); U[...,0]=1.
t0=time.time()
for beta in betas:
    for _ in range(NTH): heatbath(U,beta)
    ser=[]
    for _ in range(NME): heatbath(U,beta); ser.append(plaq(U))
    m,e=jack(ser); out.append(dict(beta=beta,plaq=m,err=e,tau=tau_int(ser),n=NME))
    print(beta,m,e,round(time.time()-t0,1),flush=True)
json.dump(dict(L=L,ntherm=NTH,nmeas=NME,data=out),open('mc_su2.json','w'),indent=1)
