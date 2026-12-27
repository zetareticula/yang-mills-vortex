# brute force: real SU(3) matrices, constant flux background, cell with integer charges
import numpy as np, itertools, scipy.linalg as sl
from ol import *
rng=np.random.default_rng(1)
def run(plane,q=2):
    c=Cell(q,plane); th=np.array([2,-1,-1]) if plane[0]%2 else np.array([1,0,-1])
    f=2*np.pi/(9*q); m,n=plane
    def U0(x,mu):
        a=f*x[m] if mu==n else 0.; return np.diag(np.exp(1j*th*a))
    X={}
    for key in c.idx:
        a=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3)); a=a-a.conj().T; a-=np.trace(a)/3*np.eye(3); X[key]=a
    def Xat(y,mu):   # covering-lattice fluctuation, periodic up to gauge function
        y=list(y); xr=[y[a]%c.dim[a] for a in range(4)]; tm=y[m]//c.dim[m]
        x=X.get((tuple(xr),mu)); 
        if x is None: return np.zeros((3,3),complex)
        g=np.diag(np.exp(-1j*th*f*tm*c.dim[m]*y[n])); return g@x@g.conj().T
    def U(y,mu,e): return sl.expm(e*Xat(y,mu))@U0(y,mu)
    def hol(x,steps,e):
        W=np.eye(3,dtype=complex); y=list(x)
        for mu,s in steps:
            if s>0: W=W@U(y,mu,e); y[mu]+=1
            else: y[mu]-=1; W=W@U(y,mu,e).conj().T
        return W
    def S(e):
        t=0.
        for x in itertools.product(*[range(d) for d in c.dim]):
            for mu in range(4):
                for nu in range(mu+1,4): t+=3-np.trace(hol(x,[(mu,1),(nu,1),(mu,-1),(nu,-1)],e)).real
        return t
    def V(i,mu,e):
        x=[0]*4;x[m]=3*i;T=[nu for nu in range(4) if nu!=mu];A=0
        for r in OFF(mu):
            tr=[(T[a],r[a]) for a in range(3) if r[a]]
            A=A+hol(x,tr+[(mu,1)]*3+[(nu,-g) for nu,g in reversed(tr)],e)
        u,s,v=np.linalg.svd(A); W=u@v; return W/np.linalg.det(W)**(1/3)
    h=1e-3; num=(S(h)-2*S(0)+S(-h))/h**2; g1=(S(h)-S(-h))/(2*h)
    # formula
    form=0.; k=[0]*4; maxd=0
    V1={(i,mu):(V(i,mu,h)-V(i,mu,-h))/(2*h)@V(i,mu,0).conj().T for i in range(q) for mu in range(4)}
    keys=list(c.idx)
    def cellform(t,s_): # charge t for phases, sum weight s_/2 : generalised build
        return None
    # charged pairs: use general builder by patching flux: phases with charge (ti-tj), extra weights cos((ti+tj)F/2)
    def gen(ti,tj):
        nd=len(keys); H=np.zeros((nd,nd),complex); D=np.zeros((4*q,nd),complex); ch=ti-tj; su=(ti+tj)/2
        for x in itertools.product(*[range(d) for d in c.dim]):
            for mu in range(4):
                for nu in range(mu+1,4):
                    t,P=c.path(x,[(mu,1),(nu,1),(mu,-1),(nu,-1)],f,k,None,ch); w=np.cos(su*P)
                    for a in range(len(t)):
                        for b in range(len(t)):
                            z=np.cos(ch*P/2) if a==b else np.exp((1j if a<b else -1j)*ch*P/2)
                            H[t[b][0],t[a][0]]+=w*z*t[a][1]*np.conj(t[b][1])
        for i in range(q):
            x=[0]*4;x[m]=3*i
            for mu in range(4):
                T=[nu for nu in range(4) if nu!=mu];Z=0;_,P0=c.path(x,[(mu,1)]*3,f,k,None,ch)
                for r in OFF(mu):
                    tr=[(T[a],r[a]) for a in range(3) if r[a]]
                    t,P=c.path(x,tr+[(mu,1)]*3+[(nu,-g) for nu,g in reversed(tr)],f,k,None,ch); ph=P-P0
                    Z+=np.cos(ch*ph/2)*np.cos(su*ph)
                    for j,cc in t: D[4*i+mu,j]+=np.exp(-1j*ch*ph/2)*np.cos(su*ph)*cc
                D[4*i+mu]/=Z
        return H,D
    for i in range(3):
        for j in range(i+1,3):
            w=np.array([X[key][i,j] for key in keys]); H,D=gen(th[i],th[j])
            form+=2*(w.conj()@H@w).real; d=D@w
            maxd=max(maxd,max(abs(d[4*a+mu]-V1[a,mu][i,j]) for a in range(q) for mu in range(4)))
    for i in range(3):
        w=np.array([X[key][i,i].imag for key in keys]); H,D=c.build(f,k,0,th[i]); form+=(w@H@w).real
    dn=np.array([c.build(f,k,0,th[i])[1]@np.array([X[key][i,i].imag for key in keys]) for i in range(3)]).real; dn-=dn.mean(0)
    maxn=max(abs(dn[i][4*a+mu]-V1[a,mu][i,i].imag) for i in range(3) for a in range(q) for mu in range(4))
    print(plane,"action: numeric %.6f formula %.6f  first-derivative %.1e | map charged err %.1e neutral err %.1e (size %.2f)"%(num,form,g1,maxd,maxn,abs(dn).max()),flush=True)
for p in [(0,1),(1,2),(2,3)]: run(p)
