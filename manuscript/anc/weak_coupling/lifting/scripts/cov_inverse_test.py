# Lemma on the covariant right inverse: tests of (i), of the size and decay of E, on a non-commuting background with links far from 1.
import numpy as np, itertools, pickle
from exact_defs import path, sten
from nltest import mul, inv, exp
Ms=pickle.load(open('Ms.pkl','rb'));rng=np.random.default_rng(2)
a=rng.normal(size=(4,4,3));a=a-a.transpose(1,0,2);a/=np.linalg.norm(a,axis=-1).max()
def link(f):                                       # V_mu(x)=exp(c_mu + f sum_nu x_nu a_{mu nu}) , c_mu parallel constants (nontrivial holonomy), in a random gauge
    cache={};g={}
    c=np.array([[0,0,.8],[0,0,-.5],[0,0,1.1],[0,0,.3]])
    def G(x):
        if x not in g:q=np.random.default_rng(abs(hash(x))%2**32).normal(size=4);g[x]=q/np.linalg.norm(q)
        return g[x]
    def V(x,m):
        k=(x,m)
        if k not in cache:
            y=list(x);y[m]+=1;cache[k]=mul(mul(G(x),mul(exp(c[m]),exp(f*np.einsum('n,nc->c',np.array(x,float),a[m])))),inv(G(tuple(y))))
        return cache[k]
    return V
ONE=np.array([1.,0,0,0]);hs=lambda q:np.sqrt(2)*np.linalg.norm(q)
def curv(V,R):
    m=0
    for x in rng.integers(-R,R+1,size=(400,4)):
        x=tuple(map(int,x))
        for p in range(4):
            for q in range(p+1,4):
                xp=list(x);xp[p]+=1;xq=list(x);xq[q]+=1
                m=max(m,hs(mul(mul(V(x,p),V(tuple(xp),q)),inv(mul(V(x,q),V(tuple(xq),p))))-ONE))
    return m
def T(V,x,y,memo):
    if (x,y) in memo:return memo[x,y]
    q=ONE;z=list(x)
    for i in range(4):
        while z[i]!=y[i]:
            if y[i]>z[i]:q=mul(q,V(tuple(z),i));z[i]+=1
            else:z[i]-=1;q=mul(q,inv(V(tuple(z),i)))
    memo[x,y]=q;return q
l1=lambda x,y:sum(abs(p-q) for p,q in zip(x,y))
def Ad(q):                                         # 3x3 matrix
    w,x,y,z=q;return np.array([[w*w+x*x-y*y-z*z,2*(x*y-w*z),2*(x*z+w*y)],[2*(x*y+w*z),w*w-x*x+y*y-z*z,2*(y*z-w*x)],[2*(x*z-w*y),2*(y*z+w*x),w*w-x*x-y*y+z*z]])
f0=2e-4;V=link(f0);R=9;f=curv(V,R);memo={};mr=0
for t in range(4000):
    x,y,z=[tuple(map(int,q)) for q in rng.integers(-4,5,size=(3,4))]
    if y==z or x==y:continue
    mr=max(mr,hs(mul(T(V,x,y,memo),T(V,y,z,memo))-T(V,x,z,memo))/(f*l1(y,z)*(l1(x,y)+l1(y,z))))
print("background: sup|V_P-1|=%.2e, random gauge. (i): max |V_xy V_yz - V_xz| / ( f |y-z| (|x-y|+|y-z|) ) = %.3f  (must be <= 1)"%(f,mr))
# flat kernels N_n and R_n on a coarse torus of side Lc (large, so that images are negligible on the scale tested)
def kernels(n,Lc=14):
    M=Ms[n-1];ker={}
    for mu in range(4):
        for r in sten(mu):
            for o,i,s in path(mu,r):
                for nu in range(4):
                    for y,m in M.get((i,nu),{}).items():k=(mu,nu,tuple(o[a]+y[a] for a in range(4)));ker[k]=ker.get(k,0)+s*m/19
    byr={}                                          # residue class of e -> list (mu, y, v), e = 3y+res
    for (mu,nu,z),v in ker.items():
        if abs(v)>1e-15:byr.setdefault((nu,)+tuple(q%3 for q in z),[]).append((mu,tuple(q//3 for q in z),v))
    P=np.zeros((Lc,)*4+(4,4))
    for l in byr.values():
        for m1,y1,v1 in l:
            for m2,y2,v2 in l:P[tuple((y1[q]-y2[q])%Lc for q in range(4))+(m1,m2)]+=v1*v2
    Pi=np.fft.ifftn(np.linalg.inv(np.fft.fftn(P,axes=(0,1,2,3))),axes=(0,1,2,3)).real   # kernel (NN*)^{-1}(b,b') as function of x_b'-x_b up to sign convention
    return ker,byr,P,Pi,Lc
for n in (1,3):
    ker,byr,P,Pi,Lc=kernels(n);H=Lc//2
    # R(e,b') = sum_{b''} N(b'',e) (NN*)^{-1}(b'',b')
    x0=(1,-1,0,2);mu0=1;xb=list(x0);xb[mu0]+=1;xb=tuple(xb)
    es=[(nu,tuple(3*x0[q]+z[q] for q in range(4)),v) for (mu,nu,z),v in ker.items() if mu==mu0 and abs(v)>1e-15]
    sel=[y for y in itertools.product(range(-4,5),repeat=4) if sum(map(abs,y))<=8];pick=[sel[i] for i in rng.choice(len(sel),260,replace=False)]+[(0,0,0,0)]+[(k,0,0,0) for k in range(-6,7)]
    out={};chk=0
    for y in pick:
        xp=tuple(x0[q]+y[q] for q in range(4))
        for mu2 in range(4):
            xb2=list(xp);xb2[mu2]+=1;xb2=tuple(xb2);E=np.zeros((3,3));fl=0;bd=0;base=Ad(T(V,xb,xb2,memo))
            for nu,z,v in es:
                res=(nu,)+tuple(q%3 for q in z);c=tuple(q//3 for q in z);Re=0
                for m1,y1,v1 in byr[res]:              # b''=(c-y1,m1)
                    dlt=tuple((xp[q]-c[q]+y1[q]+H)%Lc-H for q in range(4));Re+=v1*Pi[tuple(q%Lc for q in dlt)+(m1,mu2)]
                ze=list(z);ze[nu]+=1;xe=tuple(q//3 for q in ze)
                E+=v*Re*(Ad(mul(T(V,xb,xe,memo),T(V,xe,xb2,memo)))-base);fl+=v*Re;bd+=2*abs(v*Re)*l1(xe,xb2)*(l1(xb,xe)+l1(xe,xb2))
            chk=max(chk,abs(fl-(y==(0,0,0,0) and mu2==mu0)));assert np.linalg.norm(E,2)<=bd*f+1e-12;k=l1(xb,xb2);out[k]=max(out.get(k,0),np.linalg.norm(E,2)/f)
    print("n=%d: flat identity N R = 1 error %.1e;  max ||E(b,b')||/f by distance:"%(n,chk)," ".join("%d:%.1e"%(k,out[k]) for k in sorted(out)),"; explicit bound (ii) holds for all pairs")
    a0=[np.abs(Pi[tuple(q%Lc for q in y)]).max() for y in [(k,0,0,0) for k in range(7)]];print("     decay of (NN*)^{-1} along an axis:"," ".join("%.1e"%q for q in a0))
