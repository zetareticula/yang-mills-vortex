# Exact test: |Hess f|^2 >= (1/d) Ric |grad f|^2 for gauge-invariant f on SU(2)^links, torus with even sides. Metric <X,Y>=-Tr XY, Ric=N/2=1.
import numpy as np,itertools,sys
rng=np.random.default_rng(1)
s=[np.array([[0,1],[1,0]],complex),np.array([[0,-1j],[1j,0]]),np.array([[1,0],[0,-1]],complex)]
E=[1j*a/np.sqrt(2) for a in s]                     # orthonormal: -Tr E E = 1
def ex(X):
    t=np.sqrt(max(0,-np.trace(X@X).real/2));return np.eye(2)*np.cos(t)+(X*np.sin(t)/t if t>1e-14 else X)
def run(sides,ntest,scale):
    d=len(sides);sites=list(itertools.product(*map(range,sides)));link={(x,m):i for i,(x,m) in enumerate(itertools.product(sites,range(d)))};n=len(link)
    st=lambda x,m,k=1:tuple((x[j]+(k if j==m else 0))%sides[j] for j in range(d))
    loops=[]
    for x in sites:
        for m in range(d):
            for v in range(m):loops.append([(link[x,m],1),(link[st(x,m),v],1),(link[st(x,v),m],-1),(link[x,v],-1)])
            l=[];y=x
            for _ in range(sides[m]):l.append((link[y,m],1));y=st(y,m)
            loops.append(l)
    U0=[None]*n;out=[]
    for _ in range(ntest):
        U=[ex(scale*sum(rng.normal()*e for e in E)) for _ in range(n)]
        c=rng.normal(size=len(loops))*(rng.random(len(loops))<rng.choice([.1,.3,1.]));q=rng.normal(size=len(loops))
        # derivatives of w=Tr/2 of a loop along left-invariant fields U->U exp(tE): exact insertion of E
        D=3*n;W=[];G=[];H=[]
        for l in loops:
            mats=[U[i] if o>0 else U[i].conj().T for i,o in l]
            def tr(ins):
                P=np.eye(2,dtype=complex)
                for k,(M,(i,o)) in enumerate(zip(mats,l)):
                    a=ins.get(k,[])
                    if o>0:
                        P=P@M
                        for e in a:P=P@e
                    else:
                        for e in a[::-1]:P=P@(-e)
                        P=P@M
                return np.trace(P).real/2
            g=np.zeros(D);h=np.zeros((D,D))
            for k,(i,o) in enumerate(l):
                for a in range(3):g[3*i+a]+=tr({k:[E[a]]})
                for k2,(i2,o2) in enumerate(l):
                    for a in range(3):
                        for b in range(3):
                            h[3*i+a,3*i2+b]+=(tr({k:[E[a]],k2:[E[b]]}) if k!=k2 else .5*(tr({k:[E[a],E[b]]})+tr({k:[E[b],E[a]]})))
            W.append(tr({}));G.append(g);H.append(h)
        W,G,H=map(np.array,(W,G,H));A=c+2*q*W                      # f = sum c w + q w^2
        g=np.tensordot(A,G,1);h=np.tensordot(A,H,1)+2*np.einsum('l,la,lb->ab',q,G,G);h=(h+h.T)/2
        out.append((h**2).sum()/(g**2).sum()*d)
    print('sides',sides,'scale %.1f: min over %d of |Hess f|^2 / ((1/d) Ric |grad f|^2) = %.3f'%(scale,ntest,min(out)))
for sc in(.3,1,3):run((2,2),60,sc)
run((4,2),15,1.);run((2,2,2),6,1.)
