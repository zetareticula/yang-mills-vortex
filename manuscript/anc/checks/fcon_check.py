"""Checks around Theorem w:thm:Fcon, N=2,3,4: norms, polar map, translations, D D*, cone Stokes, block constants."""
import itertools
from collections import defaultdict
from stencil import *
from sun import *
for N in(2,3,4):
    I=np.eye(N);dN=1/(4*N);B=basis(N);mxL=0;lo,hi=9,0
    for _ in range(1500):
        U,V=haar(N),haar(N);s=1-np.trace(U).real/N;assert abs(hs(U-I)**2-2*N*s)<1e-9
        c=hs(U-V);assert c<=dist(U,V)+1e-9 and udist(U,V)<=np.pi/2*c+1e-9 and dist(U,V)<=np.pi*N**.5+1e-9
        if c<2*np.sin(np.pi/N):assert abs(dist(U,V)-udist(U,V))<1e-8
    def ball(g):
        E=rng.normal(size=(N,N))+1j*rng.normal(size=(N,N));return g+E*(dN*rng.random()/hs(E))
    for _ in range(800):
        g=haar(N);A,C=ball(g),ball(g);assert np.linalg.svd(A)[1].min()>=.75 and hs(Pi(A)-Pi(C))<=4/3*hs(A-C)+1e-9;mxL=max(mxL,hs(Pi(A)-Pi(C))/hs(A-C))
    def gram(g,e=1e-5):
        V=Pi(sum(g)/19).conj().T;D=[]
        for r in range(19):
            for X in B:
                h=list(g);h[r]=ex(e*X)@g[r];k=list(g);k[r]=ex(-e*X)@g[r];Y=(Pi(sum(h)/19)-Pi(sum(k)/19))/(2*e)@V;D.append([-np.trace(Y@b).real for b in B])
        D=np.array(D).T;return D@D.T
    for _ in range(6):
        g0=haar(N);g=[g0]+[near(N,.9*dN*19/18*rng.random())@g0 for _ in range(18)];A=sum(g)/19;assert hs(A-g0)<=dN
        w=np.linalg.eigvalsh(gram(g));lo,hi=min(lo,w[0]),max(hi,w[-1]);h=haar(N);hg=[h@x for x in g]
        assert abs(hs(sum(hg)/19-hg[0])-hs(A-g0))<1e-12 and hs(Pi(sum(hg)/19)-h@Pi(A))<1e-12
        assert np.allclose(np.linalg.eigvalsh(gram(hg)),w,atol=1e-7)
    assert lo>=1/19-1e-7 and hi<=16/171+1e-7
    # cone Stokes: random closed loops in a box
    worst=0
    for _ in range(12):
        n=(3,2,2,2);eps=rng.choice([.05,.5]);U=defaultdict(lambda:near(N,eps))
        H=lambda p:__import__('functools').reduce(lambda a,q:a@(U[(q[0],q[1])] if q[2]>0 else U[(q[0],q[1])].conj().T),p,I)
        th=max(hs(H(plaq_links((x,a,b)))-I) for a in range(4) for b in range(a+1,4) for x in itertools.product(*[range(n[i]+(i not in(a,b))) for i in range(4)]))
        x=(0,)*4;P=[]
        for _ in range(20):
            d=int(rng.integers(4));s=int(rng.choice([1,-1]));y=step(x,d,s)
            if 0<=y[d]<=n[d]:P.append((x,d,1) if s>0 else (y,d,-1));x=y
        for d in range(4):
            while x[d]:y=step(x,d,-1);P.append((y,d,-1));x=y
        q=hs(H(P)-I)/(len(P)*sum(n)*th);worst=max(worst,q);assert q<=1
    print('N=%d: Lip(Pi) observed %.3f <= 4/3; D D* in [%.5f, %.5f], bounds [%.5f, %.5f]; cone Stokes ratio %.3f'%(N,mxL,lo,hi,1/19,16/171,worst))
for L,(i,p,r,A,th) in {6:(5300,9360,18756,1960,1.7e-5),8:(6450,11340,22572,2280,1.2e-5),10:(7600,13320,26388,2624,8.6e-6)}.items():
    hi=(L+4,6,6,6);inn=lambda x,d:not any(k!=d and x[k] in(0,hi[k]) for k in range(4))
    Il=sum(inn(x,d) for d in range(4) for x in itertools.product(*[range(hi[k]+(k!=d)) for k in range(4)]))
    al=[(x,a,b) for a in range(4) for b in range(a+1,4) for x in itertools.product(*[range(hi[k]+(k not in(a,b))) for k in range(4)])]
    Pb=sum(any(inn(y,d) for y,d,_ in plaq_links(q)) for q in al)
    assert (Il,Pb,len(al)+15*18*L,(3*L+52)*(L+22))==(i,p,r,A) and abs(19/(960*2*L*Pb**.5)/th-1)<.04
print('block constants of the table reproduced for L=6,8,10')
