"""3-d Z2 gauge theory through its dual Ising model. Cross-section l x n, transfer in direction 2.
Lp, La: largest eigenvalues, periodic / antiperiodic across n (one unit of electric flux along l).
E=log(Lp/La), f(l)=log Lp(l)+l*e, e=-lim log Lp(l)/l. Claims: h=E-2f concave in l;
E(l)<=s*l+2f(l); s*(l2-l1)<=E(l2)-E(l1)+2f(l1), s=lim h/l."""
import numpy as np, math
def lam(K,l,n,anti):
    N=l*n;S=1<<N;st=np.arange(S);sp=1-2*((st[:,None]>>np.arange(N))&1)
    idx=lambda x,y:(x%l)*n+(y%n)
    e=np.zeros(S)
    for x in range(l):
        for y in range(n):
            if l>1: e+=sp[:,idx(x,y)]*sp[:,idx(x+1,y)]
            else: e+=1
            e+=sp[:,idx(x,y)]*sp[:,idx(x,y+1)]*(-1 if anti and y==n-1 else 1)
    w=np.exp(K*e/2);v=np.ones(S);a,b=math.exp(K),math.exp(-K);old=0
    for it in range(4000):
        u=w*v
        u=u.reshape([2]*N)
        for ax in range(N):
            u0=np.take(u,0,ax);u1=np.take(u,1,ax);u=np.stack([a*u0+b*u1,b*u0+a*u1],ax)
        u=w*u.reshape(-1);nr=np.linalg.norm(u);v=u/nr
        if abs(nr/old-1)<1e-14 if old else False: break
        old=nr
    return math.log(nr)
for K in (.25,.3,.4):
  for n in (2,3):
    ls=range(1,(8 if n==2 else 6));P=[lam(K,l,n,0) for l in ls];A=[lam(K,l,n,1) for l in ls]
    # l=1 ring has one self-bond, kept as the periodic lattice does
    # vacuum and tension per length from the last differences (transfer in l has a gap)
    e=-(P[-1]-P[-2]);U=[-(p+a)-2*l*e for p,a,l in zip(P,A,ls)];s=U[-1]-U[-2]
    f=[p+l*e for p,l in zip(P,ls)];E=[p-a for p,a in zip(P,A)]
    conc=max(U[i+1]-2*U[i]+U[i-1] for i in range(1,len(U)-1))
    low=max(E[i]-2*f[i]-s*(i+1) for i in range(len(E)))
    up=max(s*(j-i)-(E[j]-E[i]+2*f[i]) for i in range(len(E)) for j in range(i+1,len(E)))
    print("K",K,"n",n,"max 2nd difference of h %.1e"%conc,"| lower viol %.1e upper viol %.1e"%(low,up),"| s %.4f"%s,"E",np.round(E,3),"f",np.round(f,3))
