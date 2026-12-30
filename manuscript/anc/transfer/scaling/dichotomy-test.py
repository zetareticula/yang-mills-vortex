# checks of the inequalities of Section 20.64 (they are proved there; this only guards against slips)
import numpy as np
r=np.random.default_rng(0);bad=0
for t in range(20000):
    E=r.uniform(.2,1,r.integers(1,80))*10**r.uniform(-.3,1.3);x=lambda s:np.exp(-s*E).sum()
    s=r.uniform(.05,.95);u=r.uniform(1.05,4);th=(u-1)/(u-s)
    bad+=x(1)>x(s)**th*x(u)**(1-th)*(1+1e-9);bad+=E.min()>np.log(x(s)/x(1))/(1-s)+1e-9
print("violations",bad)
def haar(N):
    q,R=np.linalg.qr(r.normal(size=(N,N))+1j*r.normal(size=(N,N)));q=q*(np.diag(R)/abs(np.diag(R)));return q/np.linalg.det(q)**(1/N)
for N in(2,3):
    mn=9
    for t in range(200):
        U=[haar(N) for _ in range(3)] if t%2 else [np.diag(np.exp(2j*np.pi*(v:=r.normal(size=N))-2j*np.pi*v.mean())) for _ in range(3)]
        g=[np.linalg.matrix_power(U[0],a)@np.linalg.matrix_power(U[1],b)@np.linalg.matrix_power(U[2],c) for a in range(N) for b in range(N) for c in range(N)]
        G=np.array([[abs(np.trace(p@q.conj().T)/N)**2 for q in g] for p in g]);n=len(g);mn=min(mn,(G.sum()-n)/(n*(n-1)))
    print("N",N,"least average of |w|^2 over pairs",mn,"bound",1/(N*N+N+1))
