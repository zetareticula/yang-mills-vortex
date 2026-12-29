# (a) backtracking identity and pathwise inequality for SU(N); (b) analogue of Prop lc2:up in 2D Ising
import numpy as np
r=np.random.default_rng(1)
def su(N):
    q,_=np.linalg.qr(r.normal(size=(N,N))+1j*r.normal(size=(N,N)));return q/np.linalg.det(q)**(1/N)
bad=0;e=0
for N in(2,3):
  for _ in range(200):
    n=N*N+3;bot=[su(N) for _ in range(n)];top=[su(N) for _ in range(n)];ver=[su(N) for _ in range(n+1)] # ver[0] left side
    I=np.eye(N);d=lambda x:x.conj().T
    def P(x,i):
        m=I
        for k in range(i):m=m@x[k]
        return m
    C=[P(bot,i)@ver[i]@d(P(top,i))@d(ver[0]) for i in range(1,n+1)]
    s=0
    for i in range(n):
      for j in range(n):
        if i==j:continue
        w=np.trace(C[i]@d(C[j]))/N;s+=abs(w)**2
        a,b=min(i,j)+1,max(i,j)+1;mb=I;mt=I
        for k in range(a,b):mb=mb@bot[k];mt=mt@top[k]
        rect=np.trace(mb@ver[b]@d(mt)@d(ver[a]))/N
        e=max(e,abs(w-(rect if i>j else np.conj(rect))))
    bad+=s<n*n/N**2-n-1e-9
print('rectangle identity max error %.1e, inequality violations %d'%(e,bad))
a=[1.];
for s in(1,2,3):a.append(2**s+sum(2**t*a[s-t] for t in range(1,s+1)))
print('recursion',a,'-log(e^{1/90}-1)=',-np.log(np.exp(1/90)-1))
