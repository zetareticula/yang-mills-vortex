# exact test of the splitting inequality and recursion constants: 2D Ising, uneven splits
import numpy as np,itertools,math
def logT(M,K):
    c=np.array(list(itertools.product([1,-1],repeat=M)));h=np.exp(.5*K*sum(c[:,i]*c[:,(i+1)%M] for i in range(M)))
    return np.linalg.eigvalsh(h[:,None]*np.exp(K*c@c.T)*h[None])
bad=cnt=0;mx=0;bx=0;cb=0;mb=0
def Xi(a): 
    c=math.expm1(a);return c/(1+math.sqrt(1-c*c)) if c<1 else None
for K in(.1,.2,.3,.36,.4,.44,.5):
    ev={M:logT(M,K) for M in range(2,11)}
    F=lambda n,M:n*math.log(ev[M][-1])+math.log(((np.abs(ev[M])/ev[M][-1])**n).sum())
    X=lambda n,M:math.log(((np.abs(ev[M])/ev[M][-1])**n).sum())
    for n in range(1,6):
        for M in range(4,11):
            D=2*F(n,M)-F(2*n,M)
            z=Xi(D)
            if z is not None:
                cb+=1; r=math.expm1(X(n,M))/z; mb=max(mb,r); bx+=r>1+1e-9
            for m in range(2,M//2+1):
                r=sum(2*F(n,p)-F(2*n,p) for p in(m,M-m))+X(m,2*n)+X(M-m,2*n);cnt+=1;bad+=D>r+1e-9;mx=max(mx,D/r)
print('split: cases',cnt,'violations',bad,'largest ratio',mx);print('x<=X(D): cases',cb,'violations',bx,'largest ratio',mb)
