"""(AC) in two dimensions, SU(2) heat kernel: x_j = 3 log(max p/min p), X_j = L^{2j} X_*."""
import numpy as np
J=np.arange(0,400)/2
def ext(X):
    w=np.exp(-X*J*(J+1));return (w*(2*J+1)**2).sum(),(w*(2*J+1)**2*(-1.)**(2*J)).sum()
def p(X,t):return ((2*J+1)*np.exp(-X*J*(J+1))[None,:]*np.sin(np.outer(t,2*J+1))/np.sin(t)[:,None]).sum(1)
t=np.linspace(1e-4,np.pi-1e-4,2000)
for X in(1,2,4):
    v=p(X,t);M,m=ext(X);assert v.max()<=M*(1+1e-9) and v.min()>=m*(1-1e-6) and v.argmax()==0 and v.argmin()==len(t)-1,X
for L in(2,3):
    for X0 in(.3,.5,1.,2.):
        x=[]
        for j in range(8):
            M,m=ext(X0*L**(2*j))
            if m<=1e-9:continue          # below the precision of the alternating sum
            x.append(3*np.log(M/m))
        assert all(a>b or b<1e-12 for a,b in zip(x,x[1:]));d=[a-b for a,b in zip(x,x[1:]) if a>.5]
        print('L=%d X_*=%.1f x_j:'%(L,X0),' '.join('%.3g'%y for y in x[:5]),'  c = %.3g for eps_* = 1/2'%min(d) if d else '')
y=[3*np.log(M/m) for M,m in map(ext,(1.,4.,16.))]
assert abs(y[0]-18.7)<.05 and abs(y[1]-1.21)<.005 and abs(y[2]-1.5e-4)<.05e-4,y   # values printed in the paper, L=2, X_*=1
print('x_j strictly decreasing to 0; extrema of p_X at +1 and -1')
