# Test j(X) <= exp(-N|X|^2/12) on SU(2), SU(3) rays, inside and outside the domain max|l_j-l_k|<=2pi.
# |X|^2 = -Tr X^2 = sum l_j^2 for X = i diag(l), sum l = 0.
import numpy as np, itertools
def j(l):
    v=1.0
    for a,b in itertools.combinations(l,2):
        y=(a-b)/2; v*= (np.sin(y)/y)**2 if y!=0 else 1.0
    return v
def test(dirs,N):
    worst_in=-1e9; first_fail=None
    for d in dirs:
        d=np.array(d,float); d-=d.mean(); d/=np.linalg.norm(d)
        for t in np.linspace(1e-3,12,6000):
            l=t*d; spread=max(abs(a-b) for a,b in itertools.combinations(l,2))
            lhs=j(l); rhs=np.exp(-N*np.sum(l**2)/12)
            if spread<=2*np.pi: worst_in=max(worst_in,lhs-rhs)
            elif lhs>rhs and first_fail is None: first_fail=(tuple(np.round(d,3)),round(t,3),round(spread/np.pi,3),lhs,rhs)
    return worst_in,first_fail
print('SU(2):',test([(1,-1)],2))
rng=np.random.default_rng(0)
print('SU(3):',test([(1,-1,0),(1,1,-2),(2,-1,-1)]+[tuple(rng.normal(size=3)) for _ in range(40)],3))
