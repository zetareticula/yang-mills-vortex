"""Tests, not proofs. (1) slab two-point bound |E s_x s_y| <= 2 e^{-mR}/(1-alpha) for the Z_2 slab model on a
4x4 torus with random bond signs (frozen horizontal links), exact sum. (2) single-loop lower bound for SU(2).
(3) free-boundary covariance fails for a term on a ring without its filling (N=2)."""
import numpy as np, itertools, math
rng=np.random.default_rng(1); L=4; n=L*L
S=np.array(list(itertools.product([1,-1],repeat=n)),dtype=np.int8)
idx=lambda x,y:(x%L)*L+y%L
worst=0
for b in (0.02,0.05,0.1,0.15,0.2,0.24):
    for _ in range(4):
        E=np.zeros(len(S))
        for x in range(L):
            for y in range(L):
                for d in ((1,0),(0,1)): E+=b*rng.choice([1,-1])*S[:,idx(x,y)]*S[:,idx(x+d[0],y+d[1])]
        w=np.exp(E); w/=w.sum(); a0=4*math.tanh(b)
        assert a0<1
        for x in range(L):
            for y in range(L):
                R=max(min(x,L-x),min(y,L-y))
                if R==0: continue
                g=abs((w*S[:,0]*S[:,idx(x,y)]).sum())
                B=min(2*math.exp(-m*R)/(1-a0*math.exp(m)) for m in np.linspace(0,-math.log(a0)*.999,200))
                worst=max(worst,g/B)
print('slab bound: worst ratio value/bound',worst)
th=np.linspace(0,np.pi,20001); W=np.cos(th); h=2/np.pi*np.sin(th)**2
for e in (.5,.1,.01): 
    z=np.trapezoid(h*np.exp(e*W),th); print('SU2 loop',e,np.trapezoid(h*W*np.exp(e*W),th)/z,'>=',e/4*math.exp(-2*e))
I=lambda x: math.log(np.trapezoid(h*np.exp(x*W),th)); print('ring term: Phi(J)-Phi(-J) =',I(.3+.2)-I(.3-.2),'(nonzero: (P2) fails without (Z))')
