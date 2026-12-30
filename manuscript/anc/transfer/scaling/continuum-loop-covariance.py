"""Leading (free-field) covariance of two parallel square loops in the continuum R^4.
G = oint oint dx.dy/(4 pi^2 |x-y|^2), side 1, distance t in direction 0. Two ways:
 (1) position space, (2) one-photon spectral formula. Then the two-photon energy law."""
import numpy as np, math
from numpy.polynomial.legendre import leggauss
def G_pos(t,n=80):
    # parallel sides only: distance t (same side) and sqrt(t^2+1) (opposite, sign -)
    x,w=leggauss(n);u=(x+1)/2;w=w/2          # overlap density 2(1-u), u=|x-y|
    f=lambda d2:np.sum(w*2*(1-u)/(u*u+d2))
    return 4*(f(t*t)-f(t*t+1))/(4*math.pi**2)
def G_spec(t,nr=400,na=200):
    # flux B(p)=j-hat/|p_perp|..: int d^3p/((2pi)^3 2|p|) e^{-t|p|}(p1^2+p2^2) S(p1)^2 S(p2)^2
    r,wr=np.polynomial.laguerre.laggauss(60)
    r=r/t;wr=wr/t
    c,wc=leggauss(na);ph=(np.arange(na)+.5)*2*math.pi/na
    C,P=np.meshgrid(c,ph,indexing='ij');s=np.sqrt(1-C**2)
    tot=0
    sinc=lambda z:np.sinc(z/(2*math.pi))
    for ri,wi in zip(r,wr):
        p1=ri*s*np.cos(P);p2=ri*s*np.sin(P)
        v=(p1**2+p2**2)*sinc(p1)**2*sinc(p2)**2
        tot+=wi*ri/2*np.sum(wc[:,None]*v)*(2*math.pi/na)
    return tot/(2*math.pi)**3
print("t    G(position)   G(spectral)   G/(1/(pi^2 t^4))")
for t in (1,2,3,4,8):
    a=G_pos(t);b=G_spec(t);print(t,"%.10e %.10e %.5f"%(a,b,a*math.pi**2*t**4))
for N in (2,3):
    c=(N*N-1)/(8*N*N)
    print("SU(%d): c_N=%.6f, Cov/g^4 at t=2: %.4e, t=4: %.4e"%(N,c,c*G_pos(2)**2,c*G_pos(4)**2))
# covariance formula by Monte Carlo: Phi_2=-(g^2/2N) Tr X^2, X=sum_a X_a T_a, Tr TaTb=1/2
rng=np.random.default_rng(1);N=3;D=N*N-1;rho=.6;n=2000000
X=rng.standard_normal((n,D));Y=rho*X+math.sqrt(1-rho**2)*rng.standard_normal((n,D))
q=lambda Z:-(1/(4*N))*np.sum(Z*Z,1)
print("MC cov %.5f exact %.5f"%(np.cov(q(X),q(Y))[0,1],(N*N-1)/(8*N*N)*rho**2))
# dipole: share of the free mass below energy m: P(Gamma(8)<=mt)
P=lambda x:1-math.exp(-x)*sum(x**j/math.factorial(j) for j in range(8))
for x in (.1,.5,1,2):print("m t=%.1f share below m: %.3e  bound (mt)^8/8!: %.3e"%(x,P(x),x**8/math.factorial(8)))
