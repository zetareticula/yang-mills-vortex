"""checks grad and Hessian of log q for q = density of phi(X), X~e^{-V}, phi:R^3->R^2, against differentiating q directly"""
import sympy as s, numpy as np
from numpy.polynomial.hermite import hermgauss
x=s.symbols('x0:3',real=True); a=s.Rational(1,4)
phi=s.Matrix([x[0]+a*s.sin(x[2])*x[1], x[1]+a*s.cos(x[2])+a*x[0]*x[2]/2]); V=sum(t**2 for t in x)/2+s.Rational(1,20)*x[0]*x[1]*x[2]*s.exp(-x[2]**2)
J=phi.jacobian(x); Jp=J.T*(J*J.T).inv(); gV=s.Matrix([V.diff(t) for t in x])
Sc=s.Matrix([sum(Jp[i,k].diff(x[i]) for i in range(3)) for k in range(2)])-Jp.T*gV
DS=Sc.jacobian(x)*Jp; F=[s.lambdify(x,e,'numpy') for e in (phi,J,V,Sc,DS)]
z,w=np.polynomial.legendre.leggauss(160); z=z*8; w=w*8
def moments(y):                    # fibre over y: solve for (x0,x1) at each x2; coarea weight in the x2-parametrisation is 1/|det d phi/d(x0,x1)|
    m=0;ES=np.zeros(2);ESS=np.zeros((2,2));ED=np.zeros((2,2))
    for t,wt in zip(z,w):
        u=np.array(y,float)
        for _ in range(50):
            r=np.array(F[0](u[0],u[1],t),float).ravel()-y; A=np.array(F[1](u[0],u[1],t),float)[:,:2]; u=u-np.linalg.solve(A,r)
            if abs(r).max()<1e-14: break
        W=wt*np.exp(-F[2](u[0],u[1],t))/abs(np.linalg.det(np.array(F[1](u[0],u[1],t),float)[:,:2])); Sx=np.array(F[3](u[0],u[1],t),float).ravel(); D=np.array(F[4](u[0],u[1],t),float)
        m+=W;ES+=W*Sx;ESS+=W*np.outer(Sx,Sx);ED+=W*D
    return m,ES/m,ESS/m-np.outer(ES,ES)/m**2+ED/m
y=np.array([.4,-.3]); q,g,H=moments(y); e=1e-3; I=np.eye(2); L=lambda v:np.log(moments(v)[0])
gn=[(L(y+e*I[i])-L(y-e*I[i]))/(2*e) for i in range(2)]; Hn=[[(L(y+e*(I[i]+I[j]))-L(y+e*(I[i]-I[j]))-L(y-e*(I[i]-I[j]))+L(y-e*(I[i]+I[j])))/(4*e*e) for j in range(2)] for i in range(2)]
print("gradient: formula",g,"direct",np.array(gn)); print("Hessian formula\n",H,"\ndirect\n",np.array(Hn))
