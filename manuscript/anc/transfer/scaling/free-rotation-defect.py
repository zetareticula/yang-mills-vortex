"""Section 20.76: the a^2 term of <F_B(x)F_B(0)> for the free lattice gauge field, exact algebra and a
numerical check against the lattice Green function."""
import sympy as sp, numpy as np
from scipy.special import ive
from scipy.integrate import quad
X=sp.symbols('x1:5',real=True);r2=sum(x**2 for x in X)
G0=1/(4*sp.pi**2*r2);L=sp.log(r2)
G1=-sum(sp.diff(L,x,4) for x in X)/(192*sp.pi**2)
print('G1 - closed form =',sp.simplify(G1-(sum(x**4 for x in X)-r2**2/2)/(2*sp.pi**2*r2**4)))
def corr(B,pt):
    """returns (a^0,a^2) coefficients; B antisymmetric; k^_n k^_r = k_n k_r(1-a^2(k_n^2+k_r^2)/24)"""
    c0=c2=0
    for n in range(4):
        for r in range(4):
            s=sum(B[n][m]*B[r][m] for m in range(4))
            if s==0: continue
            c0+=-s*sp.diff(G0,X[n],X[r])
            c2+=-s*sp.diff(G1,X[n],X[r])-sp.Rational(1,24)*s*(sp.diff(G0,X[n],3,X[r])+sp.diff(G0,X[n],X[r],3))
    v=dict(zip(X,pt));return sp.simplify(c0.subs(v)),sp.simplify(c2.subs(v))
def biv(u,v): return [[sp.Rational(u[i])*v[j]-sp.Rational(v[i])*u[j] for j in range(4)] for i in range(4)]
q=sp.Rational;e=lambda i:[q(int(j==i)) for j in range(4)]
R=[[q(3,5),q(-4,5),0,0],[q(4,5),q(3,5),0,0],[0,0,q(3,5),q(-4,5)],[0,0,q(4,5),q(3,5)]]
ap=lambda v:[sum(R[i][j]*v[j] for j in range(4)) for i in range(4)]
for name,u,v,x in [('B=e1^e3, x=e1',e(0),e(2),e(0)),('B=e1^e3, x=e2',e(0),e(2),e(1)),('B=e1^e2, x=e1',e(0),e(1),e(0)),('B=e1^e2, x=e3',e(0),e(1),e(2))]:
    a=corr(biv(u,v),x);b=corr(biv(ap(u),ap(v)),ap(x))
    print(name,' a^0:',a[0],'turned',b[0],' a^2:',a[1],'turned',b[1],' defect A0 =',sp.simplify(a[1]-b[1]))
tr=[corr(biv(e(i),e(j)),[q(1),q(1,2),q(1,3),q(2)]) for i in range(4) for j in range(i+1,4)]
print('full trace, a^0 and a^2 at x!=0:',sp.simplify(sum(t[0] for t in tr)),sp.simplify(sum(t[1] for t in tr)))
def G(x):
    f=lambda t:np.prod([ive(abs(n),2*t) for n in x]);return quad(f,0,60,limit=900,epsabs=1e-17,epsrel=1e-13)[0]+quad(f,60,np.inf,limit=900,epsabs=1e-18)[0]
def lat(d):  # <F_13(d e1)F_13(0)> = -(D1^2+D3^2)G
    x=lambda a,c:G((d+a,0,c,0));return -(x(1,0)+x(-1,0)-2*x(0,0)+2*x(0,1)-2*x(0,0))
c0,c2=[float(t) for t in corr(biv(e(0),e(2)),e(0))]
for d in(6,10,14,20): print('d=%d  (lattice - continuum) d^6 = %.4f   predicted %.4f'%(d,(lat(d)-c0/d**4)*d**6,c2))
