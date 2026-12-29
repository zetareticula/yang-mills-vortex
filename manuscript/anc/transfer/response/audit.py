# independent recomputation (interval arithmetic) of the two source-dependent constants in Corollary sz:iff
from mpmath import iv, mpf
iv.dps=40
def X(a):
    c=iv.exp(a)-1;return c/(1+iv.sqrt(1-c*c))
def rec(d):
    e=[]
    for r in range(4):
        a=2**r*d+sum((2**(t-1)*e[r-t] for t in range(1,r+1)),iv.mpf(0));e.append(2*iv.log(1+X(a)**2))
    return e
hi=lambda x:float(x.b)
# (A) 43 d_{k+1} <= (43 d_k)^2 needs G(d)<=43 d^2 on (0,1/45]
d=iv.mpf(1)/45;print('G(d)/d^2 at 1/45 <=',hi(rec(d)[3]/d**2))
print('increasing in d:',all(hi(rec(iv.mpf(1)/45*k/200)[3]/(iv.mpf(1)/45*k/200)**2)<=float((rec(iv.mpf(1)/45*(k+1)/200)[3]/(iv.mpf(1)/45*(k+1)/200)**2).a)*(1+1e-12) for k in range(1,200)))
D=(iv.mpf(43)/45)**128/43;print('D_3(lambda) <=',hi(D))
# direct iteration of the recursion from 1/45, seven doublings
d=iv.mpf(1)/45
for _ in range(7):d=rec(d)[3]
print('direct iteration, 7 doublings: D_3(128 L*) <=',hi(d))
# (B) density: 1+eta with all later levels summed explicitly
def dens(d):
    s=iv.mpf(1);w=iv.mpf(1);q=d
    for _ in range(40):
        e=rec(q);s+=w*(e[0]/2+e[1]/4+e[2]/8+e[3]/16)/d;w/=16;q=e[3]
        if hi(q)<1e-300:break
    return s
for n,dd in(('at d=e^{-2.3}/43 (largest allowed)',iv.exp(iv.mpf(-23)/10)/43),('at D_3(lambda)',D)):print('1+eta',n,'<=',hi(dens(dd)))
b=64*dens(D)*D;print('log(1+x(l/2)) <=',hi(b),' x <=',hi(iv.exp(b)-1))
g=iv.log(iv.mpf(45)/43)-iv.mpf('2.2')/128;print('gap*L* >=',float(g.a),' Delta*l >=',400*float(g.a),' 2 log 180 =',hi(2*iv.log(180)))
x=iv.exp(b)-1;print('with the actual C: need Delta*l >=',hi(2*iv.log(90*x)))
print('2 log(91/90) =',hi(2*iv.log(iv.mpf(91)/90)),' 1/45 =',1/45)
