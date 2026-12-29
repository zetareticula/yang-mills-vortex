# Independent check of the certificate. Python standard library only; integers and fractions, no floating point in any decision.
# Prints PASS only if D_3(beta;2) <= 1/45 for SU(2) follows for all 0 <= beta <= 387/1000.
import json,sys,os
from fractions import Fraction as Q
from math import isqrt
c=json.load(open(sys.argv[1] if len(sys.argv)>1 else os.path.join(os.path.dirname(os.path.abspath(__file__)),'certificate.json')))
b=Q(*c['beta']);ok=True
def check(name,v):
    global ok;ok&=bool(v);print(('ok    ' if v else 'FAIL  ')+name)
def root(q,up,D=10**30): # rational bound of sqrt(q)
    n=isqrt(q.numerator*D*D//q.denominator);return Q(n+(2 if up else 0),D)
def expb(x,up,n=40):     # bounds of exp(x), 0<=x<=8
    t=s=Q(1)
    for k in range(1,n):t=t*x/k;s+=t
    return s+(2*t if up else 0) # tail < last term * sum (x/n)^k < 2*last term
# 1. geometry, rebuilt from scratch: endpoints and plaquettes of the 4^3 torus
ends=lambda l:(l//3,(l//3)-[16,4,1][l%3]*((l//3)//[16,4,1][l%3]%4)+[16,4,1][l%3]*(((l//3)//[16,4,1][l%3]+1)%4))
T,F=c['tree_links'],c['free_links'];check('63 tree links and 129 free links partition the 192 links',len(T)==63 and len(F)==129 and sorted(T+F)==list(range(192)))
seen={0};grow=True
while grow:
    grow=False
    for l in T:
        x,y=ends(l)
        if (x in seen)!=(y in seen):seen|={x,y};grow=True
check('the tree links connect all 64 sites (63 links, so a spanning tree)',len(seen)==64)
pos={l:i for i,l in enumerate(F)};nb=[[] for _ in F];count=0
for x in range(64):
    for m in range(3):
        for n in range(m):
            p=[3*x+m,3*x+n,3*ends(3*x+m)[1]+n,3*ends(3*x+n)[1]+m];count+=1
            assert len(set(p))==4
            for a in p:
                for d in p:
                    if a!=d and a in pos and d in pos:nb[pos[a]].append(pos[d])
check('192 plaquettes',count==192);check('matrix N in the file equals the rebuilt one',all(sorted(nb[i])==sorted(c['N_rows_neighbours'][i]) for i in range(129)))
# 2. (3 - beta N) y >= 1, exactly
y=[Q(v,c['y_denominator']) for v in c['y_numerators']];check('y > 0 in all 129 components',min(y)>0)
low=min(3*y[i]-b*sum(y[j] for j in nb[i]) for i in range(129));check('(3 - beta N) y >= 1 in all 129 components; smallest is 1 + %.2e'%float(low-1),low>=1)
# 3. upper bound of g = beta P det(1-uA)^{-2} / exp(24 beta^2 - 17/4 beta^4), u = beta/4
u=b/4;cos=[1,0,-1,0];G=Q(0);det=Q(1)
for i in cos:
    for j in cos:
        for k in cos:
            d=1-2*u*(i+j+k);assert d>0;G+=Q(i)/d/64;det*=d
r=(1-root(1-20*u*u,True))/(10*u);P=G-r/(1-6*u*r)            # r from below, P from above
g=b*P/(det*det*expb(24*b*b-Q(17,4)*b**4,False));g=Q(int(g*10**15)+1,10**15);q=g*g*sum(y)
print('      g <= %.7f, sum y <= %.4f, q <= %.7f'%(g,sum(y),q))
D=2*q/(1-q)                                                 # -2 log(1-q) <= 2q/(1-q)
print('      D_3 <= %.6f, 1/45 = %.6f'%(D,Q(1,45)));check('D_3 <= 1/45',D<=Q(1,45))
# 4. the recursion constant: at d = 1/45 the map gives e_3 <= 43 d^2
d=Q(1,45);e=[]
for k in range(4):
    a=2**k*d+sum(2**(t-1)*e[k-t] for t in range(1,k+1));a=Q(int(a*10**20)+1,10**20);s=expb(a,True)-1;s=Q(int(s*10**20)+1,10**20)
    x=s/(1+root(1-s*s,False));x=Q(int(x*10**20)+1,10**20);e.append(2*x*x)
print('      e_0..e_3 / d^2 <= '+', '.join('%.3f'%(v/d/d) for v in e));check('e_3 <= 43 d^2 at d = 1/45, and 43/45 < 1',e[3]<=43*d*d)
eta=(e[0]/2+e[1]/4+e[2]/8+e[3]/16)/d*Q(16,15);print('      eta <= %.4f'%eta);check('8(1+eta) <= 8.9',8*(1+eta)<=Q(89,10))
print('PASS' if ok else 'FAIL');sys.exit(not ok)
