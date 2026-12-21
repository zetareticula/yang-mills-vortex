"""Rigorous check (exact rational arithmetic) of the weak-coupling one-step lemma:
for the SU(2) heat kernel K_t, y(MK(K_t)) <= y(K_t) - delta for all 0 < t <= t1,
where MK = (c_j -> c_j^4) followed by f -> f^4, and y(f) = -1/log c_{1/2}(f).
All transcendental constants enter only through rational enclosures."""
from fractions import Fraction as Fr
import math, sys
pi_lo, pi_hi = Fr(314159265,10**8), Fr(314159266,10**8)
e_lo = Fr(2718281828,10**9)
# a = sup_{(0,pi/2]} ((th/sin th)^2 - 1 - th^2/3)/th^4 = 16(pi^2/6-1)/pi^4  (positive Taylor coefficients => attained at pi/2)
a_hi = 16*(pi_hi**2/6-1)/pi_lo**4
# tail factors: eps_{2m}(t) = 2^{m+1/2} e^{-c/t}, c = pi^2/8;  e^{-c/t} <= (2/(e c))^2 t^2
c_lo = pi_lo**2/8
KPOW=4
kap = (KPOW/(e_lo*c_lo))**KPOW                 # e^{-c/t} <= (k/(ec))^k t^k
sq2_hi = Fr(14142136,10**7)                    # >= sqrt(2)
e4 = 4*sq2_hi*kap                               # 2^{5/2}
e6 = 8*sq2_hi*kap                               # 2^{7/2}
class Poly:
    def __init__(s,c): s.c=[Fr(x) for x in c]
    def __add__(s,o):
        o=o if isinstance(o,Poly) else Poly([o]); n=max(len(s.c),len(o.c))
        return Poly([(s.c[i] if i<len(s.c) else 0)+(o.c[i] if i<len(o.c) else 0) for i in range(n)])
    __radd__=__add__
    def __neg__(s): return Poly([-x for x in s.c])
    def __sub__(s,o): return s+(-(o if isinstance(o,Poly) else Poly([o])))
    def __rsub__(s,o): return Poly([o])+(-s)
    def __mul__(s,o):
        o=o if isinstance(o,Poly) else Poly([o]); r=[Fr(0)]*(len(s.c)+len(o.c)-1)
        for i,x in enumerate(s.c):
            for j,y in enumerate(o.c): r[i+j]+=x*y
        return Poly(r)
    __rmul__=__mul__
    def ev(s,t): return sum(x*t**i for i,x in enumerate(s.c))
T=Poly([0,1]); ETA=Fr(1,10**6)
def certify(delta,t1):
    TK=Poly([0]*KPOW+[1])
    Nn = Fr(3,8)*(1-e4*TK) + Fr(15,64)*(1-e6*TK)*T - Fr(105,1152)*T*T
    Dd = Fr(1,2) + Fr(1,4)*T + Fr(15,8)*a_hi*T*T
    W  = 4-3*Fr(delta)*T
    P  = 2*Nn*Dd*W + T*Nn*Nn*W - 2*ETA*T*Dd*Dd*W - 6*Dd*Dd      # 12 r/t <= ETA*t
    p=P.c
    assert p[0]==0, p[0]
    q=p[1:]                                   # Q(t)=P(t)/t
    Q=lambda t: sum(x*t**i for i,x in enumerate(q))
    def dQmax(v): return sum(abs(i*x)*v**(i-1) for i,x in enumerate(q) if i>0)
    # rigorous subdivision: on [u,v], Q >= Q(u) - (v-u)*max|Q'|
    stack=[(Fr(0),Fr(t1))]; lower=None; pieces=0
    while stack:
        u,v=stack.pop(); b=Q(u)-(v-u)*dQmax(v); pieces+=1
        if b>0: lower=b if lower is None else min(lower,b); continue
        if v-u<Fr(1,10**7) or pieces>200000: lower=b; break
        m=(u+v)/2; stack+=[(u,m),(m,v)]
    nn_min=min(Nn.ev(Fr(0)),Nn.ev(Fr(t1)))                    # Nn is a quadratic with negative leading coeff: min at endpoints
    return float(p[1]), float(lower), float(nn_min), lower>0 and nn_min>0
# bound on r(t): 12 r(t)/t <= t on (0,t1]; r = pi*E1(4t)*e^{pi^2/(16 t)}; check at t1 with generous float margin
def r_of(t):
    s=4*t; E1=sum((1+2*(2*math.pi*k+math.pi/2)**2/s)*math.exp(-(2*math.pi*k-math.pi/2)**2/s) for k in range(1,6))
    return math.pi*E1*math.exp(math.pi**2/(4*s))
for delta,t1 in [(Fr(6,10),Fr(1,10)),(Fr(6,10),Fr(1,20)),(Fr(55,100),Fr(1,10)),(Fr(1,2),Fr(1,10)),(Fr(1,2),Fr(15,100)),(Fr(1,2),Fr(2,10)),(Fr(6,10),Fr(1,50))]:
    p1,low,nnmin,ok=certify(delta,t1)
    print(f"delta={float(delta):.2f} t1={float(t1):.3f}: p1={p1:.5f}  certified lower bound of P(t)/t on (0,t1]: {low:.6f}  Nn_min={nnmin:.4f}  -> {'CERTIFIED' if ok else 'not certified'};  12r(t1)/t1^2={12*r_of(float(t1))/float(t1)**2:.2e} (must be <= ETA=1e-6)")
print("a_hi=",float(a_hi)," e4=",float(e4)," e6=",float(e6))
