# Constants of the NONLINEAR block Poincare / coercivity theorem (w:thm:NLBP).
# Non-abelian Stokes: |hol(loop)-1| <= sum over UNSIGNED ribbon squares of |U_p-1| (no cancellation).
# Exact rational arithmetic; boundary of every signed chain re-checked.
import sys, itertools
from fractions import Fraction
from collections import defaultdict
src=open('stokes_const.py').read().split('W=defaultdict(Fraction)')[0]
exec(src)
cell=list(itertools.product(range(L),repeat=4))
def unsigned(pts):            # multiset of squares over all ribbons, without cancellation
    m=defaultdict(int)
    for u,w in zip(pts,pts[1:]):
        for k,v in ribbon(u,w).items(): m[k]+=abs(v)
    return m
def cls(k): z,i,j=k; return (tuple(c%L for c in z),i,j)
Win=defaultdict(Fraction); Wcr=defaultdict(Fraction); nloop=0
for x in cell:
    for nu in range(4):
        y=add(x,E(nu)); px=axial(x)
        if y[nu]<L:
            lp=px+axial(y)[::-1]; assert check(lp,loopchain(lp)); nloop+=1
            m=unsigned(lp); A=sum(m.values())
            for k,v in m.items(): Win[cls(k)]+=A*v
        else:
            yc=E(nu,L); py=[add(yc,q) for q in axial(tuple(a-b for a,b in zip(y,yc)))]
            nu_w=defaultdict(Fraction)
            for g in gamma(nu,(0,0,0,0)):
                lp=px+py[::-1]+g[::-1][1:]; assert check(lp,loopchain(lp)); nloop+=1
                for k,v in unsigned(lp).items(): nu_w[k]+=Fraction(v,19)
            A=sum(nu_w.values())
            for k,v in nu_w.items(): Wcr[cls(k)]+=A*v
keys=set(Win)|set(Wcr)
print(f'L={L}: loops checked {nloop}')
for N in (2,3,4):
    C2=64*N            # C=8*sqrt(N): Lipschitz branch P1=7.41<=C, trivial branch 2sqrt(N)/(1/4)
    K=max(Win[k]+C2*Wcr[k] for k in keys)
    Cnl=(3.14159265**2/4)*float(K)*2*N
    print(f'  N={N}: max_p W = {float(K):.1f};  d_G0(U,F_V)^2 <= {Cnl:.3e} * S_W(U)')
print('  (intra-cell part alone: max W_in =',float(max(Win.values())),')')

# ---- local data for the large-field corollary: A_max, support of a cell, multiplicity m
Amax_in=0; Amax_cr=Fraction(0); supp=set()
for x in cell:
    for nu in range(4):
        y=add(x,E(nu)); px=axial(x)
        if y[nu]<L:
            m=unsigned(px+axial(y)[::-1]); Amax_in=max(Amax_in,sum(m.values())); supp|=set(m)
        else:
            yc=E(nu,L); py=[add(yc,q) for q in axial(tuple(a-b for a,b in zip(y,yc)))]
            tot=Fraction(0)
            for g in gamma(nu,(0,0,0,0)):
                m=unsigned(px+py[::-1]+g[::-1][1:]); tot+=Fraction(sum(m.values()),19); supp|=set(m)
            Amax_cr=max(Amax_cr,tot)
# multiplicity: number of cell translates t (in L Z^4) with p in supp+t, max over plaquettes
cnt=defaultdict(int)
for (z,i,j) in supp:
    cnt[(tuple(c%L for c in z),i,j, )]+=0
mult=defaultdict(int)
for (z,i,j) in supp:
    mult[(tuple(c%L for c in z),i,j)]+=1
print(f'  A_in max = {Amax_in}, A_cr max = {float(Amax_cr):.2f}, |supp(cell)| = {len(supp)} plaquettes, m_* = {max(mult.values())}')

# ---- nonlinear relocation: S_c(V) = sum_P |V_P-1|^2 <= C' sum_p |U_p-1|^2 for U in the fibre over V
def nu_cross(base,nu):   # weights (avg over r, unsigned) bounding delta_e for the axis crossing link of bond (base,nu)
    x=add(base,E(nu,L-1)); y=add(base,E(nu,L)); px=[add(base,q) for q in axial(E(nu,L-1))]
    py=[y]; w=defaultdict(Fraction)
    for g in gamma(nu,base):
        lp=px+py[::-1]+g[::-1][1:]
        for k,v in unsigned(lp).items(): w[k]+=Fraction(v,19)
    return w
for N in (2,3):
    C=8*N**0.5; Wp=defaultdict(float)
    for mu in range(4):
        for nu in range(mu+1,4):
            b=[((0,0,0,0),mu),(E(mu,L),nu),(E(nu,L),mu),((0,0,0,0),nu)]
            w=defaultdict(float)
            for base,d in b:
                for k,v in nu_cross(base,d).items(): w[k]+=C*float(v)
            sq=[(0,0,0,0)]; x=(0,0,0,0)
            for d,s in ((mu,1),(nu,1),(mu,-1),(nu,-1)):
                for _ in range(L): x=add(x,E(d,s)); sq.append(x)
            for k,v in unsigned(sq).items(): w[k]+=v
            A=sum(w.values())
            for k,v in w.items(): Wp[cls(k)]+=A*v
    print(f"  N={N}: nonlinear relocation S_c(V) <= {max(Wp.values())*2*N/(2*N):.3e} * sum_p|U_p-1|^2, i.e. sum_P sigma(V_P) <= {max(Wp.values()):.3e} * S_W(U)")
