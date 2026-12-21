# Exact (integer) computation of the constant c_L in the block Poincare inequality
#   |X|^2 <= c_L |dX|^2   for X in ker DQ in cell-axial gauge  (Theorem w:thm:BP).
# For every fine link e of a cell we build the closed loops of the proof, an explicit integer 2-chain
# (cone over the cell base point by axial ribbons), CHECK d(chain)=loop exactly, and accumulate
# W(p) = sum_e avg_r |S_{e,r}|_1 |coef_{e,r}(p)|  over plaquette classes p mod L.  c_L = max_p W(p).
import itertools, sys
from fractions import Fraction
from collections import defaultdict
L=int(sys.argv[1]) if len(sys.argv)>1 else 3
def E(m,s=1): v=[0]*4; v[m]=s; return tuple(v)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def axial(v):  # vertex list of axial path from 0 to v (coords 0,1,2,3 in order)
    pts=[(0,0,0,0)]; x=[0,0,0,0]
    for j in range(4):
        s=1 if v[j]>0 else -1
        for _ in range(abs(v[j])): x[j]+=s; pts.append(tuple(x))
    return pts
def edge(u,w):  # oriented unit edge u->w as (base, dir, sign)
    d=[i for i in range(4) if u[i]!=w[i]]; assert len(d)==1; j=d[0]
    return (u,j,1) if w[j]>u[j] else (w,j,-1)
def chain1(pts):
    c=defaultdict(int)
    for u,w in zip(pts,pts[1:]):
        b,j,s=edge(u,w); c[(b,j)]+=s
    return c
def square(z,a,sa,b,sb):  # oriented unit square z ->a-> ->b-> ... returns (plaquette key, sign)
    z0=list(z)
    if sa<0: z0[a]-=1
    if sb<0: z0[b]-=1
    i,j=min(a,b),max(a,b); sign=sa*sb*(1 if a<b else -1)
    return (tuple(z0),i,j),sign
def bd(ch):  # boundary of 2-chain
    c=defaultdict(int)
    for (z,i,j),k in ch.items():
        c[(z,i)]+=k; c[(add(z,E(i)),j)]+=k; c[(add(z,E(j)),i)]-=k; c[(z,j)]-=k
    return c
def ribbon(u,w):  # chain with boundary = axial(u) + [u->w] - axial(w)
    ch=defaultdict(int); cur=list(u)
    # build by walking u back to 0 along its axial path while moving the rung
    pu=axial(u); pw=axial(w)
    # loop = pu + (u->w) + reverse(pw); fill by comparing tracks: generic rung-sweep
    nu=[i for i in range(4) if u[i]!=w[i]][0]; s=w[nu]-u[nu]
    # points of pu after coordinate nu is completed: indices where coordinates<=nu already final
    k=sum(abs(u[j]) for j in range(nu+1))
    track=pu[k:]   # from u' to u, moving only in coords > nu
    for a,b in zip(track,track[1:]):
        j=[i for i in range(4) if a[i]!=b[i]][0]; t=b[j]-a[j]
        key,sg=square(a,j,t,nu,s); ch[key]+=sg
    return ch
def loopchain(pts):
    ch=defaultdict(int)
    for u,w in zip(pts,pts[1:]):
        for k,v in ribbon(u,w).items(): ch[k]+=v
    return {k:v for k,v in ch.items() if v}
def check(pts,ch):
    a=chain1(pts); b=bd(ch)
    keys=set(a)|set(b); return all(a.get(k,0)==b.get(k,0) for k in keys)
def gamma(mu,x0):
    tr=[n for n in range(4) if n!=mu]; out=[]
    for r in itertools.product((-1,0,1),repeat=3):
        if sum(map(abs,r))>2: continue
        mv=[(tr[i],r[i]) for i in range(3) if r[i]!=0]; x=x0; pts=[x]
        for m,s in mv: x=add(x,E(m,s)); pts.append(x)
        for _ in range(L): x=add(x,E(mu)); pts.append(x)
        for m,s in reversed(mv): x=add(x,E(m,-s)); pts.append(x)
        out.append(pts)
    return out
W=defaultdict(Fraction); Amax=0; nloops=0
cell=list(itertools.product(range(L),repeat=4))
for x in cell:
    for nu in range(4):
        y=add(x,E(nu))
        px=axial(x)
        if y[nu]<L:
            loops=[px+axial(y)[::-1]]
        else:   # crosses into cell x_c + L e_nu ; close with each of the 19 paths of that coarse bond, reversed
            yc=E(nu,L); py=[add(yc,q) for q in axial(tuple(a-b for a,b in zip(y,yc)))]
            loops=[px+py[::-1]+g[::-1][1:] for g in gamma(nu,(0,0,0,0))]
        for lp in loops:
            assert lp[0]==lp[-1]==(0,0,0,0)
            ch=loopchain(lp); assert check(lp,ch),'Stokes check failed'; nloops+=1
            A=sum(abs(v) for v in ch.values()); Amax=max(Amax,A)
            for (z,i,j),v in ch.items():
                W[(tuple(c%L for c in z),i,j)]+=Fraction(A*abs(v),len(loops))
cL=max(W.values())
print(f'L={L}: loops checked {nloops}, max surface |S|_1={Amax}, c_L = {cL} = {float(cL):.1f}; BP gap >= {1/float(cL):.3e}')

# ---- sharper constant: Cauchy-Schwarz on the r-averaged chain (cone construction is linear in the loop)
def avgchain(loops):
    ch=defaultdict(Fraction)
    for lp in loops:
        c0=loopchain(lp); assert check(lp,c0)
        for k,v in c0.items(): ch[k]+=Fraction(v,len(loops))
    return {k:v for k,v in ch.items() if v}
W2=defaultdict(Fraction)
for x in cell:
    for nu in range(4):
        y=add(x,E(nu)); px=axial(x)
        if y[nu]<L: loops=[px+axial(y)[::-1]]
        else:
            yc=E(nu,L); py=[add(yc,q) for q in axial(tuple(a-b for a,b in zip(y,yc)))]
            loops=[px+py[::-1]+g[::-1][1:] for g in gamma(nu,(0,0,0,0))]
        ch=avgchain(loops); A=sum(abs(v) for v in ch.values())
        for (z,i,j),v in ch.items(): W2[(tuple(c%L for c in z),i,j)]+=A*abs(v)
cL2=max(W2.values()); print(f'   averaged-chain constant c_L = {float(cL2):.2f}; BP gap >= {1/float(cL2):.3e}')
# ---- coarse lower bound: |d_c c|^2 <= c'_L |dX|^2 whenever DQ X = c
Wc=defaultdict(Fraction)
for mu in range(4):
    for nu in range(mu+1,4):
        g1=gamma(mu,(0,0,0,0)); g2=gamma(nu,E(mu,L)); g3=gamma(mu,E(nu,L)); g4=gamma(nu,(0,0,0,0))
        loops=[]
        # averaged loop chain = avg g1 + avg g2 - avg g3 - avg g4 ; realize as average over aligned r-tuples
        for a,b,c,d in zip(g1,g2,g3,g4): loops.append(a+b[1:]+c[::-1][1:]+d[::-1][1:])
        # zip-average is NOT the full 19^4 average, but the cone chain is linear, so averaging each
        # path separately gives the same averaged chain:
        ch=avgchain(loops); A=sum(abs(v) for v in ch.values())
        for (z,i,j),v in ch.items(): Wc[(tuple(cc%L for cc in z),i,j)]+=A*abs(v)
print(f'   coarse curl bound c\'_L = {float(max(Wc.values())):.2f}')

# ---- Dirichlet Poincare for gauge parameters vanishing at coarse sites: |w|^2 <= c_D |dw|^2
WD=defaultdict(int)
for x in cell:
    px=axial(x); n=len(px)-1
    for u,w in zip(px,px[1:]):
        b,j,sg=edge(u,w); WD[(tuple(c%L for c in b),j)]+=n
print('   c_D (axial-path Poincare, w=0 at coarse sites) =',max(WD.values()),'; lambda_D >=',1/max(WD.values()))
