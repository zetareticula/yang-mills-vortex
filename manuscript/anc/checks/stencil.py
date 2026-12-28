"""Geometry of the 19-path stencil on Z^4 (infinite lattice), shared by the checks. Links are (site, direction)."""
import itertools
def offsets(mu):
    out=[]
    for r in itertools.product((-1,0,1),repeat=3):
        if sum(map(abs,r))<=2:
            v=[0]*4
            for nu,c in zip([d for d in range(4) if d!=mu],r): v[nu]=c
            out.append(tuple(v))
    return out
def step(x,d,s): y=list(x); y[d]+=s; return tuple(y)
def add(x,y): return tuple(a+b for a,b in zip(x,y))
def path(mu,r,L,x=(0,0,0,0)):
    """signed links of gamma_{b,r}, b=(x, x+L e_mu); transverse steps in increasing order, back in decreasing order"""
    out=[]
    def go(d,s):
        nonlocal x
        if s>0: out.append((x,d,1)); x=step(x,d,1)
        else: x=step(x,d,-1); out.append((x,d,-1))
    t=[d for d in range(4) if r[d]]
    for d in t: go(d,r[d])
    for _ in range(L): go(mu,1)
    for d in reversed(t): go(d,-r[d])
    return out
def line_link(mu,r,k,x=(0,0,0,0)): return (step(add(x,r),mu,k),mu)
def plaq_links(p):
    x,a,b=p; return [(x,a,1),(step(x,a,1),b,1),(step(x,b,1),a,-1),(x,b,-1)]
def strip(mu,r,nu,s,L,x=(0,0,0,0)):
    y=add(x,r); y=y if s>0 else step(y,nu,-1)
    return [(step(y,mu,k),min(mu,nu),max(mu,nu)) for k in range(L)]
def tube(mu,L,x=(0,0,0,0)):
    """the 18 strips of T_b"""
    T=[]; tr=[d for d in range(4) if d!=mu]; e=lambda d,s:tuple(s if i==d else 0 for i in range(4))
    for nu in tr:
        for s in(1,-1):
            T.append(strip(mu,(0,0,0,0),nu,s,L,x))
            for rho in tr:
                if rho>nu:
                    for t in(1,-1): T.append(strip(mu,e(nu,s),rho,t,L,x))
    return T
def mod(x,L): return tuple(c%L for c in x)
