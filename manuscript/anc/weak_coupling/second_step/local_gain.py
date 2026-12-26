# Local form of Theorem 5.211(iv): exact weights n_P(p), support, row and column sums; independent of nl_const.py.
import itertools, math, random
from fractions import Fraction as F
from collections import defaultdict
from exact_defs import path, sten
import numpy as np
add=lambda x,m,s=1:tuple(x[a]+s*(a==m) for a in range(4))
def steps_of(mu,r):                                    # vertices of gamma_{b,r}, base at 0
    v=[(0,)*4]
    for o,i,s in path(mu,r):v.append(add(v[-1],i,s))
    return v
def cone(vs):                                          # signed list of squares (x,a,b), a<b, of the cone of a closed vertex loop from 0, axial paths in order 0,1,2,3
    out=[]
    for v,w in zip(vs,vs[1:]):
        nu=[a for a in range(4) if v[a]!=w[a]][0];s=w[nu]-v[nu];lo=min(v[nu],w[nu])
        for j in range(nu+1,4):
            sj=1 if v[j]>0 else -1
            for k in range(abs(v[j])):
                x=[0]*4
                for a in range(j):x[a]=v[a]
                x[nu]=lo;x[j]=k if sj>0 else -k-1
                out.append(((tuple(x),nu,j),-s*sj))     # orientation: boundary of (x,a,b)= x,a + (x+a),b - (x+b),a - x,b
    return out
def bd(sq):
    d=defaultdict(int)
    for (x,a,b),s in sq:d[x,a]+=s;d[add(x,a),b]+=s;d[add(x,b),a]-=s;d[x,b]-=s
    return {k:v for k,v in d.items() if v}
def lk(vs):
    d=defaultdict(int)
    for v,w in zip(vs,vs[1:]):
        nu=[a for a in range(4) if v[a]!=w[a]][0]
        if w[nu]>v[nu]:d[v,nu]+=1
        else:d[w,nu]-=1
    return {k:v for k,v in d.items() if v}
nloop=0;nu={}                                          # nu[mu] : r-average of the counts for the central crossing link e_b, b=(0,mu)
loops=[]
for mu in range(4):
    c=defaultdict(F);strt=[tuple(k*(a==mu) for a in range(4)) for k in range(4)]
    for r in sten(mu):
        g=steps_of(mu,r);l=strt+g[::-1][1:];sq=cone(l);assert bd(sq)==lk(l);nloop+=1;loops.append((l,sq))
        for p,s in sq:c[p]+=F(1,19)
    nu[mu]=dict(c)
sh=lambda p,t:(tuple(p[0][a]+t[a] for a in range(4)),p[1],p[2])
E=[tuple(3*(a==m) for a in range(4)) for m in range(4)]
nP={}                                                  # P=(0;mu<nu): pair (coefficient of 8 sqrt N, coefficient of 1)
for m in range(4):
    for n in range(m+1,4):
        c=defaultdict(lambda:[F(0),F(0)])
        for t,d in (((0,)*4,m),(E[m],n),(E[n],m),((0,)*4,n)):
            for p,v in nu[d].items():c[sh(p,t)][0]+=v
        l=[(0,)*4]
        for d,s in ((m,1),(n,1),(m,-1),(n,-1)):
            for k in range(3):l.append(add(l[-1],d,s))
        sq=cone(l);assert bd(sq)==lk(l);loops.append((l,sq))
        for p,s in sq:c[p][1]+=1
        nP[m,n]=dict(c)
print("boundary(chain)=loop for",nloop,"bond loops and 6 squares; squares per central square:",{k:sum(int(v[1]) for v in c.values()) for k,c in nP.items()})
print("sum_p nu_e(p) for the central links:",[float(sum(c.values())) for c in nu.values()])
far=0
for (m,n),c in nP.items():
    cor=[(0,)*4,tuple(int(a==m) for a in range(4)),tuple(int(a==n) for a in range(4)),tuple(int(a in(m,n)) for a in range(4))]
    for (x,a,b) in c:
        for i in (0,1):
            for j in (0,1):
                y=add(add(x,a,i),b,j);cell=tuple(q//3 for q in y);far=max(far,min(max(abs(cell[q]-k[q]) for q in range(4)) for k in cor))
print("largest cell distance from a vertex of p in the support to the corners of P:",far)
for N in (2,3,4,12):
    w=8*math.sqrt(N);A={k:sum(w*float(v[0])+float(v[1]) for v in c.values()) for k,c in nP.items()};col=defaultdict(float);cl2=defaultdict(float)
    for k,c in nP.items():
        for (x,a,b),v in c.items():                    # column sum over all translates of P: p modulo the coarse lattice
            z=(tuple(q%3 for q in x),a,b);h=w*float(v[0])+float(v[1]);col[z]+=A[k]*h;cl2[z]+=h
    print("N=%d: row sums up to %.1f, column sums up to %.1f, C'_N = max_p sum_P A_P n_P(p) = %.4g"%(N,max(A.values()),max(cl2.values()),max(col.values())))
# numerical test of the ordered Stokes bound (counts) on random SU(2) fields of any size
from nltest import mul, inv, exp
rng=np.random.default_rng(1);worst=0
for eps in (.02,.3,3.):
    for l,sq in [q for q in loops if q[1]]:
        U={}
        def u(x,m):
            if (x,m) not in U:U[x,m]=exp(eps*rng.normal(size=3))
            return U[x,m]
        h=np.array([1.,0,0,0])
        for v,z in zip(l,l[1:]):
            k=[a for a in range(4) if v[a]!=z[a]][0];h=mul(h,u(v,k) if z[k]>v[k] else inv(u(z,k)))
        d=lambda q:np.linalg.norm(q-np.array([1.,0,0,0]))
        S=sum(d(mul(mul(u(x,a),u(add(x,a),b)),inv(mul(u(x,b),u(add(x,b),a))))) for (x,a,b),s in sq);worst=max(worst,d(h)/S)
print("ordered Stokes bound on random SU(2) fields: max |hol-1| / sum = %.3f <= 1"%worst)
# Reproduce the manuscript's value (nl_const.py cones the loops of all four bonds from one corner of P)
def cn(vs):
    return cone(vs)
for N in (2,3):
    w=8*math.sqrt(N);col=defaultdict(float)
    for m in range(4):
        for n in range(m+1,4):
            c=defaultdict(float)
            for t,d in (((0,)*4,m),(E[m],n),(E[n],m),((0,)*4,n)):
                for r in sten(d):
                    l=[tuple(k*(a==d)+t[a] for a in range(4)) for k in range(4)]+[tuple(q[a]+t[a] for a in range(4)) for q in steps_of(d,r)[::-1][1:]]
                    for p,s in cn(l):c[p]+=w/19
            for p,v in nP[m,n].items():c[p]+=float(v[1])
            A=sum(c.values())
            for (x,a,b),v in c.items():col[tuple(q%3 for q in x),a,b]+=A*v
    print("N=%d: same computation with one common cone point: %.4g (manuscript: 3.19e4, 4.76e4)"%(N,max(col.values())))
