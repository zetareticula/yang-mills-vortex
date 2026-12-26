"""Block tree gauge: forest inside each centred block X+{-1,0,1}^4, rooted at the coarse site, directions in order 1,2,3,4.
Checks: private middle links = inter-block links on the 19 lines; forest avoids them; reduced DPhi DPhi^* and reduced fibre stiffness."""
import sys; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','fibre')); from fib import *
c=lambda t:t%3
tree=set(); depth={}
for r in itertools.product((-1,0,1),repeat=4):
    if not any(r): continue
    nu=max(i for i in range(4) if r[i]); q=list(r)
    if r[nu]==1: q[nu]=0
    tree.add((tuple(map(c,q)),nu)); depth[r]=sum(map(abs,r))
print("forest links per cell",len(tree),"; inter-block links in forest:",sum(1 for x,n in tree if x[n]==1))
mid=set()
for mu in range(4):
    for o in S:
        y=[0]*4; T=[n for n in range(4) if n!=mu]
        for i in range(3): y[T[i]]=o[i]
        y[mu]=1; mid.add((tuple(map(c,y)),mu))
print("middle links per cell",len(mid),"all inter-block:",all(x[m]==1 for x,m in mid))
anc=lambda r:[tuple(r[:i+1])+(0,)*(3-i) for i in range(4) if r[i]]
load={}
for r in depth:
    for a in anc(r): load[a]=load.get(a,0)+depth[r]
print("max load",max(load.values()))
keep=np.array([i for i in range(324) if (X3[i//4],i%4) not in tree]); print("remaining links per cell",len(keep))
def red(P):
    d,G,C=ops(P); d=d[:,keep]; C=C[:,keep]; g=np.linalg.eigvalsh(C@C.conj().T); N=sl.null_space(C); return g[0],g[-1],np.linalg.eigvalsh(N.conj().T@d.conj().T@d@N)[0]
rng=np.random.default_rng(2); Ps=[np.pi*np.array(k) for k in itertools.product((0,1),repeat=4)]+[2*np.pi/3*np.array(k) for k in itertools.product((0,1),repeat=4)]+list(rng.uniform(-np.pi,np.pi,(300,4)))
v=np.array([red(P) for P in Ps]); print("reduced G: min",v[:,0].min()," (1/19=%.4f)"%(1/19),"max",v[:,1].max(),"; reduced stiffness min",v[:,2].min(),"at",np.round(Ps[v[:,2].argmin()],2)," proved bound",.5/37**2)
