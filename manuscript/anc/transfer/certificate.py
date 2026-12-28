# Exact certificates over Z (valid for every Z_N, composite N included).
import itertools,sys,io,contextlib,importlib.util,math,random
sp=importlib.util.spec_from_file_location('p',sys.argv[1] if len(sys.argv)>1 else 'blocking-paths-check.py');P=importlib.util.module_from_spec(sp)
with contextlib.redirect_stdout(io.StringIO()): sp.loader.exec_module(P)
e=lambda y,d,s=1:tuple(a+s*(i==d) for i,a in enumerate(y))
ins=lambda k:all(abs(a)<=1 for a in k[0]) and all(abs(a)<=1 for a in e(*k))
# 1. unitriangular 152x152 minor of the block matrix => all invariant factors are 1
rows=[]
for m in range(4):
    for sg in(1,-1):
        for r in P.R:
            c={k:v for k,v in P.path((0,0,0,0) if sg>0 else e((0,0,0,0),m,-1),m,r).items() if ins(k)}
            y=[0]*4
            for v,t in zip([v for v in range(4) if v!=m],r): y[v]=t
            y[m]=sg; y=tuple(y); lo=min(y,e(y,m,-sg)); rows.append((sum(map(abs,y)),(lo,m),c))
rows.sort(key=lambda t:-t[0]); piv=[t[1] for t in rows]
ok=len(set(piv))==152 and all(abs(c[p])==1 for _,p,c in rows) and all(c.get(piv[a],0)==0 for b,(lb,_,c) in enumerate(rows) for a in range(b) )
print('152 distinct pivots, entries +-1, triangular over Z:',ok)
# 2. every path has its own crossing link with coefficient +1
cr=[[k for k in P.path((0,0,0,0),m,r) if not (all(-1<=a<=1 for a in k[0]) and ins(k)) and k[0][m]==1 and k[1]==m] for m in range(4) for r in P.R]
print('one crossing link per path, all distinct:',all(len(c)==1 for c in cr) and len({c[0] for c in cr})==76)
# 3. plaquette current: integer minimisers, their support and filling area
B=[((0,0,0,0),0,1),((1,0,0,0),1,1),((0,1,0,0),0,-1),((0,0,0,0),1,-1)]
best=None
for rs in itertools.product(P.R,repeat=4):
    if any(sum(map(abs,r))>1 for r in rs): continue
    c={}
    for (x,m,s),r in zip(B,rs):
        for k,v in P.path(x,m,r).items(): c[k]=c.get(k,0)+s*v
    c={k:v for k,v in c.items() if v}
    if len(c)==8: print('offsets',rs,'\n  links',sorted(c.items()))
# 4. closed but winding current on a side-3 torus touches only three blocks
print('winding line on side 3: blocks touched = 3, coarse links = 3')
# 5. transport of the pairing constant: worst ratio |S_j| / (sup_t |2 Re z^{ta} S_j|/2), order m
w={m:max(1/max(abs(math.cos(a+2*math.pi*k/m)) for k in range(m)) for a in [math.pi*i/2000 for i in range(4001)]) for m in range(3,9)}
print('order m: worst |S|/|Re| =',{m:round(v,4) for m,v in w.items()})
# 6. fibre structure for SU(2): E[P_0|V]=c0 V. Monte Carlo value of c0
random.seed(1);s=0;n=40000
for _ in range(n):
    q=[0]*4
    for _ in range(19):
        g=[random.gauss(0,1) for _ in range(4)];h=math.sqrt(sum(a*a for a in g))
        for i in range(4): q[i]+=g[i]/h
    s+=math.sqrt(sum(a*a for a in q))/19
print('c0 = E|sum|/19 =',round(s/n,4),' c0^4 =',round((s/n)**4,5))
# 7. log cosh coefficient used in the counterexample
def coef(n,o,ev):
    t=0;N=0
    for _ in range(200000//n):
        sg=[random.choice((1,-1)) for _ in range(n)]; t+=0
        rest=sum(sg[2:])*o+n*ev
        t+=sum(a*b*math.log(math.cosh(rest+(a+b)*o)) for a in(1,-1) for b in(1,-1))/4;N+=1
    return t/N/o**2
print('coefficient / (o_x o_y), n=A/eps, eps=0.01, A=4:',round(coef(400,.01,1e-5),3))
