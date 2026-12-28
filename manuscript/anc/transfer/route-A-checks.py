import itertools,random,math,sys,io,contextlib,importlib.util
sp=importlib.util.spec_from_file_location('p','blocking-paths-check.py');P=importlib.util.module_from_spec(sp)
with contextlib.redirect_stdout(io.StringIO()): sp.loader.exec_module(P)
blk=lambda y,l:tuple((a+(l-1)//2)//l for a in y)     # centred blocks of side l
e=lambda y,d:tuple(a+(i==d) for i,a in enumerate(y))
# 1. every link of the 19 paths of b=(x,m) has both ends in the two blocks of b
bad=0
for m in range(4):
    for r in P.R:
        for (y,d) in P.path((0,0,0,0),m,r):
            for s in (y,e(y,d)): bad+= blk(s,3) not in ((0,0,0,0),e((0,0,0,0),m))
print('links of paths outside the block pair:',bad)
# 2. two steps: support of V_b at depth 2, by composing supports
sup=set()
for r in P.R:
    for (y,d) in P.path((0,0,0,0),0,r):
        for r2 in P.R:
            for (z,c) in P.path(y,d,r2): sup.add((z,c))
print('depth 2, links in support:',len(sup),' outside pair:',sum(blk(s,9) not in((0,0,0,0),(1,0,0,0)) for (z,c) in sup for s in(z,e(z,c))))
# 3. F_2(t) = composition of F: link (z,c) is shifted iff it crosses a face of a 9-block, by t of that bond; curl = (dt)_P on attached plaquettes only
random.seed(1);N=5
t={}
def T(x,m): return t.setdefault((x,m),random.randrange(N))
def F1(f,l):  # shift of links at the finer level from bond function f at coarser level
    return lambda y,d: f(blk(y,3),d) if blk(y,3)!=blk(e(y,d),3) else 0
F2=F1(F1(T,3),3); ok=0;er=0
for _ in range(60000):
    y=tuple(random.randrange(-13,14) for _ in range(4));a,b=random.sample(range(4),2)
    direct=T(blk(y,9),a) if blk(y,9)!=blk(e(y,a),9) else 0
    er+= F2(y,a)!=direct
    curl=(F2(y,a)+F2(e(y,a),b)-F2(e(y,b),a)-F2(y,b))%N
    X={blk(s,9) for s in (y,e(y,a),e(y,b),e(e(y,a),b))}
    x=blk(y,9); want=(T(x,a)+T(e(x,a),b)-T(e(x,b),a)-T(x,b))%N if len(X)==4 else 0
    er+= curl!=want; ok+=len(X)==4
print('two-step shift: errors',er,'; attached plaquettes hit',ok)
# 4. joint law (t,Gamma): exact enumeration on random models with 5 Z_2 variables, 6 sets
w=0
for _ in range(200):
    sets=[tuple(random.sample(range(5),random.choice((2,3)))) for _ in range(6)]
    Phi=[{k:random.random()*2 for k in itertools.product((0,1),repeat=len(s))} for s in sets]
    osc=[max(f.values())-min(f.values()) for f in Phi];pr=[1-math.exp(-o) for o in osc]
    tot=0;A=random.sample(range(6),3);hit=0
    for c in itertools.product((0,1),repeat=5):
        v=[max(f.values())-f[tuple(c[i] for i in s)] for f,s in zip(Phi,sets)]
        W=math.exp(sum(v));tot+=W
        h=W
        for i in A:h*=1-math.exp(-v[i])
        hit+=h
    w=max(w,hit/tot/math.prod(pr[i] for i in A))
print('max P(A in Gamma)/prod p over 200 models:',round(w,4))
# 5. crossings: any R consecutive links cross at least floor(R/l) faces
print('crossing count ok:',all(sum((s+i+(l-1)//2)//l!=(s+i+1+(l-1)//2)//l for i in range(R))>=R//l for l in(3,9) for s in range(l) for R in range(1,60)))
