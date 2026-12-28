# 19-path map: chains of the paths over Z_N. (1) independence inside one block, (2) which currents survive, (3) least length/area for i = coarse plaquette
import itertools,numpy as np
def rank(M,p):
    M=np.array(M)%p;r=0
    for c in range(M.shape[1]):
        q=[i for i in range(r,M.shape[0]) if M[i,c]]
        if not q: continue
        M[[r,q[0]]]=M[[q[0],r]];M[r]=M[r]*pow(int(M[r,c]),-1,p)%p
        for i in range(M.shape[0]):
            if i!=r and M[i,c]: M[i]=(M[i]-M[i,c]*M[r])%p
        r+=1
        if r==M.shape[0]:break
    return r
def step(ch,y,d,s):
    y=list(y)
    if s<0: y[d]-=1; k=(tuple(y),d); ch[k]=ch.get(k,0)-1
    else: k=(tuple(y),d); ch[k]=ch.get(k,0)+1; y[d]+=1
    return tuple(y)
def path(x,m,r):   # centre 3x to 3x+3m ; same order as the program
    T=[v for v in range(4) if v!=m];ch={};y=tuple(3*a for a in x)
    for z in range(3):
        if r[z]: y=step(ch,y,T[z],r[z])
    for _ in range(3): y=step(ch,y,m,1)
    for z in (2,1,0):
        if r[z]: y=step(ch,y,T[z],-r[z])
    return ch
R=[r for r in itertools.product((-1,0,1),repeat=3) if sum(map(abs,r))<=2]
assert len(R)==19
# (1) part inside block 0 of the 8 bonds at block 0
def inside(k): 
    y,d=k; z=list(y); z[d]+=1
    return all(abs(a)<=1 for a in y) and all(abs(a)<=1 for a in z)
rows=[]
for m in range(4):
    for x in ((0,0,0,0),tuple(-1 if v==m else 0 for v in range(4))):
        for r in R: rows.append({k:v for k,v in path(x,m,r).items() if inside(k)})
keys=sorted({k for c in rows for k in c}); M=[[c.get(k,0) for k in keys] for c in rows]
print('paths at a block:',len(rows),' rank mod 2,3,5:',[rank(M,p) for p in(2,3,5)])
# (2),(3): coarse plaquette (0,1): one path per bond, all 19^4 choices; least support
P=[((0,0,0,0),0,1),((1,0,0,0),1,1),((0,1,0,0),0,-1),((0,0,0,0),1,-1)]
C=[[(path(x,m,r),s) for r in R] for x,m,s in P]
idx={};
for L in C:
    for c,_ in L:
        for k in c: idx.setdefault(k,len(idx))
V=[np.array([[s*c.get(k,0) for k in idx] for c,s in L],dtype=np.int8) for L in C]
best=99;cnt=0
A=(V[0][:,None]+V[1][None]).reshape(-1,len(idx));B=(V[2][:,None]+V[3][None]).reshape(-1,len(idx))
for a in A:
    w=((a+B)!=0).sum(1);m=w.min()
    if m<best:best=m;cnt=0
    if m==best:cnt+=(w==m).sum()
print('coarse plaquette, single paths: least number of links',best,'attained',cnt,'times')
