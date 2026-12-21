from fractions import Fraction as Fr
import itertools
S=[r for r in itertools.product((-1,0,1),repeat=3) if sum(map(abs,r))<=2]; n=len(S); idx={r:i for i,r in enumerate(S)}
M=[[0]*n for _ in range(n)]
for r in S:
  i=idx[r]
  for d in range(3):
    for s in (1,-1):
      e=list(r); e[d]+=s; e=tuple(e); M[i][i]+=1
      if e in idx: M[i][idx[e]]-=1
# tangent basis: b_i = e_i - e_{n-1}, i<n-1
m=n-1
def Bcol(i): v=[0]*n; v[i]=1; v[n-1]=-1; return v
Bs=[Bcol(i) for i in range(m)]
mv=lambda A,v:[sum(A[i][j]*v[j] for j in range(n)) for i in range(n)]
dot=lambda u,v:sum(x*y for x,y in zip(u,v))
lam=4
Q=[[Fr(dot(Bs[i],mv(M,Bs[j]))-lam*dot(Bs[i],Bs[j])) for j in range(m)] for i in range(m)]
# nullspace via exact RREF
A=[row[:] for row in Q]; piv=[]; r=0
for c in range(m):
  p=next((i for i in range(r,m) if A[i][c]!=0),None)
  if p is None: continue
  A[r],A[p]=A[p],A[r]; pv=A[r][c]; A[r]=[x/pv for x in A[r]]
  for i in range(m):
    if i!=r and A[i][c]!=0:
      f=A[i][c]; A[i]=[x-f*y for x,y in zip(A[i],A[r])]
  piv.append(c); r+=1
free=[c for c in range(m) if c not in piv]
print("rank",r,"nullity",len(free))
# complement W = coordinates in piv; check Q restricted to piv coords PD via LDL
W=piv
Qw=[[Q[i][j] for j in W] for i in W]
k=len(W); L=[row[:] for row in Qw]; ok=True; pivs=[]
for c in range(k):
  if L[c][c]<=0: ok=False; break
  pivs.append(L[c][c])
  for i in range(c+1,k):
    f=L[i][c]/L[c][c]
    L[i]=[x-f*y for x,y in zip(L[i],L[c])]
print("PD on complement:",ok, "min pivot",min(pivs))
# also check unconstrained-ish: an exact eigenvector at 4?
