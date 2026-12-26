# Exact integer check of (29) and (30) on random integer fields: 3R0 grad = grad 3I ..., d R0 = R0^(2) d, I(3x)=identity, straight line sum, and the plaquette count in (30).
import itertools, random
from fractions import Fraction as Fr
from exact_defs import path, sten
random.seed(1);N=3;f=3*N;rg=lambda n:itertools.product(range(n),repeat=4)
def w(z,skip):                                  # multilinear weights in the directions not in skip; base = floor in every direction
    o=[]
    for a in range(4):
        b=z[a]//3
        if a in skip:o.append([(b,Fr(1))])
        else:
            r=z[a]-3*b;o.append([(b,Fr(3-r,3))]+([(b+1,Fr(r,3))] if r else []))
    for c in itertools.product(*o):
        v=Fr(1)
        for q in c:v*=q[1]
        yield tuple(q[0]%N for q in c),v
def sh(x,a,n,s=1):x=list(x);x[a]=(x[a]+s)%n;return tuple(x)
B={(x,m):random.randint(-99,99) for x in rg(N) for m in range(4)};lam={x:random.randint(-99,99) for x in rg(N)}
R0=lambda B:{(z,m):sum(v*B[x,m] for x,v in w(z,(m,)))/3 for z in rg(f) for m in range(4)}
d=lambda B,n:{(x,a,b):B[x,a]+B[sh(x,a,n),b]-B[sh(x,b,n),a]-B[x,b] for x in rg(n) for a in range(4) for b in range(a+1,4)}
grad=lambda l,n:{(x,m):l[sh(x,m,n)]-l[x] for x in rg(n) for m in range(4)}
A=R0(B);dA=d(A,f);dB=d(B,N)
assert all(dA[z,a,b]==sum(v*dB[x,a,b] for x,v in w(z,(a,b)))/9 for (z,a,b) in dA);print("d R0 = R0^(2) d : exact")
I={z:sum(v*lam[x] for x,v in w(z,())) for z in rg(f)}
assert R0(grad(lam,N))==grad(I,f);assert all(I[tuple(3*a for a in x)]==lam[x] for x in rg(N));print("R0 grad = grad I, I(3x)=lambda(x) : exact")
mx=0;MB=max(map(abs,dB.values()))
for x in rg(N):
    for m in range(4):
        s=sum(A[tuple((3*x[a]+k*(a==m))%f for a in range(4)),m] for k in range(3));assert s==B[x,m]
        D=Fr(0)
        for r in sten(m):
            for o,i,sg in path(m,r):D+=sg*A[tuple((3*x[a]+o[a])%f for a in range(4)),i]
        D/=19;assert abs(D-B[x,m])<=Fr(30,19)*3*Fr(1,9)*MB;mx=max(mx,abs(D-B[x,m])/MB)
print("(30): sup |(D R0-1)B| / sup|dB| = %.3f <= 0.527 on this field; straight line sum exact"%float(mx))
# Explicit form of T: X = R0 B - grad mu(B) - F_B depends on the 32 links of the unit cube at c(z) and equals the same expression in the axial variables of that cube.
def psum(B,a,b):                                  # sum of B along the path from a to b, directions in increasing order
    s=0;x=list(a)
    for i in range(4):
        while x[i]<b[i]:s+=B[tuple(q%N for q in x),i];x[i]+=1
    return s
def mu(B,z):
    c=[a//3 for a in z];o=Fr(0)
    for s in itertools.product((0,1),repeat=4):
        v=Fr(1)
        for a in range(4):r=z[a]-3*c[a];v*=Fr(3-r,3) if s[a]==0 else Fr(r,3)
        if v:o+=v*psum(B,c,[c[a]+s[a] for a in range(4)])
    return o
def X(B,A,z,m):
    z2=list(z);z2[m]+=1;c=tuple(a//3 for a in z);return A[z,m]-(mu(B,tuple(z2))-mu(B,z))-(B[c,m] if z[m]%3==2 else 0)
for z in random.sample(list(rg(f)),250):
    c=tuple(a//3 for a in z)
    # axial variables of the cube at c, extended by B - grad(path sum from c) on the cube
    ax={}
    for s in itertools.product((0,1),repeat=4):
        for n in range(4):
            if s[n]==0:
                p=[c[a]+s[a] for a in range(4)];q=list(p);q[n]+=1;ax[s,n]=psum(B,c,p)+B[tuple(a%N for a in p),n]-psum(B,c,q)
    B2={k:0 for k in B}
    for (s,n),v in ax.items():B2[tuple((c[a]+s[a])%N for a in range(4)),n]=v
    for m in range(4):
        r=sum(v*B2[x,m] for x,v in w(z,(m,)))/3
        z2=list(z);z2[m]+=1
        assert X(B,A,z,m)==r-(mu(B2,tuple(z2))-mu(B2,z))-(B2[c,m] if z[m]%3==2 else 0)
assert all(mu(B,tuple(3*a for a in x))==0 for x in rg(N));print("T: function of the axial variables of the unit cube, exact (250 sites, 4 directions); mu=0 at coarse sites")
