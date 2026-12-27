# (1) Q(F(t)U)=t Q(U) for ARBITRARY t in Z_2^{links} (not only closed), SU(2), fine 9^4 -> 3^4, on random U; also two steps 9^4->3^4->1 not used.
# (2) delta F(t) is carried by exactly 9 fine plaquettes per coarse plaquette with delta t != 0.
import numpy as np, itertools
rng=np.random.default_rng(0); L=9;l=3
def mul(x,y):
    a,b,c,d=np.moveaxis(x,-1,0);e,f,g,h=np.moveaxis(y,-1,0)
    return np.stack([a*e-b*f-c*g-d*h,a*f+b*e+c*h-d*g,a*g+c*e+d*f-b*h,a*h+d*e+b*g-c*f],-1)
U=rng.normal(size=(L,)*4+(4,4)); U/=np.linalg.norm(U,axis=-1,keepdims=True); inv=np.array([1,-1,-1,-1])
def Q(U):
    V=np.zeros((l,)*4+(4,4))
    for x in itertools.product(range(l),repeat=4):
        for m in range(4):
            T=[n for n in range(4) if n!=m]; s=0
            for r in itertools.product((-1,0,1),repeat=3):
                if sum(map(abs,r))>2: continue
                y=[3*a for a in x]; g=np.array([1.,0,0,0])
                st=[(T[i],r[i]) for i in range(3) if r[i]]; 
                for n,e in st+[(m,1)]*3+[(n,-e) for n,e in reversed(st)]:
                    if e>0: g=mul(g,U[tuple(a%L for a in y)][n]); y[n]+=1
                    else: y[n]-=1; g=mul(g,U[tuple(a%L for a in y)][n]*inv)
                s=s+g
            V[x][m]=s/np.linalg.norm(s)
    return V
t=rng.integers(0,2,(l,)*4+(4,))
F=np.zeros((L,)*4+(4,),int)
for x in itertools.product(range(L),repeat=4):
    for m in range(4):
        if x[m]%3==1: F[x][m]=t[tuple(((a+1)//3)%l for a in x)][m]
def d(t,L):
    return {(x,m,n):(t[x][m]+t[tuple((a+(i==m))%L for i,a in enumerate(x))][n]+t[tuple((a+(i==n))%L for i,a in enumerate(x))][m]+t[x][n])%2 for x in itertools.product(range(L),repeat=4) for m in range(4) for n in range(m+1,4)}
print("max |Q(F(t)U)-tQ(U)|",abs(Q(U*(1-2*F)[...,None])-Q(U)*(1-2*t)[...,None]).max()); print("flipped plaquettes fine",sum(d(F,L).values()),"coarse",sum(d(t,l).values()))
# (3) canonical area theorem in 2D and a small 3D test with RANDOM multi-plaquette loop terms: |<W>| <= exp(kappa|C| - lambda A)
