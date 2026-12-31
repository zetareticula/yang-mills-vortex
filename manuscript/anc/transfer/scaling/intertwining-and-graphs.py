import numpy as np, math
rng=np.random.default_rng(2);nm=lambda A:np.linalg.norm(A,2)
bad=[0]*4;sgn=[]
for _ in range(400):
    n=6;M=rng.standard_normal((n,n));T=M@M.T;T/=nm(T)*1.2
    J=np.eye(n)+.1*rng.standard_normal((n,n));I=np.linalg.inv(J)+.05*rng.standard_normal((n,n))
    E=rng.standard_normal((n,n))*.05;S=I@T@J+E;S=(S+S.T)/2
    z=complex(rng.uniform(-1,2),rng.uniform(.1,1));Rm=np.linalg.inv(z*np.eye(n)-S);Rc=np.linalg.inv(z*np.eye(n)-T)
    D=J@S-T@J;dz=1/nm(Rm)
    bad[0]+=nm(J@Rm-Rc@J)>nm(Rc)*nm(Rm)*nm(D)+1e-12
    bad[1]+=nm(Rm-I@Rc@J)>(nm(I@J-np.eye(n))+nm(I)*nm(Rc)*nm(D))/dz+1e-12
    sgn.append((nm(J@Rm-Rc@J-Rc@D@Rm),nm(J@Rm-Rc@J+Rc@D@Rm)))
    # edge lemma: dist(mu,spec S) <= ||J||/(1-e') * (...)
    e1=nm(np.eye(n)-I@J);e2=nm(J@I-np.eye(n));mu=np.linalg.eigvalsh(T);sp=np.linalg.eigvalsh(S)
    if e2<1:
        b=nm(J)/(1-e2)*(e1*nm(S)*nm(I)+nm(I)**2*nm(D)+nm(I)*nm(T)*e2)
        bad[2]+=max(min(abs(sp-m)) for m in mu)>b+1e-12
print("violations bound1,bound2,edge:",bad[:3]," identity residual +D: %.1e  -D: %.1e"%(max(s[0] for s in sgn),min(s[1] for s in sgn)))
P=np.array([[0,1],[1,0.]]);Pi=np.full((2,2),.5);print("K2: spec L",np.linalg.eigvalsh(np.eye(2)-P),"||P^n-Pi||",[nm(np.linalg.matrix_power(P,n)-Pi) for n in (1,5,20)])
for L in (4,8,16,32,64): print("L",L,"gap of 4-d torus %.5f"%((1-math.cos(2*math.pi/L))/4),end="; ")
print()
# marginal product with eps_m=c/m
for M in (10,1000,100000): print(M,"prod(1+1/(2m)) %.1f"%math.exp(sum(math.log1p(.5/m) for m in range(1,M))),end="; ")
