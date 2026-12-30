import numpy as np, math, itertools
# explicit colour contraction with Gell-Mann / Pauli matrices, path-ordered second order
def gens(N):
    T=[]
    for i in range(N):
        for j in range(i+1,N):
            A=np.zeros((N,N),complex);A[i,j]=A[j,i]=.5;T.append(A)
            A=np.zeros((N,N),complex);A[i,j]=-.5j;A[j,i]=.5j;T.append(A)
    for l in range(1,N):
        d=np.zeros(N);d[:l]=1;d[l]=-l;T.append(np.diag(d/math.sqrt(2*l*(l+1))).astype(complex))
    return np.array(T)
rng=np.random.default_rng(0)
for N in (2,3,4):
    T=gens(N);g=np.einsum('aij,bji->ab',T,T).real
    M=g   # Tr TaTb ; Phi2=-(1/2N) sum M_ab XaXb ; Cov=(1/4N^2)*2*sum (M_ab)^2 G^2
    c=2*np.sum(M**2)/(4*N*N)
    a=rng.standard_normal((6,len(T)));A=np.einsum('sa,aij->sij',a,T) # 6 segments
    po=sum(np.trace(A[i]@A[j]) for i in range(6) for j in range(i))+.5*sum(np.trace(x@x) for x in A)
    X=A.sum(0);print(N,"Tr TaTb=1/2 delta:",np.allclose(g,.5*np.eye(len(T))),"c_N",c,(N*N-1)/(8*N*N),"path ordered = half square:",np.allclose(po,.5*np.trace(X@X)))
# admissible l,Q in no.3
m=math.log(45/43)
for N in (2,3):
    cN=math.log(120*N*N)
    for S in (1,10,100):
        l=2
        while True:
            Q=2
            while Q<16/m*(S*l+cN): Q*=2
            if m*l>=4*math.log(4*Q): break
            l*=2
        # check all scale conditions
        ok=all(2*(2**j*Q)**2*math.exp(-m*l*2**(j-1))<=.5 and 2**(j+1)*Q*math.exp(-m*l*2**j)<=.5 and math.log(2**j*Q)<=.5*m*l*2**j for j in range(30))
        print("N",N,"S",S,"l",l,"Q",Q,ok,Q*m*l/16>S*l*l+cN/3)
