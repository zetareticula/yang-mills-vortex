"""Curvature operator of CP^{N-1} = SU(N)/S(U(1)xU(N-1)), metric -Tr XY: Ric = N g; spectrum on 2-forms for N=4."""
import numpy as np,itertools
br=lambda a,b:a@b-b@a
for N in(2,3,4,5):
    P=[]
    for j in range(1,N):
        for c in(1,1j):
            X=np.zeros((N,N),complex);X[0,j]=c;X[j,0]=-np.conj(c);P.append(X/2**.5)
    n=len(P);ip=lambda a,b:-np.trace(a@b).real
    R=lambda i,j,k,l:ip(br(P[i],P[j]),br(P[k],P[l]))
    Ric=np.array([[sum(R(i,k,j,k) for k in range(n)) for j in range(n)] for i in range(n)]);assert np.allclose(Ric,N*np.eye(n))
    if N==4:
        E=list(itertools.combinations(range(n),2));O=np.array([[R(*e,*f) for f in E] for e in E]);w=np.linalg.eigvalsh(O)
        s={v:int(np.sum(abs(w-v)<1e-9)) for v in(0,1,4)};assert s=={0:6,1:8,4:1},s
        print('N=4 spectrum on 2-forms (value: multiplicity):',s)
print('Ric = N g verified for N=2,3,4,5')
