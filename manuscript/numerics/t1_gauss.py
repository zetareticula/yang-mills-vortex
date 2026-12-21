import numpy as np
rng=np.random.default_rng(0)
# (a) Schur-complement lemma on random SPD blocks
worst=[]
for trial in range(200):
    n,mf=5,7
    G=rng.normal(size=(n+mf,n+mf)); A=G@G.T+0.1*np.eye(n+mf)
    M=A[:n,:n]; B=A[n:,:n]; D=A[n:,n:]
    S=M-B.T@np.linalg.solve(D,B)
    Mi=np.linalg.inv(M); Mh=np.linalg.cholesky(Mi)  # any square root works for the quadratic-form check
    w,V=np.linalg.eigh(M); Mmh=V@np.diag(w**-0.5)@V.T
    wd,Vd=np.linalg.eigh(D); Dmh=Vd@np.diag(wd**-0.5)@Vd.T
    T=Dmh@B@Mmh
    lhs=np.linalg.inv(S)-Mi; rhs=Mmh@T.T@T@Mmh
    worst.append((np.linalg.eigvalsh(M-S).min(), np.linalg.norm(T,2), np.linalg.eigvalsh(lhs-rhs).min(),
                  abs(np.linalg.inv(np.linalg.inv(A)[:n,:n])-S).max()))
w=np.array(worst)
print("Schur: min eig(M-S)=%.2e  max||T||=%.4f  min eig(D-M^-1/2T*TM^-1/2)=%.2e  |marginal precision - S|max=%.1e"%(w[:,0].min(),w[:,1].max(),w[:,2].min(),w[:,3].max()))
# (b) curvature loss = force variance, Gaussian Monte Carlo
n,mf=2,6
G=rng.normal(size=(n+mf,n+mf)); A=G@G.T+0.5*np.eye(n+mf)
M=A[:n,:n]; B=A[n:,:n]; D=A[n:,n:]
v=np.array([1.0,0.3]); x=np.zeros(n)
y=rng.multivariate_normal(-np.linalg.solve(D,B@x),np.linalg.inv(D),size=400000)
Fv=(M@x)@v+y@(B@v)
print("force variance MC=%.4f  exact v^T B^T D^-1 B v=%.4f"%(Fv.var(),v@B.T@np.linalg.solve(D,B@v)))
# (c) fixed physical time vs per-step contraction, massive free field
m,T=1.0,2.0
print(" a        per-step q(a)   q_T over T=2   gap E(a)")
for a in [0.5,0.2,0.1,0.05,0.02,0.01,0.005]:
    E=np.arccosh(1+a*a*m*m/2)/a
    print("%6.3f   %.6f       %.6f      %.6f"%(a,np.exp(-a*E),np.exp(-T*E),E))
