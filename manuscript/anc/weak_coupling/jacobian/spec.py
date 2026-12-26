import sys,time; from quad import *
for Lc in map(int,sys.argv[1:]):
    t=time.time(); o=Q(Lc); n=3*Lc; cell=list(itertools.product(range(3),repeat=4)); w=n**np.arange(3,-1,-1)
    loc=np.array([[4*int((3*np.array(X)+np.array(c))@w)+m for c in cell for m in range(4)] for X in itertools.product(range(Lc),repeat=4)])  # cells x 324
    Ker=np.zeros((Lc**4,324,324)); Dk=np.zeros((Lc**4,4,324)); Xs=np.array(list(itertools.product(range(Lc),repeat=4)))
    Dd=o.D.toarray(); Kc=np.zeros((Lc**4,324,324))
    # coarse-torus plaquette form for (F1): d*d on fine lattice
    def curl(h):
        A=h.reshape((n,)*4+(4,)); g=np.zeros_like(A)
        for a in range(4):
            for b in range(a+1,4):
                F=A[...,a]+np.roll(A[...,b],-1,a)-np.roll(A[...,a],-1,b)-A[...,b]
                g[...,a]+=F-np.roll(F,1,b); g[...,b]+=np.roll(F,1,a)-F
        return g.ravel()
    for j in range(324):
        h=np.zeros(o.nl); h[loc[0,j]]=1; Ker[:,:,j]=(o.hv(h)/2)[loc]; Kc[:,:,j]=curl(h)[loc]; Dk[:,:,j]=Dd[:,loc[0,j]].reshape(Lc**4,4)
    mn=[9,9,9];mx=[0,0]; comb=9
    import scipy.linalg as la
    for P in itertools.product(range(Lc//2+1),repeat=4):
        ph=np.exp(-2j*np.pi*(Xs@np.array(P))/Lc); H=np.tensordot(ph,Ker,1); H=(H+H.conj().T)/2; C=np.tensordot(ph,Dk,1); K=np.tensordot(ph,Kc,1)
        N=la.null_space(C); e=np.linalg.eigvalsh(H); f=np.linalg.eigvalsh(N.conj().T@H@N); mn[0]=min(mn[0],e[0]);mn[1]=min(mn[1],f[0]);mx[0]=max(mx[0],e[-1]);mx[1]=max(mx[1],f[-1])
        Kf=N.conj().T@K@N; w_,v=np.linalg.eigh(Kf); v=v[:,w_>1e-8]; Hf=v.conj().T@(N.conj().T@H@N)@v; mn[2]=min(mn[2],np.linalg.eigvalsh((Hf+Hf.conj().T)/2)[0])
    print("Lc",Lc,"Hess logJ(1)/|H|^2: all links [%.6f, %.4f]  fibre [%.6f, %.4f]  fibre modulo gauge min %.5f   (%ds)"%(mn[0],mx[0],mn[1],mx[1],mn[2],time.time()-t),flush=True)
