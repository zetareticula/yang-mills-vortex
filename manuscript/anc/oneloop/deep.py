"""Per-step one-loop coefficients at depth 1,2,3,... for the 19-path map.
a: charged root (coefficient of (root charge)^2 fc^2 in log det per block); d: neutral mode (1/2 log det, theta^2 fc^2)."""
import os; os.environ['OMP_NUM_THREADS']='1'
import moyal, sys, time, pickle
from moyal import *
import multiprocessing as mp
def dense(op,shape):
    I,J,Rr,V=op; u,inv=np.unique(Rr,axis=0,return_inverse=True); inv=inv.ravel(); N=shape[0]*shape[1]
    A=np.zeros((3,len(u)*N),complex); f=inv*N+I*shape[1]+J
    for o in range(3): A[o]=np.bincount(f,V[:,o].real,len(u)*N)+1j*np.bincount(f,V[:,o].imag,len(u)*N)
    return u,A.reshape(3,len(u),N),shape
def tab(den,k,g,keys):
    u,A,shape=den; ph=np.exp(1j*(u@k)); out={}
    for o in range(3):
        ks=[x for (oo,x) in keys if oo==o]
        if not ks: continue
        W=np.array([ph*np.prod([1j*u[:,(g.m,g.n)[a]] for a in x],axis=0) if x else ph for x in ks])
        S=W@A[o]
        for x,s in zip(ks,S): out[(o,x)]=s.reshape(shape)
    return out
DK=KEYS
def Mtab(k,g,HD,DD): return add_DdD(tab(HD,k,g,KEYS),tab(DD,k,g,KEYS),T)
def job_ld(k): return logdet2(Mtab(k,GG,HD_,DD_))
def job_N(k):
    g=GG; D=tab(DD_,k,g,KEYS); M=add_DdD(tab(HD_,k,g,KEYS),D,T); m=lambda o,*x:M[(o,x)]; dg=lambda o,*x:D[(o,x)].conj().T; d=lambda o,*x:D[(o,x)]
    B=np.linalg.inv(m(0)); X={}
    X[0]=B@dg(0)
    Xi=[B@(dg(0,i)-m(0,i)@X[0]) for i in (0,1)]
    Xij={}
    for i,j in ((0,0),(0,1),(1,1)): Xij[i,j]=B@(dg(0,i,j)-m(0,i,j)@X[0]-m(0,i)@Xi[j]-m(0,j)@Xi[i])
    Xij[1,0]=Xij[0,1]; mm=lambda i,j: M[(0,(min(i,j),max(i,j)))]
    X1=B@(dg(1)-m(1)@X[0]-SG*(m(0,0)@Xi[1]-m(0,1)@Xi[0]))
    X1i=[B@(dg(1,i)-m(0,i)@X1-m(1,i)@X[0]-m(1)@Xi[i]-SG*(mm(0,i)@Xi[1]+m(0,0)@Xij[1,i]-mm(1,i)@Xi[0]-m(0,1)@Xij[0,i])) for i in (0,1)]
    X2=B@(dg(2)-m(2)@X[0]-m(1)@X1-SG*(m(1,0)@Xi[1]-m(1,1)@Xi[0]+m(0,0)@X1i[1]-m(0,1)@X1i[0])+(m(0,0,0)@Xij[1,1]-2*m(0,0,1)@Xij[0,1]+m(0,1,1)@Xij[0,0])/8)
    N0=d(0)@X[0]; N1=d(1)@X[0]+d(0)@X1+SG*(d(0,0)@Xi[1]-d(0,1)@Xi[0])
    N2=d(2)@X[0]+d(1)@X1+d(0)@X2+SG*(d(1,0)@Xi[1]-d(1,1)@Xi[0]+d(0,0)@X1i[1]-d(0,1)@X1i[0])-(d(0,0,0)@Xij[1,1]-2*d(0,0,1)@Xij[0,1]+d(0,1,1)@Xij[0,0])/8
    return N0,N1,N2
def job_ne(k):       # neutral: commuting symbols, second-order weights
    g=GG; key=[(0,()),(2,())]; H=tab(HD_,k,g,key); D=tab(DD_,k,g,key); z=(0,());t=(2,())
    M0=H[z]+T*D[z].conj().T@D[z]; M2=H[t]+T*(D[t].conj().T@D[z]+D[z].conj().T@D[t])
    X=np.linalg.solve(M0,D[z].conj().T); N0=D[z]@X; N2=D[t]@X+(D[t]@X).conj().T-X.conj().T@M2@X
    return 0.5*(np.trace(np.linalg.solve(M0,M2))+np.trace(np.linalg.solve(N0,N2))).real,N0,N2
def pool(f,L):
    with mp.get_context('fork').Pool(2) as P: return P.map(f,L,chunksize=2)
def kernel(Ks,n,R):
    r=np.fft.fftfreq(n,1/n).astype(int); Kr=[np.fft.fftn(x,axes=(0,1,2,3))/n**4 for x in Ks]; ker={}
    for q in itertools.product(range(n),repeat=4):
        rr=tuple(int(r[a]) for a in q)
        if max(map(abs,rr))>R: continue
        for a in range(4):
            for b in range(4): ker[(a,b,rr)]=np.array([Kr[o][q][a,b] for o in range(3)])
    tail=max(abs(Kr[0][q]).max() for q in itertools.product(range(n),repeat=4) if max(abs(int(r[a])) for a in q)>=R)
    return ker,tail
def halfgrid(n,off):
    t=2*np.pi*(np.arange(n)+off)/n
    return t
def run(plane,depth,nN=7,nL=4,R=3,start=None,tag=''):
    global GG,HD_,DD_; g=GG=G(plane); K=wilson_kernel(g); Kne=wilson_kernel(g,'ne'); out=[]
    for step_ in range(1,depth+1):
        t0=time.time()
        # neutral
        HD_=dense(block_H(g,Kne,'ne'),(ND,ND)); DD_=dense(block_D(g,'ne'),(4,ND)); n=nN; ks=2*np.pi*np.arange(n)/n
        L=list(itertools.product(range(n),repeat=4)); half=[q for q in L if q<=tuple((-a)%n for a in q)]
        res=dict(zip(half,pool(job_ne,[ks[list(q)] for q in half]))); ds=0; Ks=[np.zeros((n,)*4+(4,4),complex) for _ in range(3)]
        for q in L:
            c=q not in res; r=res[tuple((-a)%n for a in q)] if c else res[q]; ds+=r[0]/n**4
            N0,N2=(r[1].conj(),r[2].conj()) if c else r[1:]; i=np.linalg.inv(N0); Ks[0][q]=i-T*np.eye(4); Ks[2][q]=-i@N2@i
        Knen,tl=kernel(Ks,n,R)
        # charged
        HD_=dense(block_H(g,K),(ND,ND)); DD_=dense(block_D(g),(4,ND))
        res=dict(zip(half,pool(job_N,[ks[list(q)] for q in half]))); N=[np.zeros((n,)*4+(4,4),complex) for _ in range(3)]
        for q in L:
            c=q not in res; r=res[tuple((-a)%n for a in q)] if c else res[q]
            for o in range(3): N[o][q]=(-1)**o*r[o].conj() if c else r[o]
        tb=gtables(N,g); aN=np.mean([logdet2({kk:v[q] for kk,v in tb.items()}) for q in L])
        Kc=ginv(N,g); Kc[0]=Kc[0]-T*np.eye(4); Kn,tail=kernel(Kc,n,R)
        t=2*np.pi*(np.arange(nL)+.5)/nL; H=[k for k in itertools.product(t,repeat=4) if k<=tuple(2*np.pi-x+1e-9 for x in k)]; wt=np.array([1 if max(abs(2*np.pi-2*x) for x in k)<1e-9 else 2 for k in H])
        aM=(np.array(pool(job_ld,[np.array(k) for k in H]))*wt).sum()/wt.sum(); a=aM+aN
        out.append((a,ds)); print("%s plane %s step %d: a=%.6f (M %.6f, Schur %.6f) d=%.6f | c_U1=%.5f c_SU2=%.5f c_SU3=%.5f a-d/2=%.6f | kernel tail %.1e  %.0fs"%(tag,plane,step_,a,aM,aN,ds,2*ds,8*a+2*ds,18*a+7*ds,a-ds/2,tail,time.time()-t0),flush=True)
        K,Kne=Kn,Knen; pickle.dump((K,Kne,out),open('st_%d%d_%d_%s.pkl'%(*plane,step_,tag),'wb'))
    return out
if __name__=="__main__":
    print("universal per step: a-d/2 -> %.6f, SU2 %.5f, SU3 %.5f"%(-11/(24*np.pi**2)*np.log(3),-44/(12*np.pi**2)*np.log(3),-99/(12*np.pi**2)*np.log(3)))
    run((int(sys.argv[1][0]),int(sys.argv[1][1])),int(sys.argv[2]),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),tag=sys.argv[6])
