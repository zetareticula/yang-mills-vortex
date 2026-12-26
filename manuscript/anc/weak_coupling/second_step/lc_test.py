# Linearized test of the local comparison condition (LC) for the once-blocked measure (one colour, quadratic action).
# S(B)=min{sum|dA|^2 : DA=B} on a coarse L^4 torus, E = coarse Wilson form. For B=B' off a link set D0, look for the least K with
#   S(B)-S(B') >= E_D0(B)/K - K E_D0(B') - K sum_{P not in P(D0)} e^{-a d(P,D0)} |dB_P|^2 .
import numpy as np, itertools
from exact_defs import path, sten
L=5;al=.5
Dst={}
for m in range(4):
    for r in sten(m):
        for o,i,s in path(m,r):Dst[m,i,o]=Dst.get((m,i,o),0)+s/19
def Dk(k):
    M=np.zeros((4,4),complex)
    for (m,i,o),w in Dst.items():M[m,i]+=w*np.exp(1j*np.dot(k,o))
    return M
sites=list(itertools.product(range(L),repeat=4));ix={x:i for i,x in enumerate(sites)};n=len(sites)
Sk=np.zeros((L,)*4+(4,4),complex)
for q in sites:
    p=2*np.pi*np.array(q)/L
    if not any(q):continue                                  # constant modes: S=0 (flat fields)
    G=np.zeros((4,4),complex)
    for m in itertools.product(range(3),repeat=4):
        k=(p+2*np.pi*np.array(m))/3;kh=(2-2*np.cos(k)).sum();d=Dk(k);G+=d@d.conj().T/kh/81
    g=np.exp(1j*p)-1;g/=np.linalg.norm(g);u,_,_=np.linalg.svd(g[:,None]);T=u[:,1:]
    Sk[q]=T@np.linalg.inv(T.conj().T@G@T)@T.conj().T
ker=np.fft.ifftn(Sk,axes=(0,1,2,3))                        # kernel S(x-y)[m,m'] up to orientation
X=np.array(sites);dd=(X[:,None]-X[None])%L
S=ker[dd[...,0],dd[...,1],dd[...,2],dd[...,3]].transpose(0,2,1,3).reshape(4*n,4*n);
assert abs(S.imag).max()<1e-10;S=S.real;S=(S+S.T)/2
P=[]
def st(x,a):y=list(x);y[a]=(y[a]+1)%L;return tuple(y)
for x in sites:
    for a in range(4):
        for b in range(a+1,4):P.append(((4*ix[x]+a,1),(4*ix[st(x,a)]+b,1),(4*ix[st(x,b)]+a,-1),(4*ix[x]+b,-1),(x,st(x,a),st(x,b),st(st(x,a),b))))
d=np.zeros((len(P),4*n))
for i,p in enumerate(P):
    for l,s in p[:4]:d[i,l]+=s
E=d.T@d;ev=np.linalg.eigvalsh(E);
grad=np.zeros((4*n,n))
for x in sites:
    for a in range(4):grad[4*ix[x]+a,ix[st(x,a)]]+=1;grad[4*ix[x]+a,ix[x]]-=1
assert abs(S@grad).max()<1e-9
print("gauge invariance |S grad| = %.1e"%abs(S@grad).max())
import scipy.linalg as sl
w,U=np.linalg.eigh(E);keep=w>1e-9;Uh=U[:,keep]/np.sqrt(w[keep]);g=np.linalg.eigvalsh(Uh.T@S@Uh);print("S/E on the whole torus: min %.3f max %.3f"%(g[0],g[-1]))
o=(2,2,2,2)
def nb(rad):return sorted({4*ix[x]+a for x in sites for a in range(4) if max(abs(np.array(x)-2))<=rad and max(abs(np.array(st(x,a))-2))<=rad})
sets={"one link":[4*ix[o]+0],"star of a site":[4*ix[o]+a for a in range(4)]+[4*ix[tuple(np.array(o)-np.eye(4,dtype=int)[a])]+a for a in range(4)],"unit cube":sorted({4*ix[x]+a for x in itertools.product((2,3),repeat=4) for a in range(4) if x[a]==2}),"3^4 box":nb(1)}
for name,D0 in sets.items():
    D0=np.array(D0);off=np.setdiff1d(np.arange(4*n),D0);vs=[np.array(sites[l//4]) for l in D0]+[np.array(st(sites[l//4],l%4)) for l in D0];vs=np.unique(np.array(vs),axis=0)
    inP=abs(d[:,D0]).sum(1)>0;wt=np.zeros(len(P))
    for i,p in enumerate(P):
        if not inP[i]:q=np.array(p[4]);z=abs(q[:,None]-vs[None]);z=np.minimum(z,L-z).max(-1).min();wt[i]=np.exp(-al*z)
    ED=d[inP].T@d[inP];ET=(d*wt[:,None]).T@d
    # interior ratio with zero exterior: M6 needs it constant
    a=ED[np.ix_(D0,D0)];s=S[np.ix_(D0,D0)];w,U=np.linalg.eigh(a);k=w>1e-9;Uh=U[:,k]/np.sqrt(w[k]);r=np.linalg.eigvalsh(Uh.T@s@Uh)
    def low(K):                                              # variables (B_off,B_D,B'_D)
        N1=len(off);k=len(D0);o1=np.concatenate([off,D0]);A=S-ED/K+K*ET;B=-S+K*ED
        M=np.zeros((N1+2*k,)*2);M[:N1+k,:N1+k]=A[np.ix_(o1,o1)];i2=np.r_[0:N1,N1+k:N1+2*k];M[np.ix_(i2,i2)]+=B[np.ix_(o1,o1)];
        try:np.linalg.cholesky(M+1e-7*np.eye(len(M)));return 0
        except np.linalg.LinAlgError:return -1
    K=1
    while low(K)<-1e-9 and K<1e4:K*=1.1
    print("%-15s |D0|=%3d  S/E with zero exterior: %.3f .. %.3f   least K in (LC), a=%.1f: about %.1f"%(name,len(D0),r[0],r[-1],al,K),flush=True)
