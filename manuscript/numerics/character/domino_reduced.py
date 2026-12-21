# Reduced computation of the connected part of E[X1 X2 | Q=W] for two strips sharing one coarse bond via different paths.
# Non-private links of the two strips are disjoint, so after Haar integration X_i -> N^{-2} Tr(word_i(G)), G_{b,r}=W_b R_{b,r}.
# Only the R's remain: sample R_{b,r}=V^{-1}g_r with g iid Haar (exact law, see second_moments.py).  Same strips for 19 and 7 paths.
import numpy as np, sys, itertools
import exact19 as X
import strips_symbolic as S
import second_moments as SM
N=int(sys.argv[1]); n=int(sys.argv[2]); M=int(float(sys.argv[3])); X.set_maxr(2 if n==19 else 1)
T1=(((0,0,0,1),0,3),((1,0,0,1),0,3),((2,0,0,1),0,3)); T2=(((0,0,0,-2),0,3),((1,0,0,-2),0,3),((2,0,0,-2),0,3))
_,w1=S.evaluate(list(T1)); _,w2=S.evaluate(list(T2)); w1=w1[0]; w2=w2[0]
bonds=sorted({t[1] for t in w1+w2}); print('letters:',len(w1),len(w2),'bonds',len(bonds),'shared',set(t[1] for t in w1)&set(t[1] for t in w2),flush=True)
SM.rng=np.random.default_rng(5)
rng0=np.random.default_rng(11)
def randW():
    A=SM.haar_su(N,1)[0]; return A
Wf={b:randW() for b in bonds}
def keyset(mu):
    tr=[k for k in range(4) if k!=mu]
    return [tuple(sorted(zip(tr,t))) for t in itertools.product((-1,0,1),repeat=3) if sum(map(abs,t))<=(2 if n==19 else 1)]
def sample(M):
    Rb={}
    for b in bonds:
        ks=keyset(b[1]); gs=[SM.haar_su(N,M) for _ in ks]; V=SM.Pi(sum(gs)/len(gs),N); Vd=SM.dag(V)
        Rb[b]={k:Vd@g for k,g in zip(ks,gs)}
    return Rb
def word_val(w,Rb):
    out=np.broadcast_to(np.eye(N,dtype=complex),(M,N,N)).copy()
    for t in w:
        _,b,k,s=t; G=Wf[b][None]@Rb[b][k]
        if s<0: G=SM.dag(G)
        out=out@G
    return np.einsum('mii->m',out)
rows=[]
for batch in range(8):
    Rb=sample(M); x1=word_val(w1,Rb)/N**2; x2=word_val(w2,Rb)/N**2
    rows.append((x1.mean(),x2.mean(),(x1*x2).mean()))
r=np.array(rows); cov=r[:,2]-r[:,0]*r[:,1]
print('N=%d n=%d: E[X1]=%.2e E[X2]=%.2e  E[X1X2]=%.3e  connected=%.3e +- %.1e  (product=%.2e)'%(N,n,r[:,0].mean().real,r[:,1].mean().real,r[:,2].mean().real,cov.mean().real,cov.std(ddof=1).real/np.sqrt(len(cov)),(r[:,0].mean()*r[:,1].mean()).real),flush=True)
