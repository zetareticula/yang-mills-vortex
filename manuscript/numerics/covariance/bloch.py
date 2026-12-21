# Full L=3 slab tiling: lines at Z^3 minus corners of 3Z^3-cells; M = 6I - A (flat), constraint sum=0 per cell.
import numpy as np, itertools
S=[r for r in itertools.product((-1,0,1),repeat=3) if sum(map(abs,r))<=2]; n=len(S); idx={r:i for i,r in enumerate(S)}
def cell_of(p):
    q=tuple(((c+1)%3)-1 for c in p); n_=tuple((c-q_)//3 for c,q_ in zip(p,q)); return q,n_
M0=6*np.eye(n); C={}  # C[shift] : coupling from cell 0 to cell shift
within=[[0]*n for _ in range(n)]
for r in S:
    for d in range(3):
        for s in (1,-1):
            p=list(r);p[d]+=s; q,sh=cell_of(p)
            if q not in idx: continue   # frozen corner
            if sh==(0,0,0): M0[idx[r],idx[q]]-=1
            else: C.setdefault(sh,np.zeros((n,n)))[idx[r],idx[q]]-=1
print('shifts',sorted(C), 'cross entries per shift',[int(-C[s].sum()) for s in sorted(C)])
Ctot=sum(np.abs(c) for c in C.values()); print('D_x = max cross row sum',Ctot.sum(1).max())
P=np.eye(n)-np.ones((n,n))/n
def Mk(k): 
    H=M0.astype(complex)
    for s,c in C.items(): H=H+c*np.exp(1j*np.dot(k,s))
    return H
w=np.linalg.eigvalsh(M0); print('one block full-space lam_min',w.min())
Q=np.linalg.svd(P)[0][:,:n-1]
print('one block constrained lam_min',np.linalg.eigvalsh(Q.T@M0@Q).min())
def scan(G):
    ks=np.linspace(-np.pi,np.pi,G,endpoint=False)+np.pi/G
    best_c=9;best_f=9;argc=None;argf=None
    for a in ks:
      for b in ks:
        K=np.array([[a,b,c] for c in ks])
        H=np.stack([Mk(k) for k in K])
        wf=np.linalg.eigvalsh(H)[:,0]
        Hc=np.einsum('ij,kjl,lm->kim',Q.T,H,Q); wc=np.linalg.eigvalsh(Hc)[:,0]
        i=wc.argmin()
        if wc[i]<best_c: best_c=wc[i];argc=K[i]
        i=wf.argmin()
        if wf[i]<best_f: best_f=wf[i];argf=K[i]
    return best_c,argc,best_f,argf,2*np.pi/G
for G in (16,48):
    bc,ac,bf,af,h=scan(G); print(f'G={G}: constrained min {bc:.5f} at {np.round(ac,3)}; full-space min {bf:.5f} at {np.round(af,3)}; Lipschitz error <= 1.5h/2*... h={h:.4f}')
# exact at special points
for k in [(0,0,0),(np.pi,np.pi,np.pi),(np.pi,0,0),(np.pi,np.pi,0)]:
    H=Mk(np.array(k)); print(k, 'constrained',np.linalg.eigvalsh(Q.T@H@Q).min().round(5),'full',np.linalg.eigvalsh(H).min().round(5))
np.savez('cell.npz',M0=M0,shifts=np.array(sorted(C)),Cs=np.array([C[s] for s in sorted(C)]))
