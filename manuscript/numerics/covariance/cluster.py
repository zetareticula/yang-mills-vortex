# Finite connected clusters of blocks (box of n^3 cells), exterior frozen flat. Checks Dirichlet monotonicity
# against the Bloch infimum and measures the actual decay of ||(M_Lambda^{-1})_{b0 b}|| on T.
import numpy as np, itertools, scipy.sparse as sp, scipy.sparse.linalg as sla
S=[r for r in itertools.product((-1,0,1),repeat=3) if sum(map(abs,r))<=2]
def build(n):
    cells=list(itertools.product(range(n),repeat=3)); sites={}
    for ci,c in enumerate(cells):
        for r in S: sites[tuple(3*np.array(c)+np.array(r))]=(len(sites),ci)
    m=len(sites); rows=[];cols=[];vals=[]
    for p,(i,ci) in sites.items():
        rows.append(i);cols.append(i);vals.append(6.)
        for d in range(3):
            for s in (1,-1):
                q=list(p);q[d]+=s;q=tuple(q)
                if q in sites: rows.append(i);cols.append(sites[q][0]);vals.append(-1.)
    M=sp.csr_matrix((vals,(rows,cols)),shape=(m,m))
    blk=np.array([sites[p][1] for p in sorted(sites,key=lambda p:sites[p][0])])
    return M,blk,cells
def PMPplus(M,blk,nb):
    # operator P M P + (I-P), P = per-block mean removal
    B=sp.csr_matrix((np.ones(len(blk)),(np.arange(len(blk)),blk)),shape=(len(blk),nb))
    Pm=sp.eye(len(blk))-B@sp.diags(1/np.asarray(B.sum(0)).ravel())@B.T
    return (Pm@M@Pm+ (sp.eye(len(blk))-Pm)*10).tocsc(), Pm
for n in (2,3,5,7):
    M,blk,cells=build(n); nb=len(cells); A,Pm=PMPplus(M,blk,nb)
    lam=sla.eigsh(A,k=1,sigma=0,which='LM',return_eigenvectors=False)[0]
    line=f'n={n} ({nb} blocks, {M.shape[0]} lines): lambda_min on T = {lam:.5f}'
    if n==7:
        c0=cells.index((3,3,3)); cols=np.where(blk==c0)[0]
        R=np.zeros((M.shape[0],len(cols))); R[cols,np.arange(len(cols))]=1; R=Pm@R
        lu=sla.splu(A); Gc=Pm@lu.solve(R)
        dec={}
        for bi,c in enumerate(cells):
            dist=sum(abs(np.array(c)-3)); rws=np.where(blk==bi)[0]
            dec.setdefault(dist,[]).append(np.linalg.norm(Gc[rws],2))
        line+='\n   max ||G_{b0,b}|| by block distance: '+', '.join(f'{k}:{max(v):.2e}' for k,v in sorted(dec.items()))
        rs=sum(sum(v) for k,v in dec.items() if k>0); line+=f'\n   unweighted row sum sum_b ||G|| (b!=b0) = {rs:.4f}; diag ||G_b0b0|| = {dec[0][0]:.4f}'
        for al in (0.5,1.0,1.5): line+=f'\n   weighted row sum alpha={al}: {sum(np.exp(al*k)*sum(v) for k,v in dec.items() if k>0):.4f}'
    print(line,flush=True)
