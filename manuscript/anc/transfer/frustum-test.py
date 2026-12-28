# Massless linear test of the frustum inequality (F'): component A_2(x_1,t) of a free gauge field, i.e. a lattice Laplacian on
# {0<=t<=H, |x|<=L+floor(L t/H)}, bottom row 0, top row fixed, free lateral sides. Xi = largest electric field at the bottom over |top| <= 1, times L (scale-free).
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as sl, math
def Xi(L,H,m=0):
    idx={};pts=[]
    w=lambda t:L+L*t//H
    for t in range(1,H):
        for x in range(-w(t),w(t)+1):idx[x,t]=len(pts);pts.append((x,t))
    A=sp.lil_matrix((len(pts),len(pts)));top=w(H);B=sp.lil_matrix((len(pts),2*top+1))
    for (x,t),i in idx.items():
        A[i,i]+=m*m
        for y,s in((x+1,t),(x-1,t),(x,t+1),(x,t-1)):
            if s==0 and abs(y)<=L:A[i,i]+=1
            elif s==H and abs(y)<=top:A[i,i]+=1;B[i,y+top]+=1
            elif (y,s) in idx:A[i,i]+=1;A[i,idx[y,s]]-=1
    lu=sl.splu(A.tocsc());best=0
    G=lu.solve(B.toarray());rows=[idx[x,1] for x in range(-L,L+1)]
    return np.abs(G[rows]).sum(1).max()
print('response at the bottom to a top field of size 1, times H')
for r in(.5,1,2):
    print('H/L=%.1f:'%r,['L=%d: %.3f'%(L,Xi(L,int(r*L))*int(r*L)) for L in(4,8,16,24)])
print('with a mass m=0.5, H=L:',['L=%d: %.2e'%(L,Xi(L,L,.5)) for L in(4,8,16,24)])
