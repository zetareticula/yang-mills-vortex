# Rigorous grid enclosure of inf spec of the flat full operator (constrained and full-space).
# H(k) depends on k_j only through C_j e^{ik_j}+h.c., a direct sum of 2x2 blocks of norm 1, so |d lambda/dk_j|<=1.
# Midpoint grid of spacing h: every k is within h/2 of a node in each coordinate, so error <= 3h/2.
import numpy as np
d=np.load('cell.npz'); M0=d['M0']; shifts=[tuple(s) for s in d['shifts']]; Cs=d['Cs']; n=19
Q=np.linalg.svd(np.eye(n)-np.ones((n,n))/n)[0][:,:n-1]
G=96; h=2*np.pi/G; ks=np.linspace(-np.pi,np.pi,G,endpoint=False)+h/2
mc=9;mf=9
KB,KC=np.meshgrid(ks,ks,indexing='ij'); KB=KB.ravel();KC=KC.ravel()
for a in ks:
    K=np.stack([np.full_like(KB,a),KB,KC],1)
    H=np.broadcast_to(M0,(len(K),n,n)).astype(complex).copy()
    for s,c in zip(shifts,Cs): H+=c[None]*np.exp(1j*(K@np.array(s)))[:,None,None]
    mf=min(mf,np.linalg.eigvalsh(H)[:,0].min())
    mc=min(mc,np.linalg.eigvalsh(Q.T@H@Q)[:,0].min())
err=1.5*h
print(f'G={G} h={h:.4f}: constrained grid min {mc:.5f} -> rigorous lower bound {mc-err:.4f}; full-space grid min {mf:.5f} -> {mf-err:.4f}')
print('value at (pi,0,0): (9-sqrt17)/2 =',(9-np.sqrt(17))/2)
