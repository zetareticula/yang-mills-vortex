# Combes-Thomas constants, weighted row sums, Gaussian determinant density (flat L=3 slab tiling)
import numpy as np
m=2.3406; S=2.0   # rigorous coercivity lower bound; cross row-sum D_x
def sph(n): return 4*n*n+2 if n>0 else 1
amax=np.log(1+m/S); print('alpha_max = log(1+m/D_x) =',round(amax,4))
for a in (0.25,0.4,0.5,0.6,0.7):
    K=1/(m-S*(np.exp(a)-1))
    out=[f'alpha={a}: ||G_bb\'||<= {K:.3f} e^(-alpha d)']
    for ap in (0.0,0.1,0.2,0.3):
        if ap<a:
            q=np.exp(-(a-ap)); out.append(f"rowsum(alpha'={ap})<= {K*(4*q*(1+q)/(1-q)**3+2*q/(1-q)):.1f}")
    print('; '.join(out))
# Gaussian determinant per block: Bloch average of log det on T
d=np.load('cell.npz'); M0=d['M0']; shifts=[tuple(s) for s in d['shifts']]; Cs=d['Cs']; n=19
Q=np.linalg.svd(np.eye(n)-np.ones((n,n))/n)[0][:,:n-1]
G=24; ks=np.linspace(-np.pi,np.pi,G,endpoint=False)+np.pi/G
K=np.array(np.meshgrid(ks,ks,ks,indexing='ij')).reshape(3,-1).T
H=np.broadcast_to(M0,(len(K),n,n)).astype(complex).copy()
for s,c in zip(shifts,Cs): H+=c[None]*np.exp(1j*(K@np.array(s)))[:,None,None]
ld=np.mean(np.log(np.linalg.eigvalsh(Q.T@H@Q)).sum(1)); ld1=np.log(np.linalg.eigvalsh(Q.T@M0@Q)).sum()
print('per-block Gaussian free energy  -(1/2)[<logdet H(k)_T> - logdet M_T] =',round(-0.5*(ld-ld1),5),'x n_G')
# rigorous series bound: sum_{n>=2} 18*2^-n/n /2
print('series bound per block (1/2)*18*sum_{n>=2} 2^-n/n =',round(0.5*18*(np.log(2)-0.5),4),'x n_G')
