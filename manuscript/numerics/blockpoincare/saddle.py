# Diagnose the loss in w:thm:BPdecay: exact Bloch saddle inverse norm, Schur constant, CT with exact inputs,
# and the analyticity strip of the saddle symbol (true decay rate). L=3, xi=1. Floating point, not certified.
import sys, itertools, numpy as np
sys.argv=['bp.py','3']; exec(open('bp.py').read().split("if __name__")[0].replace('np.asarray(K,float)','np.asarray(K,complex)'))
xi=1.0
nc=[i for i,a in enumerate(loc) if a!=(0,)*4]
def saddle(K):
    D,C,Q=ops(K); P=np.zeros((ns,ns)); P[nc,nc]=1
    A=C.conj().T@C+xi*D@P@D.conj().T
    return np.block([[A,Q.conj().T],[Q,np.zeros((4,4))]])
ks=np.linspace(0,np.pi,4); worst=0
for K in itertools.product(ks,repeat=4):
    if list(K)!=sorted(K): continue
    s=np.linalg.svd(saddle(np.array(K)),compute_uv=False)[-1]; worst=max(worst,1/s)
print('sup_K ||S(K)^-1|| over grid ~',round(worst,2))
# Schur constant of the inter-cell part: sum of |entries| of shift blocks, from S(K) Fourier components
def comp(shift):
    # recover Fourier coefficient by averaging S(K) e^{-iK.shift} over a 2^4 grid of K in {0,pi}^... use 3-point
    acc=0; G=[0,2*np.pi/3,4*np.pi/3]
    for K in itertools.product(G,repeat=4): acc=acc+saddle(np.array(K))*np.exp(-1j*np.dot(K,shift))
    return acc/81
shifts=[s for s in itertools.product((-1,0,1),repeat=4) if any(s)]
off=sum(np.abs(comp(s)) for s in shifts)
sig=max(off.sum(1).max(),off.sum(0).max())
print('Schur constant sigma of inter-cell part =',round(sig,2))
print('CT rate with exact inputs: log(1+1/(2 sigma s)) =',np.log(1+1/(2*sig*worst)))
# analyticity strip in direction 1: smallest singular value at K=(i kappa,0,0,0) and (pi+i kappa,0,0,0)
for kr in (0.0,np.pi):
    out=[]
    for kap in (0.25,0.5,0.75,1.0,1.25,1.5,2.0,2.5):
        out.append(f'{kap}:{np.linalg.svd(saddle(np.array([kr+1j*kap,0,0,0])),compute_uv=False)[-1]:.2e}')
    print(f'Re K1={kr:.2f}: sigma_min(S) at Im K1 =',', '.join(out))
