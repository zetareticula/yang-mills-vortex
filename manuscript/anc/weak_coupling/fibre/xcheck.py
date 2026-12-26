import subprocess
from simple import *
rng=np.random.default_rng(5); Ps=rng.uniform(.05,np.pi,(200,4))
out=subprocess.run(['./dump'],input='\n'.join(' '.join(map(repr,map(float,p))) for p in Ps),text=True,capture_output=True).stdout.split('\n')
iu=[(i,j) for i in range(4) for j in range(i,4)]; e=0
for P,l in zip(Ps,out):
    v=list(map(float,l.split())); C,D,n2=parts(P); hi=np.arange(81)!=40; CD=np.einsum('kij,kj->ki',C,D)
    f=lambda m:(np.einsum('k,kij,klj->il',m/n2,C,C.conj())-np.einsum('k,ki,kl->il',m/n2**2,CD,CD.conj()))*81
    g=np.exp(1j*P)-1; A=C[40]@C[40].conj().T*81-f(hi*1.); B=np.eye(4)*(abs(g)**2).sum()*(1/n2).sum()*(2-1/n2[40])-f(np.ones(81))
    for M,w in ((A,v[:10]),(B,v[10:])):
        R=np.zeros((4,4)); 
        for (i,j),x in zip(iu,w): R[i,j]=R[j,i]=x
        F=np.diag(np.exp(1j*P/2)); e=max(e,abs(F.conj().T@M@F-R).max())
print("certificate matrices vs original path map, max difference (200 random P):",e)
