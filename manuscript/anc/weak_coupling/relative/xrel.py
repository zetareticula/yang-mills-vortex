import subprocess,sys; sys.path.insert(0,__import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)),'..','fibre')); from simple import *
A=[0,0,0,1,1,2];B=[1,2,3,2,3,3]
def R(P):
    C,D,n2=parts(P); g=np.exp(1j*np.array(P))-1; d=np.zeros((6,4),complex)
    for x in range(6): d[x,B[x]]+=g[A[x]]; d[x,A[x]]-=g[B[x]]
    Z=np.einsum('k,kij,klj->il',1/n2,C,C.conj())      # C already carries the factor 1/9
    return d@Z@d.conj().T
rng=np.random.default_rng(5);Ps=rng.uniform(.05,np.pi,(200,4));out=subprocess.run(['./dump'],input='\n'.join(' '.join(map(repr,map(float,p))) for p in Ps),text=True,capture_output=True).stdout.split('\n');e=0
for P,l in zip(Ps,out):
    M=np.zeros((6,6));M[np.triu_indices(6)]=list(map(float,l.split()));M=M+M.T-np.diag(np.diag(M)); e=max(e,abs(np.linalg.eigvalsh(M)-np.linalg.eigvalsh(R(P))).max())
print("certificate vs path map, eigenvalues max diff:",e)
g=np.linspace(0,np.pi,9);v=[(np.linalg.eigvalsh(R(P))[-1],P) for P in itertools.product(g,repeat=4) if any(P)];m=max(v);print("max of R:",m[0],np.round(m[1],3),"1/max",1/m[0]); print("near 0:",[round(np.linalg.eigvalsh(R(np.array(p)*.24))[-1],4) for p in ([1,1,1,1],[1,0,0,0],[.1,.1,0,.1])])
