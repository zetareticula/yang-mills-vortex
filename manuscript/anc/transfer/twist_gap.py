# adjoint covariant Laplacian on Z_M^2 (transverse torus) in the clock/shift background: bottom of the spectrum versus 4 sin^2(pi/(N M))
import numpy as np
def run(N,M,eta=0,seed=0):
    w=np.exp(2j*np.pi/N);C=np.diag(w**np.arange(N));S=np.roll(np.eye(N),1,0).astype(complex)
    rng=np.random.default_rng(seed);D=N*N;n=M*M*D;H=np.zeros((n,n),complex)
    def u():
        if eta==0:return np.eye(N)
        A=rng.normal(size=(N,N))+1j*rng.normal(size=(N,N));A=(A+A.conj().T)/2;A-=np.trace(A)/N*np.eye(N);A*=eta/np.linalg.norm(A,2)
        e,v=np.linalg.eigh(A);return (v*np.exp(1j*e))@v.conj().T
    for x in range(M):
        for y in range(M):
            i=x*M+y
            for (X,Y,G) in((x+1,y,C if x==M-1 else np.eye(N)),(x,y+1,S if y==M-1 else np.eye(N))):
                j=(X%M)*M+Y%M;V=u()@G;A=np.kron(V,V.conj()) # Phi -> V Phi V^dagger
                H[i*D:(i+1)*D,i*D:(i+1)*D]+=np.eye(D);H[j*D:(j+1)*D,j*D:(j+1)*D]+=np.eye(D)
                H[i*D:(i+1)*D,j*D:(j+1)*D]-=A;H[j*D:(j+1)*D,i*D:(i+1)*D]-=A.conj().T
    # project out the identity (singlet) direction
    v=np.eye(N).reshape(-1)/N**.5;P=np.eye(D)-np.outer(v,v);Q=np.kron(np.eye(M*M),P);e=np.linalg.eigvalsh(Q@H@Q+100*(np.eye(n)-Q));return e[0]
for N,M in((2,2),(2,4),(3,2),(3,3),(3,4)):
    g=4*np.sin(np.pi/(N*M))**2;print(N,M,'adjoint bottom %.6f formula %.6f'%(run(N,M),g))
for eta in(.005,.01,.02):print('SU(3) M=3 eta',eta,'bottom %.4f >= %.4f'%(run(3,3,eta),4*np.sin(np.pi/9)**2-8*eta))
