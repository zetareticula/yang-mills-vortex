# (P1) for one link: law exp(beta Re Tr(U A^*)) dU given the staples A. Section 20.63.
# SU(2): density e^{k cos t} sin^2 t on [0,pi]; spectral gap of the generator on S^3 (radial and l=1 sectors) for all k
import numpy as np
from scipy.linalg import eigh
def gap_su2(k,n=3000):
    from scipy.linalg import eigh_tridiagonal
    top=min(np.pi,np.sqrt(1400/max(k,1e-9)));h=top/n;t=(np.arange(n)+.5)*h;te=np.arange(1,n)*h
    L=lambda u:k*(np.cos(u)-1)+2*np.log(np.sin(u))
    out=[]
    for l in(0,1):
        d=np.zeros(n);r=np.exp(L(te)-L(t[:-1]))/h**2;q=np.exp(L(te)-L(t[1:]))/h**2
        d[:-1]+=r;d[1:]+=q;d+=l*(l+1)/np.sin(t)**2
        ee=-np.exp(L(te)-(L(t[:-1])+L(t[1:]))/2)/h**2
        v=eigh_tridiagonal(d,ee,select='i',select_range=(0,1))[0];out.append(v[1] if l==0 else v[0])
    return min(out)
print("SU(2) gap on the unit S^3 (Haar: 3):",[(k,round(gap_su2(k),3)) for k in(0,.5,1,2,4,8,16,64,256)])
# SU(3): staples 3*1 and 3*z: A=3(1+z). action per beta f=Re Tr(U A^*)/3 on the maximal torus; two equal maxima 1 and z
z=np.exp(2j*np.pi/3);A=1+z;g=np.linspace(-np.pi,np.pi,361)
a,b=np.meshgrid(g,g,indexing='ij');c=-a-b
f=((np.exp(1j*a)+np.exp(1j*b)+np.exp(1j*c))*np.conj(A)).real
print("SU(3): max of Re Tr(U A*)",f.max(),"value at 1",3*np.conj(A).real,"value at z",(3*z*np.conj(A)).real)
# height of the best path from 1 to z inside the torus (minimax by union-find)
val=f.ravel();o=np.argsort(-val);par=-np.ones(val.size,int);n=361
def find(x):
    while par[x]!=x: par[x]=par[par[x]];x=par[x]
    return x
s=(180)*n+180;tix=np.argmin(abs(g-2*np.pi/3));e=tix*n+tix
for x in o:
    par[x]=x;i,j=divmod(x,n)
    for u,v2 in((i+1,j),(i-1,j),(i,j+1),(i,j-1)):
        q=(u%n)*n+(v2%n)
        if par[q]>=0: par[find(q)]=find(x)
    if par[s]>=0 and par[e]>=0 and find(s)==find(e): print("SU(3): pass height",val[x],"so barrier (per unit of beta*3/N) >=",f.max()-val[x]);break
