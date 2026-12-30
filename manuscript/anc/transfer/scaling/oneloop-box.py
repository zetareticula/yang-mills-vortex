# Section 20.64. One loop in a box with 't Hooft twist (1,1,1), SU(2): spatial torus side 2, time 1 and 2 (units of the box).
# free gluons: 3 colours with momentum shifts (0,1/2,1/2),(1/2,0,1/2),(1/2,1/2,0) times 2pi/side, 2 polarizations. No zero modes.
import numpy as np
def logB(E,n): return -2*np.log1p(-np.exp(-n*E)).sum()
sh=[(0,.5,.5),(.5,0,.5),(.5,.5,0)]
def lattice(L,s=None):
    out=[]
    for n in(L//2 if s=='h' else L,):
        pass
    k=np.arange(2*L);v={}
    for n in(L/2,L,2*L,4*L):
        t=0
        for a in sh:
            c=[4*np.sin(np.pi*(k+x)/(2*L))**2 for x in a];w=c[0][:,None,None]+c[1][None,:,None]+c[2][None,None,:]
            t+=logB(2*np.arcsinh(np.sqrt(w)/2),n)
        v[n/L]=t
    return v
def cont(K=24):
    k=np.arange(-K,K+1);v={}
    for n in(.5,1,2,4):
        t=0
        for a in sh:
            c=[(np.pi*(k+x))**2 for x in a];w=c[0][:,None,None]+c[1][None,:,None]+c[2][None,None,:];t+=logB(np.sqrt(w),n)
        v[n]=t
    return v
C=cont();print("continuum log bosonic trace at time 1/2,1,2,4:",{k:round(x,8) for k,x in C.items()})
def D(v): return 2*v[1]-v[2]
print("D(1) without vacua",D(C)," with the 2 twisted vacua: +log 2 =",D(C)+np.log(2)," S=exp(D(1/2)) =",np.exp(2*C[.5]-C[1]))
for L in(2,4,8,16,32,64):
    v=lattice(L);print("L",L,"D(1)-continuum %.3e"%(D(v)-D(C)),"times L^2 %.4f"%((D(v)-D(C))*L*L),"D(1/2)-cont %.3e"%((2*v[.5]-v[1])-(2*C[.5]-C[1])))
