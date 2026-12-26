"""Lowest transverse eigenvalue of the exact Gaussian Schur complement (units of beta) vs coarse torus side nc.
Linearized 19-path map, L=3, d=4, quadratic Wilson action S=1/2|dA|^2, Fourier blocks."""
import numpy as np, itertools
S=[r for r in itertools.product([-1,0,1],repeat=3) if sum(map(abs,r))<=2]
def Keff(P):
    ps=[(np.array(P)+2*np.pi*np.array(k))/3 for k in itertools.product(range(3),repeat=4)]
    K=np.zeros((324,324),complex); C=np.zeros((4,324),complex)
    for j,p in enumerate(ps):
        D=np.exp(1j*p)-1
        K[4*j:4*j+4,4*j:4*j+4]=np.vdot(D,D).real*np.eye(4)-np.outer(D,D.conj())   # d*d on 1-forms
        for mu in range(4):
            T=[n for n in range(4) if n!=mu]
            for r in S:
                y=np.zeros(4); st=[(T[i],r[i]) for i in range(3) if r[i]]
                for (n,s) in st+[(mu,1)]*3+[(n,-s) for n,s in reversed(st)]:
                    if s>0: C[mu,4*j+n]+=np.exp(1j*p@y)/19/9; y[n]+=1
                    else: y[n]-=1; C[mu,4*j+n]-=np.exp(1j*p@y)/19/9
    # min 1/2 A*KA subject to CA=B : background part of the KKT inverse
    M=np.block([[K,C.conj().T],[C,np.zeros((4,4))]])
    X=np.linalg.lstsq(M,np.vstack([np.zeros((324,4)),np.eye(4)]),rcond=1e-11)[0]
    A=X[:324]; assert np.abs(C@A-np.eye(4)).max()<1e-7
    E=A.conj().T@K@A; return (E+E.conj().T)/2
def low(P): return np.linalg.eigvalsh(Keff(P))[1]   # [0] is the coarse gauge direction
allP=[2*np.pi*np.array(k)/2 for k in itertools.product(range(2),repeat=4) if any(k)]
print("nc=2, all momenta: min",round(min(low(P) for P in allP),4),"(manuscript 7.88)")
allP=[2*np.pi*np.array(k)/3 for k in itertools.product(range(3),repeat=4) if any(k) and sorted(k)==list(k)]
print("nc=3, all momenta up to permutation: min",round(min(low(P) for P in allP),4))
for nc in (2,3,4,6,8,16,32,64):
    P=[2*np.pi/nc,0,0,0]; e=low(P); print(nc,round(e,5),"ratio to (2pi/nc)^2:",round(e/P[0]**2,4))
# companion quantities: (a) K_eff relative to the coarse Wilson form; (b) smallest positive fibre eigenvalue of PKP
def parts(P):
    ps=[(np.array(P)+2*np.pi*np.array(k))/3 for k in itertools.product(range(3),repeat=4)]
    K=np.zeros((324,324),complex); C=np.zeros((4,324),complex)
    for j,p in enumerate(ps):
        D=np.exp(1j*p)-1
        K[4*j:4*j+4,4*j:4*j+4]=np.vdot(D,D).real*np.eye(4)-np.outer(D,D.conj())
        for mu in range(4):
            T=[n for n in range(4) if n!=mu]
            for r in S:
                y=np.zeros(4); st=[(T[i],r[i]) for i in range(3) if r[i]]
                for (n,s) in st+[(mu,1)]*3+[(n,-s) for n,s in reversed(st)]:
                    if s>0: C[mu,4*j+n]+=np.exp(1j*p@y)/171; y[n]+=1
                    else: y[n]-=1; C[mu,4*j+n]-=np.exp(1j*p@y)/171
    return K,C
def fib(P):
    K,C=parts(P); Q=np.eye(324)-C.conj().T@np.linalg.solve(C@C.conj().T,C)
    w=np.linalg.eigvalsh(Q@K@Q); return w[w>1e-9].min()
def rel(P):
    D=np.exp(1j*np.array(P))-1; W=np.vdot(D,D).real*np.eye(4)-np.outer(D,D.conj())
    u,s,_=np.linalg.svd(W); U=u[:,:3]/np.sqrt(s[:3]); return np.linalg.eigvalsh(U.conj().T@Keff(P)@U).min()
print("nc | min K_eff/coarse Wilson | min fibre eigenvalue (all momenta, up to permutation)")
for nc in (2,3,4,6):
    Ps=[2*np.pi*np.array(k)/nc for k in itertools.product(range(nc),repeat=4) if sorted(k)==list(k)]
    print(nc,round(min(rel(P) for P in Ps if any(P)),4),round(min(fib(P) for P in Ps),4))
p=lambda nc:2*np.pi/nc/3
for nc in (3,4,8,64): assert low([2*np.pi/nc,0,0,0])<=36*np.sin(p(nc)/2)**2/((9+10*np.cos(p(nc)))/19)**2+1e-9
print("trial-field upper bound holds")
