import math, numpy as np
from scipy.optimize import brentq
def Cp(N): return max(2/3*(N*N-1), 4/3*(N*N-1)*math.log(2*math.pi*math.sqrt(N))+16/N)
def K(N,L): return Cp(N)*((1+160*L/19)**2*(L*L+72*L)**2+2184*N**3*L*L)
def h2(eps):
    th=math.acos(1-eps); return (th-math.sin(th)*math.cos(th))/math.pi
# SU(3) Weyl integration of Haar{sigma<=eps}
M=1800
t=(np.arange(M)+0.5)*2*math.pi/M
T1,T2=np.meshgrid(t,t,indexing='ij'); T3=-T1-T2
def d2(a,b): return 2-2*np.cos(a-b)
dens=d2(T1,T2)*d2(T2,T3)*d2(T1,T3)
dens/=dens.sum()
sig=1-(np.cos(T1)+np.cos(T2)+np.cos(T3))/3
def h3(eps): return dens[sig<=eps].sum()
def eps0(N,r,tau):
    Delta=2*(2*r+1)**4*math.exp(-tau)
    h=h2 if N==2 else h3
    target=0.5*math.exp(-Delta)
    f=lambda e:h(e)-target
    return brentq(f,1e-9,0.999 if N==2 else 1.5,xtol=1e-12)
def betaD(N,L,e0):
    f=lambda lb: K(N,L)*(1+lb*math.log(10))/10**lb - e0/2
    return brentq(f,0.0,40.0)
rows=[(2,3,0,1),(2,3,0,3),(2,3,1,3),(2,6,0,1),(3,3,0,1),(3,3,1,3)]
print("N L (r,tau)  K(N,L)      eps0     log10 betaD")
for N,L,r,tau in rows:
    e0=eps0(N,r,tau)
    print(N,L,(r,tau),"%.3e"%K(N,L),"%.4g"%e0,"%.4f"%betaD(N,L,e0))
