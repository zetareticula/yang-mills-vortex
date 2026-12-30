# HEURISTIC size of the box D_3=1/45 for SU(2) from continuum spectrum (units of sqrt(sigma)); torelon: closed string (Nambu-Goto)
import numpy as np
from scipy.optimize import brentq
m0,m2=3.78,5.45
def x(s,n): # box side s, spatial side 2s, time n*s
    f=0
    for mult,l in((3,2*s),(3,2*np.sqrt(2)*s),(1,2*np.sqrt(3)*s)): f+=mult*np.exp(-n*s*np.sqrt(max(l*l-2*np.pi/3,0)))
    return f+np.exp(-n*s*m0)+5*np.exp(-n*s*m2)
D=lambda s:2*np.log1p(x(s,1))-np.log1p(x(s,2))
s=brentq(lambda s:D(s)-1/45,1.2,3);print("ell*sqrt(sigma) =",s,"~",s*0.1973/0.44,"fm at sqrt(sigma)=440 MeV; D at half:",D(s/2+0) if s/2>.75 else None,"charged share",1-(np.exp(-s*m0)+5*np.exp(-s*m2))/x(s,1))
for k in range(1,6): print(k,"a sqrt(sigma) =",round(s/2**k,4))
