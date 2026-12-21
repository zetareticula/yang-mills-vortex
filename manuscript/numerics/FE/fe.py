# (1) Haar measure h_2(delta) of {sigma(V)<=delta} in SU(2): sigma=1-cos(theta), density (2/pi) sin^2(theta).
# (2) Threshold beta_* above which FE is FALSE at the first blocking scale (Prop w:prop:FEfalse), N=2, L=3.
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
def h2(d):
    t0=np.arccos(1-d); return (2/np.pi)*quad(lambda t: np.sin(t)**2,0,t0)[0]
for d in (0.05,0.1,0.25,0.5,1.0):
    print(f'delta={d}: h_2={h2(d):.4e}, kappa_delta=1/4 log(1/h)={0.25*np.log(1/h2(d)):.4f}')
N=2; nG=3; Cp=3.19e4; Vcb=9**4   # chessboard block side 9 lattice units
def excess(beta,delta): return beta*delta/Cp - Vcb*(4*nG*(0.5*np.log(beta)+np.log(2*np.pi*np.sqrt(N)))+48/N)
for d in (0.5,1.0):
    b=brentq(lambda lb: excess(np.exp(lb),d), 5, 60); print(f'delta={d}: chessboard base for disorder < 1 iff beta > {np.exp(b):.3e}')
