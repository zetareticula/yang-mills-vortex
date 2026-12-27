# Exact 2D test: Z2 (or Z3) plaquette model, random couplings |K_p|<=b: |W(C)| = prod over D of |tanh K_p|. Bound e^{kappa|C|-2 eta A}.
import numpy as np
from math import exp,log,tanh
rng=np.random.default_rng(2); worst=-1e9; n=0; nonvac=0
for b in (1e-5,1e-4,1e-3,3e-3,1e-2):
  for R in (3,5,8,12,20):
    for T in (3,5,12,30):
      bd=min(k*2*(R+T)-2*(k-d*(1+exp(d)))*R*T for k in np.linspace(.02,6,900) if (d:=2*b*exp(4*k))<2 and k-d*(1+exp(d))>0)
      for t in range(20):
        K=b*np.ones(R*T) if t==0 else rng.uniform(.2*b,b,R*T); W=np.log(np.tanh(K)).sum(); n+=1; nonvac+=bd<0; worst=max(worst,W-bd)
print("cases",n,"with bound below 1:",nonvac,"max log W - log bound",worst)
