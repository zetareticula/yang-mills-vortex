import os
HERE=os.path.dirname(os.path.abspath(__file__))
import math,numpy as np
exec(open(os.path.join(HERE,'finite-box-tests.py')).read().split("worst=0")[0])
def lam0(K,s):
    c=math.cosh(2*K)/math.tanh(2*K);g=sum(math.acosh(max(1,c-math.cos(math.pi*l/s))) for l in range(1,2*s,2))
    return s/2*math.log(2*math.sinh(2*K))+g/2
def f(K):
    n=4000;th=(np.arange(n)+.5)*math.pi/n;k=2*math.sinh(2*K)/math.cosh(2*K)**2
    return math.log(2*math.cosh(2*K))+np.log(.5*(1+np.sqrt(1-(k*np.sin(th))**2))).mean()/2
print('2D Ising: vacuum part L r_L, thermal part log(1+R_L), ratio (predicted 1 = (d-1) in d=2)')
for K,L in((.1,4),(.1,6),(.2,4),(.2,6),(.2,8),(.3,8),(.3,12),(.36,16),(.4,40)):
    r=L*(lam0(K,L)-L*f(K));x=logZ(K,L,L)-L*lam0(K,L);print('K=%.2f L=%2d  %.3e  %.3e  %.3f   leading L tanh^L=%.3e  rho^(L^2)-type tanh^(L^2)=%.1e'%(K,L,r,x,r/x,L*math.tanh(K)**L,math.tanh(K)**(L*L)))
