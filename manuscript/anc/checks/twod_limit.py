"""Table w:tab:2dlimit: SU(2), Wilson action, g=1, A_2=1, A_1=2, beta=2/a^2."""
import numpy as np
from scipy.special import ive
a=lambda d,b:ive(d,b)/ive(1,b)     # normalized character coefficient of the d-dimensional representation, weight exp(beta Tr U/2)
def row(b,k):
    f=a(2,b)**k;return f,a(2,b)**k*(1+3*a(3,b)**k-4*a(2,b)**(2*k))
T={2:(.4331,.2819),8:(.4505,.2490),32:(.4668,.2437),128:(.4710,.2428),512:(.4720,.2426),2048:(.4723,.2426)}
for b,(x,y) in T.items():
    w,c=row(b,b//2);print('beta %5d  <W> %.4f  Cov %.4f'%(b,w,c));assert abs(w-x)<6e-5 and abs(c-y)<6e-5
e=np.exp(-.75);assert abs(e-.4724)<6e-5 and abs(e*(1+3*np.exp(-2)-4*np.exp(-1.5))-.2426)<6e-5
for k,x,y in((1,.43,.28),(4,3.5e-2,3.5e-2),(16,1.5e-6,1.5e-6),(64,5.5e-24,5.5e-24),(256,9e-94,9e-94)):
    w,c=row(2,k);print('beta 2, k_2 %4d  <W> %.2e  Cov %.2e'%(k,w,c));assert abs(w/x-1)<.06 and abs(c/y-1)<.06  # the table has one or two digits here
print('table reproduced')
