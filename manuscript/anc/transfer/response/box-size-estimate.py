# HEURISTIC: x_L on (2L)^3 from a free gas of the lightest glueballs and winding flux tubes; y=L*sqrt(sigma)
from math import *
def x(y,gl,nf):
    g=sum(d*8*y**3*(m/(2*pi*y))**1.5*exp(-m*y) for m,d in gl)
    # winding tube of length 2L: energy sigma*2L-pi/(3*2L), mass=energy, moves in 2 transverse directions over (2L)^2
    E=2*y-pi/(6*y);f=3*nf*4*y*y*(E/(2*pi*y))*exp(-E*y);return g,f
for name,gl,nf in(('SU(2)',[(3.78,1),(5.45,5)],1),('SU(3)',[(3.405,1),(4.89,5)],2)):
    lo,hi=1.,4.
    for _ in range(60):
        m=(lo+hi)/2;s=sum(x(m,gl,nf));D=2*log(1+s)
        if D>1/45:lo=m
        else:hi=m
    print(name,'L*sqrt(sigma)=%.2f'%lo,'glueballs %.4f tubes %.4f'%x(lo,gl,nf),' L=%.2f fm, box side 2L=%.2f fm (sqrt sigma=440 MeV)'%(lo*.1973/.44,2*lo*.1973/.44),' m0*L=%.2f'%(gl[0][0]*lo))
    for y in(1.5,2,2.5):print('   y=%.1f D~%.4f'%(y,2*log(1+sum(x(y,gl,nf)))))
print('log(45/43)=%.5f, e^{1/90}-1=%.6f'%(log(45/43),expm1(1/90)))
