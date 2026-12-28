# Lightest states on a periodic box: flux tubes winding once around one of the 3 spatial directions, Nambu-Goto ground energy, transverse momenta; D = 2 log(1+x_L) - log(1+x_2L).
import numpy as np
bs=[2.1768,2.2986,2.3726,2.4265];s=[.5149,.3667,.2879,.2388]   # Lucini, Teper, Wenger hep-lat/0307017, Table 1
f=lambda b:np.exp(np.interp(b,bs,np.log(s))) if b>=bs[0] else np.exp(np.log(s[0])+(b-bs[0])*(np.log(s[1]/s[0])/(bs[1]-bs[0])))
def x(n,L,r):
    E=r*r*L*np.sqrt(max(0,1-2*np.pi/3/(r*L)**2));k=2*np.pi/L*np.arange(-6,7);K=k[:,None]**2+k[None]**2
    return 3*np.exp(-n*np.sqrt(E*E+K)).sum()
if __name__=='__main__':
    for L,bb in((4,(1.9,2.0,2.1,2.2)),(6,(2.1,2.2,2.3))):
        for b in bb:r=f(b);print('L=%d beta %.2f a sqrt(sigma) %.3f%s  L sqrt(sigma) %.2f  flux-tube estimate of D %.4f'%(L,b,r,'*' if b<bs[0] else ' ',L*r,2*np.log1p(x(L,L,r))-np.log1p(x(2*L,L,r))))
    for u in(2.2,2.4,2.6,2.7,2.8,2.9,3.0,3.2):r=u/200;print('continuum shape: L sqrt(sigma)=%.1f D=%.4f'%(u,2*np.log1p(x(200,200,r))-np.log1p(x(400,200,r))))
    def xb(n,s,r):   # box with unequal spatial sides s
        t=0
        for i in range(3):
            l=s[i];E=r*r*l*np.sqrt(1-2*np.pi/3/(r*l)**2);o=[s[j] for j in range(3) if j!=i];k=[2*np.pi/q*np.arange(-8,9) for q in o];t+=np.exp(-n*np.sqrt(E*E+k[0][:,None]**2+k[1][None]**2)).sum()
        return t
    Db=lambda n,s,r:2*np.log1p(xb(n,s,r))-np.log1p(xb(2*n,s,r))
    for u in(3.4,3.8,4.0,4.2,4.3,4.4):r=u/200;print('L sqrt(sigma)=%.1f Theta=%.2e'%(u,sum(2**(3-j)*Db(200,[400]*j+[200]*(3-j),r) for j in range(4))))
