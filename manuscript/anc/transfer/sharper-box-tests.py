import os
HERE=os.path.dirname(os.path.abspath(__file__))
import math,sys,numpy as np
src=open(os.path.join(HERE,'finite-box-tests.py')).read().split("worst=0")[0];exec(src)
# G(d): d=D(L;(2L)^3) -> bound on D(2L;(4L)^3). e_r = D(2L; r sides 4L, others 2L)
def G(d,dim=4):
    e=[]
    for r in range(dim):
        a=2**r*d+sum(2**t*e[r-t] for t in range(1,r+1)); e.append(2*math.log1p(math.expm1(a)**2))
    return e
lo,hi=1e-6,.05
for _ in range(80):
    m=(lo+hi)/2
    if G(m)[-1]<m: lo=m
    else: hi=m
print('fixed point d*=%.6f =1/%.1f'%(lo,1/lo))
for q in(180,190,200,250):
    d=1/q;print('d=1/%d G/d^2=%.2f, c*d=%.3f, 1.01*? expm1(d)/d=%.4f'%(q,G(d)[-1]/d**2,G(d)[-1]/d,math.expm1(d)/d))
v=w=n=0
for K in np.arange(.1,.8,.01):
    for L in(2,3,4,6,8,12):
        d=D(K,L,2*L);e=G(d,2);t=[D(K,2*L,2*L),D(K,2*L,4*L)]
        for x,b in zip(t,e):
            if b>1e-11:n+=1;v+=x>b*(1+1e-9)+1e-10;w=max(w,x/b)
print('2D Ising: violations %d of %d, max ratio %.3f'%(v,n,w))
def F(n,s,M):
    k=[4*np.sin(np.pi*np.arange(x)/x)**2 for x in s];q=M*M+k[0][:,None,None]+k[1][None,:,None]+k[2][None,None,:]
    return 2*np.arctanh(np.exp(-n*2*np.arcsinh(np.sqrt(q)/2))).sum()
v=w=0
for L in(2,3,4,6):
    for M in(.8,1,1.2,1.5,1.8,2,2.5,3,4,5):
        e=G(F(L,(2*L,)*3,M)) if F(L,(2*L,)*3,M)<.02 else None
        if e:
            for r in range(4):
                x=F(2*L,[4*L]*r+[2*L]*(3-r),M);v+=x>e[r];w=max(w,x/e[r])
print('free field: violations',v,'max ratio %.3f'%w)
# flux tube + scalar glueball (m=3.8 sqrt sigma) estimate of D_0..D_3
def x(n,s,r):
    t=0
    for i in range(3):
        l=s[i];E=r*r*l*np.sqrt(max(0,1-2*np.pi/3/(r*l)**2));o=[s[j] for j in range(3) if j!=i];k=[2*np.pi/q*np.arange(-12,13) for q in o];t+=np.exp(-n*np.sqrt(E*E+k[0][:,None]**2+k[1][None]**2)).sum()
    k=[2*np.pi/q*np.arange(-12,13) for q in s];return t+np.exp(-n*np.sqrt((3.8*r)**2+k[0][:,None,None]**2+k[1][None,:,None]**2+k[2][None,None]**2)).sum()
for u in(1.9,2.2,2.5,2.8,3.05,3.5,4.3):
    r=u/100;Ds=[2*np.log1p(x(100,[200]*j+[100]*(3-j),r))-np.log1p(x(200,[200]*j+[100]*(3-j),r)) for j in range(4)]
    print('L sqrt s=%.2f D0..D3 '%u+' '.join('%.2e'%q for q in Ds),'Theta/D0 %.1f'%(sum(2**(3-j)*Ds[j] for j in range(4))/Ds[0]))
