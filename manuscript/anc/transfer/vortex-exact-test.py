# exact test (Z_2 gauge theory, 3D torus L1 x 2 x 2) of  |<W>| <= [nu^a + nu^(1-a-|C|/#)]/(1+nu),  nu=(Z0-Z1)/(Z0+Z1), a=|A|/#, #=L1*L2 ; W = 1x1 and 2x1 loops in the (1,2) plane
import numpy as np, itertools
sl=[(m,x,y) for m in(0,1) for x in(0,1) for y in(0,1)]; ix={k:i for i,k in enumerate(sl)}   # links of a slice, m=0: direction 2, m=1: direction 3
S=np.array(list(itertools.product((1,-1),repeat=8)))
sp=sum(S[:,ix[(0,x,y)]]*S[:,ix[(1,(x+1)%2,y)]]*S[:,ix[(0,x,(y+1)%2)]]*S[:,ix[(1,x,y)]] for x in(0,1) for y in(0,1))
H=np.array(list(itertools.product((1,-1),repeat=4))) # links in direction 1 at the 4 sites
h=lambda k,x,y:k[2*(x%2)+(y%2)]
def T(b,tw,ins=None,D=1):  # one layer; ins(k,s,s') optional insertion
    M=np.zeros((256,256));P={k:S[:,ix[k]][:,None]*S[:,ix[k]][None,:] for k in sl}
    for k in H:
        E=np.zeros((256,256))
        for x in(0,1):
            for y in(0,1):
                E+=(tw if x==0 else 1)*P[(0,x,y)]*h(k,x,y)*h(k,x+1,y)+P[(1,x,y)]*h(k,x,y)*h(k,x,y+1)
        W=np.exp(b*E)
        if ins: W=W*h(k,1,0)*h(k,2,0)
        M+=W
    e=np.exp(b*sp/2);return e[:,None]*M*e[None,:]
bad=0
for L in(4,6,8):
  for b in(.1,.2,.4,.6,.76,.9,1.2,1.6,2.0):
    T0,T1=T(b,1),T(b,-1);p=lambda n:np.linalg.matrix_power(T0/T0.max(),n);c=T0.max()
    Z0=np.trace(p(L));Z1=np.trace(p(L-1)@T1/c);nu=(Z0-Z1)/(Z0+Z1);TI=T(b,1,1)/c;s=S[:,ix[(0,1,0)]].astype(float)
    n=2*L
    for r in(1,2):
        if 1-r/n-(2*r+2)/n<0: continue
        W=np.trace(np.diag(s)@np.linalg.matrix_power(TI,r)@np.diag(s)@p(L-r))/Z0
        B=(nu**(r/n)+nu**(1-r/n-(2*r+2)/n))/(1+nu);bad+=W>B+1e-12
        if L==8:print('L1=%d beta %.2f loop %dx1  W %.5f  bound %.5f  nu %.3e z=Z1/Z0 %.5f'%(L,b,r,W,B,nu,Z1/Z0))
print('violations',bad)
