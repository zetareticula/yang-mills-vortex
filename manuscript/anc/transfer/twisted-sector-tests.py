# Exact check of each inequality in the chain: Z2 gauge theory in d=3 on 3x3x(n), full spectra of the untwisted and twisted transfer matrices
import numpy as np
L=3;ln=lambda x,y,m:2*((x%L)*L+(y%L))+m;E=2*L*L;S=np.arange(1<<E)
bit=lambda l:(S>>l)&1
B=[bit(ln(x,y,0))^bit(ln(x+1,y,1))^bit(ln(x,y+1,0))^bit(ln(x,y,1)) for x in range(L) for y in range(L)]
G=[sum(1<<l for l in(ln(x,y,0),ln(x-1,y,0),ln(x,y,1),ln(x,y-1,1))) for x in range(L) for y in range(L)]
par=list(range(9));tree=[]
def r(i):
    while par[i]!=i:i=par[i]
    return i
for x in range(L):
    for y in range(L):
        for m,(u,v) in enumerate(((x+1,y),(x,y+1))):
            a,b=r(x*L+y),r((u%L)*L+v%L)
            if a!=b:par[a]=b;tree.append(ln(x,y,m))
rep=S[np.all([bit(l)==0 for l in tree],axis=0)];w=sum(bit(l) for l in range(E));bad=0;cases=0;worst={}
def chk(name,l,rr):
    global bad,cases
    cases+=1;bad+=l>rr*(1+1e-9)+1e-13
    if rr>1e-12:worst[name]=max(worst.get(name,0),l/rr)
for b in(.05,.1,.2,.3,.4,.5,.6,.7):
    f=np.exp(b*(E-2*w)).astype(float)
    for g in G:f=.5*(f+f[S^g])
    K=f[rep[:,None]^rep[None,:]];ev=[]
    for t in(0,1):
        V=sum(1-2.*B[i][rep] for i in range(1,9))+(1-2*t)*(1-2.*B[0][rep]);h=np.exp(b*V/2);ev.append(np.clip(np.linalg.eigvalsh(h[:,None]*K*h[None]),0,None)[::-1])
    l0=ev[0][0];p0,p1=ev[0]/l0,ev[1]/l0
    x0=lambda n:(p0[1:]**n).sum();xt=lambda n:((p1[1:]/p1[0])**n).sum();F=lambda n:np.log((p0**n).sum()/(p1**n).sum());d=-np.log(p1[0])
    for n in range(1,13):
        chk('F>=0',-F(n),0);chk('n delta<=F(2n)+x0(n)',n*d,F(2*n)+x0(n))
        chk('x_tau<=(x0+n delta)e^{n delta}',xt(n),(x0(n)+n*d)*np.exp(n*d))
        for k in(2,4):chk('F(kn)<=kF+k x_tau+x0(kn)',F(k*n),k*F(n)+k*xt(n)+x0(k*n))
        # x in direction 1 for the torus 3x3xn is not computed here; the symmetric case n=3 is
    chk('1-R<=2x (n=3, cubic symmetry)',1-np.exp(-F(3)),2*x0(3))
    print('beta %.2f  delta %.3e  untwisted gap %.3f  twisted gap %.3f'%(b,d,-np.log(p0[1]),-np.log(p1[1]/p1[0])))
print('cases',cases,'violations',bad);print({k:round(float(v),4) for k,v in worst.items()})
