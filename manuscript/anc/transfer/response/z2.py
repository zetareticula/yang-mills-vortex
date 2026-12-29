# exact Z2 gauge theory in 3D, spatial torus 3x2, layer-homogeneous activation s: weight 1-s+s*w, w=exp(K(p-1))
import numpy as np, itertools
A,B=3,2;ns=A*B;nl=2*ns
idx=lambda x,y,m:2*((x%A)*B+y%B)+m
S=1-2*((np.arange(2**nl)[:,None]>>np.arange(nl))&1)
pl=np.stack([S[:,idx(x,y,0)]*S[:,idx(x+1,y,1)]*S[:,idx(x,y+1,0)]*S[:,idx(x,y,1)] for x in range(A) for y in range(B)],1)
# gauge average: act by flips
def had(v): # convolution kernel diag in characters; use character basis
    v=v.copy();h=1
    N=v.shape[0]
    while h<N:
        v=v.reshape(-1,2,h,*v.shape[1:]) if False else v
        a=v.reshape(N//(2*h),2,h,-1);v=np.concatenate([a[:,:1]+a[:,1:],a[:,:1]-a[:,1:]],1).reshape(N,-1);h*=2
    return v/np.sqrt(N)
pop=np.array([bin(i).count('1') for i in range(2**nl)])
cut=sum(1<<idx(0,y,0) for y in range(B)) # flips all 0-links at x=0: twist in (time,0)-plane
masks=[sum((1<<idx(x,y,m))^(1<<idx(x-(m==0),y-(m==1),m)) for m in(0,1)) for x in range(A) for y in range(B)]
ok=np.all([np.array([bin(i&k).count('1')%2==0 for i in range(2**nl)]) for k in masks],0) # Gauss law
phys=np.where(ok)[0];par=np.array([(-1)**bin(i&cut).count('1') for i in phys])
def spec(K,s):
    a=(1+np.exp(-2*K))/2;b=1-a;c0=1-s+s*a;c1=s*b
    d=np.sqrt(np.prod(c0+c1*pl,1));E=np.sqrt((2*c0)**(nl-pop[phys])*(2*c1)**pop[phys])
    H=np.eye(2**nl)[:,phys];H=had(H);M=(E[:,None]*(H.T@((d**2)[:,None]*H)))*E[None]
    out=[]
    for q in(1,-1):
        j=par==q;out.append(np.linalg.eigvalsh(M[np.ix_(j,j)]))
    return out
bad=0;cnt=0;mono=0
for K in(.2,.5,.8,1.2):
    prev={}
    for s in(.1,.3,.5,.7,.9,1.):
        e,o=spec(K,s);l0=max(e.max(),o.max());assert e.max()>=o.max()
        for n in(2,3,4,6,8,12):
            ze=((np.abs(e)/l0)**n).sum();zo=((np.abs(o)/l0)**n).sum();x=(np.sort(np.abs(e))[:-1]/l0)**n;x=x.sum()+zo;F=-np.log1p(-2*zo/(ze+zo))
            cnt+=1
            if F<-1e-12 or(x<1 and F>np.log1p(2*x/(1-x))*(1+1e-9)) or -np.log(zo/ze)<-np.log(x)-1e-9:bad+=1
            if n in prev and F<prev[n]-1e-12:mono+=1
            prev[n]=F
            if s==1. and n in(4,12):print('K=%.1f n=%d x=%.3e F_twist=%.3e F_flux=%.3f'%(K,n,x,F,-np.log(zo/ze)))
print('cases',cnt,'violations',bad,'monotonicity failures',mono)
