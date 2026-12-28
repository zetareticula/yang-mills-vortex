# D_t=2logZ(n)-logZ(2n) and the gap bound m >= (1/n) log 1/(e^D-1); exact transfer matrices.  Also the extensivity ratio K for the 2D Ising torus.
import numpy as np, itertools, math
def z2_3d(b,Ly,Lx=2):
    sites=[(x,y) for x in range(Lx) for y in range(Ly)];l=[(m,)+s for m in(0,1) for s in sites];ix={k:i for i,k in enumerate(l)};n=len(l)
    S=np.array(list(itertools.product((1,-1),repeat=n)),dtype=np.float32);w=lambda x,y:(x%Lx,y%Ly)
    sp=sum(S[:,ix[(0,)+w(x,y)]]*S[:,ix[(1,)+w(x+1,y)]]*S[:,ix[(0,)+w(x,y+1)]]*S[:,ix[(1,)+w(x,y)]] for x,y in sites)
    M=np.zeros((2**n,2**n))
    for h in itertools.product((1,-1),repeat=len(sites)-1):
        H=dict(zip(sites,(1,)+h));c=np.array([H[w(x,y)]*H[w(x+1,y) if m==0 else w(x,y+1)] for m,x,y in l],dtype=np.float32)
        M+=np.exp(b*((S*c)@S.T-n))
    M/=2**(len(sites)-1);e=np.exp(b*sp/2);return np.linalg.eigvalsh(e[:,None]*M*e[None,:])[::-1]
print('Z_2 gauge theory, 3D: exact gap and the bound from two partition functions')
for Ly in(2,3):
  for b in(.2,.4,.6,.76,1.0):
    e=z2_3d(b,Ly);r=np.clip(e/e[0],0,None);m=-math.log(r[1]);o=[]
    for n in(2,4,8,16,64):
        x=(r[1:]**n).sum();y=(r[1:]**(2*n)).sum();D=2*math.log1p(x)-math.log1p(y);o.append('%.3f'%(-math.log(math.expm1(D))/n if D>1e-300 else 9) if D<math.log(2) else '--')
    print(' 2x%d beta %.2f gap %.4f  bounds n=2,4,8,16,64:'%(Ly,b,m),*o)
def logZ(K,n,m): # Kaufman, n x m torus; returns log Z via logs
    g=[];s=math.cosh(2*K)/math.tanh(2*K)
    for l in range(2*n):
        c=s-math.cos(math.pi*l/n);g.append(math.acosh(max(c,1)))
    g[0]=2*K+math.log(math.tanh(K))
    def L(v,sg): # log prod of 2cosh or 2 sinh, with sign
        t=0;si=1
        for x in v:
            a=m*x/2;t+=abs(a)+ (math.log1p(math.exp(-2*abs(a))) if sg>0 else (math.log(-math.expm1(-2*abs(a))) if a else -1e9))
            if sg<0 and a<0:si=-si
        return t,si
    o=g[1::2];ev=g[0::2];T=[L(o,1),L(o,-1),L(ev,1),L(ev,-1)];M=max(t for t,_ in T);return n*m/2*math.log(2*math.sinh(2*K))-math.log(2)+M+math.log(sum(s*math.exp(t-M) for t,s in T))
# check
tot=0
for s in itertools.product((1,-1),repeat=12):
    a=np.array(s).reshape(3,4);tot+=math.exp(.3*((a*np.roll(a,1,0)).sum()+(a*np.roll(a,1,1)).sum()))
print('Kaufman check',math.log(tot),logZ(.3,3,4))
D=lambda K,n,m:2*logZ(K,n,m)-logZ(K,2*n,m) # doubling the first side
print('2D Ising, K_c=0.4407: D(L,L), K_ext=D(L;2s)/D(L;s), bound on m at n=L versus exact m, L=4,8,16,32')
for K in(.2,.3,.36,.4,.42,.44,.46):
    ex=-2*K-math.log(math.tanh(K))
    print(' K %.2f m_inf %.4f'%(K,ex),*['L=%d D=%.2e Kx=%.2f m>=%s;'%(L,D(K,L,L),D(K,L,2*L)/D(K,L,L),'%.3f'%(-math.log(math.expm1(D(K,L,L)))/L) if D(K,L,L)<math.log(2) else '--') for L in(4,8,16,32) if D(K,L,L)>1e-11])
