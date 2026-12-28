# Exact tests of the doubling theorem. Boxes B, B_j -> m_j B_j.  Claim: D_i(L; m_j L) <= 2^r * prod(m) * delta, r = number of extended directions, delta = max over boxes with sides L or 2L.
import math, itertools, numpy as np
def logZ(K,n,m): # Kaufman, 2D Ising torus
    g=[];s=math.cosh(2*K)/math.tanh(2*K)
    for l in range(2*n): g.append(math.acosh(max(s-math.cos(math.pi*l/n),1)))
    g[0]=2*K+math.log(math.tanh(K))
    def Lg(v,sg):
        t=0;si=1
        for x in v:
            a=m*x/2;t+=abs(a)+(math.log1p(math.exp(-2*abs(a))) if sg>0 else (math.log(-math.expm1(-2*abs(a))) if a else -1e9))
            if sg<0 and a<0:si=-si
        return t,si
    o=g[1::2];e=g[0::2];T=[Lg(o,1),Lg(o,-1),Lg(e,1),Lg(e,-1)];M=max(t for t,_ in T)
    return n*m/2*math.log(2*math.sinh(2*K))-math.log(2)+M+math.log(sum(s*math.exp(t-M) for t,s in T))
D=lambda K,n,m:2*logZ(K,n,m)-logZ(K,2*n,m)
worst=0;viol=0;cnt=0
for K in np.arange(.1,.8,.02):
    for L in(2,3,4,6,8):
        d=max(D(K,L,L),D(K,L,2*L))
        for m in(2,3,4,8,16):
            x=D(K,L,m*L);b=m*(D(K,L,L)+D(K,L,2*L));cnt+=1;viol+=x>b+1e-9;worst=max(worst,x/b if b>1e-9 else 0)
print('2D Ising: D(L;mL) <= m[D(L;L)+D(L;2L)]: violations %d of %d, largest ratio %.3f'%(viol,cnt,worst))
Kc=.5*math.log(1+2**.5)
print('ratio D(n;2s)/D(n;s) at K_c, elongated boxes:',['n=%d s=%d: %.3g'%(n,s,D(Kc,n,2*s)/D(Kc,n,s)) for n,s in((4,4),(8,4),(16,4),(24,4))])
def F(n,s,M): # free field, 4D, log excess; D
    k=[4*np.sin(np.pi*np.arange(x)/x)**2 for x in s];q=M*M+k[0][:,None,None]+k[1][None,:,None]+k[2][None,None,:]
    return 2*np.arctanh(np.exp(-n*2*np.arcsinh(np.sqrt(q)/2))).sum()
w=0;v=0
for L in(2,3,4):
    for M in(.05,.2,.5,1,2,3):
        d=max(F(L,(L*a,L*b,L*c),M) for a,b,c in((1,1,1),(2,1,1),(2,2,1),(2,2,2)))
        for m in itertools.combinations_with_replacement((1,2,4,8),3):
            r=sum(x>1 for x in m);x=F(L,tuple(L*y for y in m),M);b=2**r*np.prod(m)*d;v+=x>b;w=max(w,x/b)
print('free field 4D: violations %d, largest ratio %.3f'%(v,w))
t=lambda d:2*math.expm1(4096*d)**4
print('one step at delta=1e-5: %.3e'%t(1e-5),' c=%.4e c^(1/3)=%.0f'%(2*(math.expm1(.04096)/1e-5)**4,(2*(math.expm1(.04096)/1e-5)**4)**(1/3)))
