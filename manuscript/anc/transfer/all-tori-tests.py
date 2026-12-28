import os
HERE=os.path.dirname(os.path.abspath(__file__))
import math
exec(open(os.path.join(HERE,'finite-box-tests.py')).read().split("worst=0")[0])
# constants of the splitting recursion
A=[1.]
for r in(1,2,3):A.append(2**(r+1)+sum(2**t*A[r-t] for t in range(1,r+1)))
print('A_r/xi:',A,' step at 1e-4: %.4e'%(math.expm1(A[3]*1e-4)**2),' c=%.1f'%(math.expm1(A[3]*1e-4)**2/1e-8))
d=.005;h=0;v=[]
while h<7:v.append((155*d)**(2**h)/155);h+=1
print('D_3(L_h) from 1/200:',['%.2e'%x for x in v],' 155 d^2:',['%.2e'%(155*x*x) for x in v])
# 2D Ising: X(n;s)=log(1+x)=lim  log Z(n)-n log lam0 ; split s=s'+s'' unequal, all rectangular tori
def lam0(K,s):
    c=math.cosh(2*K)/math.tanh(2*K);g=sum(math.acosh(max(1,c-math.cos(math.pi*l/s))) for l in range(1,2*s,2))
    return s/2*math.log(2*math.sinh(2*K))+g/2
X=lambda K,n,s:logZ(K,n,s)-n*lam0(K,s)
v1=v2=n1=0;w=0
for K in(.15,.2,.25,.3,.33,.36,.38):
    for L in(4,6,8,10):
        xi=max(X(K,L,s) for s in range(L,2*L+1))
        for s in range(2*L+1,4*L+1):
            x=X(K,L,s);n1+=1;v1+=x>6*xi+1e-11;w=max(w,x/(6*xi) if xi>1e-9 else 0)
print('Ising, one split direction, unequal pieces: violations %d of %d, largest ratio %.3f'%(v1,n1,w))
print('min X (must be >=0): %.2e'%min(X(K,n,s) for K in(.2,.38,.6) for n in(2,3,5,9) for s in(2,3,7)))
