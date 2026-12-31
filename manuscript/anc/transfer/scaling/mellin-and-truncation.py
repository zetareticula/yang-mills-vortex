import math
# 1. sign of the budget: E=1/(1+e), Z(s)=pi/sin(pi s) on 0<Re s<1, poles s=-n, residue (-1)^n
e=.1
for r in range(4):
    corr=sum((-1)**n*e**n for n in range(r+1))          # poles with Re s >= -r
    print("r",r,"error, poles -r<=Re s<=0: %.2e"%abs(1/(1+e)-corr),"next power %.0e"%e**(r+1))
# 2. double pole with zero simple residue: Z=1/(s+2)^2  <->  E=e^2 log(1/e) on (0,1)
n=200000;s=.7;u=[(i+.5)*60/n for i in range(n)]
print("double pole",sum(x*math.exp(-(s+2)*x) for x in u)*60/n,1/(s+2)**2)
# 3. a^2 g^2 with g^2~1/log(1/a): Z(s)=E1((s+2)log 2): log branch, (s+2)Z ->0
def E1(x):return -0.5772156649015329-math.log(x)-sum((-x)**k/(k*math.factorial(k)) for k in range(1,40))
for d in (1e-1,1e-3,1e-6): print("d",d,"d*Z",d*E1(d*math.log(2)),"Z+log d",E1(d*math.log(2))+math.log(d))
# 4. perturbative series of int exp(-x^2-g x^4): remainder at fixed g
g=.02;N=40001;h=16/(N-1)
Z=sum(math.exp(-x*x-g*x**4) for x in (-8+i*h for i in range(N)))*h/math.sqrt(math.pi)
S=0;out=[]
for r in range(0,41):
    S+=(-g)**r*math.gamma(2*r+.5)/(math.sqrt(math.pi)*math.factorial(r))
    if r in (0,4,8,12,16,20,30,40): out.append((r,"%.1e"%abs(Z-S)))
print(out)
# 5. two dimensions: total remainder after the first order, 4^k plaquettes
def u(b):
    n=int(40*b**.5)+200;r=b/(n+math.sqrt(n*n+b*b))
    for m in range(n,1,-1): r=1/(2*m/b+r)
    return r
for k in range(0,6): print(k,"%.3e"%(-4**k*math.log(u(4*4**k))-.375), end="; ")
