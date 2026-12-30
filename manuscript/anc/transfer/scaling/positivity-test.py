# (1) positivity alone cannot bound the energy: M equal levels at energy E, D(1)=1/45 kept exactly
# (2) for random spectra: r=x1^2/x2 <= x_half^2/x1, E1<=2 log(x_half/x1), and D(2) between its two bounds
import math,random
c=math.exp(1/45)
print("M, E, D(1), q(1), x_1, x_2, D(2), x_half")
for M in [1,10,10**3,10**6,10**12]:
    # (1+x)^2 = c (1+x^2/M)
    a=1-c/M;x=(-1+math.sqrt(1-a*(1-c))) / a if abs(a)>1e-15 else (c-1)/2
    E=math.log(M/x);x2=x*x/M;xh=math.sqrt(M*x)
    print(M,round(E,3),round(2*math.log1p(x)-math.log1p(x2),6),round((1+x2)/(1+x)**2,5),round(x,6),"%.2e"%x2,"%.2e"%(2*math.log1p(x2)-math.log1p(M*(x/M)**4)),"%.2e"%xh)
bad=0
for t in range(20000):
    Es=[random.uniform(.1,1)*10**random.uniform(-.5,1.5) for _ in range(random.randint(1,60))]
    f=lambda n:sum(math.exp(-n*e) for e in Es)
    h,x1,x2,x4=f(.5),f(1),f(2),f(4)
    D2=2*math.log1p(x2)-math.log1p(x4);e=1e-9
    lo=2*math.log1p(x2)-math.log1p(x2*x2)
    if x1*x1/x2>h*h/x1*(1+e) or min(Es)>2*math.log(h/x1)+e or D2<lo-1e-12 or D2>2*math.log1p(x2)+1e-12: bad+=1
    M1=1
    if min(Es)< -2*math.log(f(1/2))-e or min(Es)>2*(math.log(f(.5)**2/f(1))-math.log(f(.5)))+e: bad+=1
print("violations",bad)
