import math,random
bad=[0]*6; rev=0
for t in range(50000):
    Es=[random.uniform(.05,1)*10**random.uniform(-.5,1.2) for _ in range(random.randint(1,40))]
    f=lambda n:sum(math.exp(-n*e) for e in Es)
    h,x1,x2,x4=f(.5),f(1),f(2),f(4); R=(1+x2)**2/(1+x4); e=1e-9
    bad[0]+= R-1<x2-e                 # Lemma 1 as an inequality
    rev  += x2<(R-1)-e                # the claimed implication x2>=delta with delta=R-1
    bad[1]+= x2<math.sqrt(R)-1-e      # corrected implication
    C=(1+h)**2/(1+x1); bad[2]+= h>C-1+e
    bad[3]+= x2<x1**3/h**2-e          # Hoelder
    bad[4]+= x1*x1/x2>h*h/x1*(1+e)
    bad[5]+= min(Es)>2*math.log(h/x1)+e
print("violations of true statements",bad,"; claimed implication x2>=R-1 fails in",rev,"of 50000")
x=.5;print("one level x2=.5: R-1=",(1.5**2)/1.25-1)
for N in(2,3):
    b0=11*N/(48*math.pi**2);b1=34*N*N/(3*(16*math.pi**2)**2)
    print("N",N,"step 4N b0 log2",4*N*b0*math.log(2),"two-loop coefficient 2N b1/b0",2*N*b1/b0)
