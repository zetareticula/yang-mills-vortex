"""SU(2) gauge theory on a circle of length s, Wilson action, spacing a=2^-k, two dimensions.
Winding-loop mass per N^-2: u(beta)^(s t/a^2), u=I_2/I_1. With beta=4/(g^2 a^2) it tends to
exp(-g^2 (3/4) s t/2)>0. With beta growing slower it is positive for every k and tends to 0."""
import math
def u(b):                         # I_2(b)/I_1(b), backward recurrence
    n=int(40*b**.5)+200; r=b/(n+math.sqrt(n*n+b*b))
    for m in range(n,1,-1): r=1/(2*m/b+r)
    return r
g=s=t=1.0
print("limit exp(-3/8) = %.8f"%math.exp(-.375))
for k in range(0,8):
    a=2.0**-k;n=round(s*t/a/a)
    print(k,n,"beta=4/a^2: %.8f"%(u(4/a/a)**n),"  beta=4/a: %.3e"%(u(4/a)**n))
