# spacing from the flow scale t0 (t^2 E = 0.1) against the two-loop law, SU(2)
import math
t0={2.3:.571,2.4:.974,2.5:1.82,2.6:3.57}
N=2;b0=11*N/(48*math.pi**2);b1=34*N*N/(3*(16*math.pi**2)**2)
la=lambda b:-b/(4*N*b0)+b1/(2*b0*b0)*math.log(b/(2*N*b0))
bs=sorted(t0)
for x,y in zip(bs,bs[1:]):
    d=.5*math.log(t0[y]/t0[x]);p=la(x)-la(y)
    print(f"{x}->{y}: measured log(a ratio) {d:.3f}, two-loop {p:.3f}, beta step per halving: measured {(y-x)*math.log(2)/d:.3f}, two-loop {(y-x)*math.log(2)/p:.3f}")
