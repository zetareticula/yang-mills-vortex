from math import sqrt, exp, log
import numpy as np
c0,c1,c2,c3=4/3,32/27,256/81,10240/729
w1=c0+2*c1; w2=6*c1+4*c2; w3=6*c1+24*c2+8*c3
for N in (2,3,4):
    t1=sqrt(N)*w1; t2=w1**2+sqrt(N)*w2; t3=2*w1**3+3*w1*w2+sqrt(N)*w3
    p1=t1/N; p2=t2/N+t1**2/N**2; p3=t3/N+3*t1*t2/N**2+t1**3/N**3
    P1=w1+sqrt(N)*p1; P2=w2+2*w1*p1+sqrt(N)*p2; P3=w3+3*w2*p1+3*w1*p2+sqrt(N)*p3
    k1=P1/sqrt(19); k2=(P1+P2)/19; k3=(P3+3*P2)/19**1.5+P1/19
    e1=1+k1; e2=1+2*k1+k2; e3=1+3*k1+3*k2+k3
    LH=228*sqrt(2)/sqrt(N)*(2*e3+6*e1*e2)
    m=0.9641; S=2.0
    best=None
    for a in np.linspace(1e-3, log(1+m/S)-1e-6, 200000):
        q=exp(-a); den=m-S*(exp(a)-1)
        R=(1+4*q*(1+q)/(1-q)**3+2*q/(1-q))/den
        if best is None or R<best[0]: best=(R,a)
    R,a=best; M=N*R
    Gk=6*sqrt(19)/N            # G = Gk * kappa
    kNK=1/(4*M**2*LH*Gk)       # M^2 L_H G <= 1/4
    # transfer: kappa(1+4 eta1 M Gk) <= kappa0
    a2=P2/19+P1/sqrt(19); kappa0=0.9641/(2*(18+114*a2))
    kTR=kappa0/(1+4*e1*M*Gk)
    ks=min(kNK,kTR); th1=ks**2/(2*N)
    print(N, f"P1={P1:.3f} P2={P2:.2f} P3={P3:.1f} eta=({e1:.2f},{e2:.2f},{e3:.1f}) LH={LH:.3g} alpha={a:.3f} R={R:.1f} M={M:.3g} kNK={kNK:.3g} kTR={kTR:.3g} kappa0={kappa0:.3g} theta1={th1:.3g} rho_c={0.9641/(2*N*LH):.3g}")
print("theta' and volume bound")
for N,(kNK,LH) in {2:(7.18e-14,5.07e4),3:(6.26e-14,3.88e4),4:(5.64e-14,3.23e4)}.items():
    rho=0.9641/(2*N*LH); x=rho/(12*sqrt(19))  # 6*sqrt19*(sqrt(2Nth1)+sqrt(2Nth'))<=rho/2
    s=x-kNK; thp=s*s/(2*N); th1=kNK**2/(2*N)
    print(N, f"theta'={thp:.3g} |P_Lambda|<{thp/th1:.3g} plaquettes")
