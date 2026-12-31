import math,numpy as np
b0=11*2/(48*math.pi**2);print("SU(2) prediction 4N b0 log2 = %.4f"%(4*2*b0*math.log(2)))
tc=[(2,1.87348),(4,2.2991),(8,2.5104)]
print("steps at fixed T_c:",[round(tc[i+1][1]-tc[i][1],4) for i in range(2)])
# a sqrt(sigma): published values, log-linear interpolation; box size 2^k a sqrt(sigma)=c
T=[(1.88,.773),(2.2,.469),(2.4,.266),(2.5115,.1768),(2.635,.1207),(2.74,.0911)]
B=np.array([t[0] for t in T]);Y=np.log([t[1] for t in T])
for c in (2.0,2.1,2.2):
    b=[float(np.interp(math.log(c/2**k)*-1,-Y,B)) for k in (2,3,4)];print("c",c,"beta_2,3,4 =",[round(x,3) for x in b],"steps",[round(b[i+1]-b[i],3) for i in range(2)],"beta_2-1.27 = %.2f"%(b[0]-1.27))
# root function and telescoping sum on random spectra
rng=np.random.default_rng(1);bad=0
for _ in range(500):
    E=np.sort(rng.uniform(.05,6,8));mu=rng.uniform(.03,3);g=lambda t:np.exp(-t*(E[E>=mu]-mu)).sum()-np.exp(t*(mu-E[E<mu])).sum()
    v=[g(t) for t in np.linspace(.1,200,400)];bad+=((min(v)<0)!=(E[0]<mu)) or any(np.diff(v)>1e-12)
    X=lambda t:math.log1p(np.exp(-t*E).sum());D=lambda t:2*X(t)-X(2*t);bad+=abs(X(1)-sum(2.**-(i+1)*D(2.**i) for i in range(12)))>1e-9
print("violations",bad)
