import numpy as np, math
b=.5
# 1. source errors g^{2p} in dg2/dt=b g2^2, run from k steps before the scale with g2=G; first-order response
def resp(k,p,G=1.0):
    # y=1/g2 : y_j=1/G+b*j, j steps before the end; amplification (g_end^2/g_j^2)^2
    return sum((G*(1/G+b*j))**2*(1/(1/G+b*j))**p for j in range(1,k+1))
for p in (2,3,4,5): print("error g^%d:"%(2*p),["%.3g"%resp(k,p) for k in (10,100,1000,10000)])
# 2. nonlinear check of the amplification
def flow(g2,n):
    for _ in range(n): g2=g2/(1-b*g2)
    return g2
k=200;g0=1/(1+b*k)
print("amplification numeric %.1f  formula %.1f"%((flow(g0*(1+1e-7),k)-flow(g0,k))/(g0*1e-7),(1/g0)**2), "in 1/g^2: %.6f"%((1/flow(g0*(1+1e-7),k)-1/flow(g0,k))/(1/(g0*(1+1e-7))-1/g0)))
# 3. coordinate y: y_{j-1}=y_j-b-c/y_j+rho ; drop c -> error grows like log k ; drop O(1/y^2) -> bounded
def start(k,c,d):
    y=1.0
    for _ in range(k): y=y+b+c/(y+b)+d/(y+b)**2
    return y
for k in (10,100,1000,10000,100000): print(k,"without c: %.3f"%(start(k,.3,.2)-start(k,0,.2)),"without d: %.4f"%(start(k,.3,.2)-start(k,.3,0)))
# 4. closure bound: scalar worst case and random tests
rng=np.random.default_rng(3);v=0
for _ in range(2000):
    M=40;U=rng.uniform(1,2);g=rng.uniform(0,.8);L=rng.uniform(0,(1-g)/U*.95);eta=1
    y=[0.]
    for m in range(1,M): y.append(U*sum(g**(m-n-1)*(eta*rng.uniform(0,1)+L*y[n]) for n in range(m)))
    v+=max(y)>U*eta/(1-g-U*L)+1e-9
print("violations geometric",v)
v=0
for _ in range(2000):
    M=40;U=rng.uniform(1,2);L=rng.uniform(0,.1,M);lam=rng.uniform(0,.1,M);y=[0.]
    for m in range(1,M): y.append(U*sum(lam[n]+L[n]*y[n] for n in range(m)))
    v+=max(y)>U*lam.sum()*math.exp(U*L.sum())+1e-9
print("violations Gronwall",v)
# 5. slab exponent
a=.01;l=1;m=2;n=math.floor(l/(2*a));print("slab factor",math.exp(-n*a*m),"claimed",math.exp(-l*m),"e^{-l m/2}",math.exp(-l*m/2))
