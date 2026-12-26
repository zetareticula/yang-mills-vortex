# Brute-force check of the sums in Step 4 on finite tori, with artificially large rates (so that they fit): each stated bound must exceed the exact value.
import itertools, math, random
random.seed(4);bad=0;worst={}
for t in range(400):
    L=random.choice([5,9,14,23]);al=random.uniform(.2,1);kap=random.uniform(.1,1)*al;lam=1+kap;ah=math.log(lam)/24;R=random.choice([1,2,4])
    # d=2 slice of the torus embedded with the other coordinates 0 is enough to test distances; counts are tested in d=4 below
    X=[(random.randrange(L),random.randrange(L)) for _ in range(random.choice([1,2]))]
    td=lambda a,b:max(min((p-q)%L,(q-p)%L) for p,q in zip(a,b))
    P0=(random.randrange(L),random.randrange(L));C=[((P0[0]+i)%L,(P0[1]+j)%L) for i in (0,1) for j in (0,1)]
    D=min(td(x,c) for x in X for c in C)
    for c in itertools.product(range(L),repeat=2):
        k=min(td(c,x) for x in X);rho=min(td(c,q) for q in C);assert D<=k+rho
        j=0
        while 12*(j+1)<rho:j+=1
        assert lam**-j<=lam**(1-rho/12)+1e-12
        if k>R:
            lhs=math.exp(-al*max(k-R-2,0))*lam**-j;rhs=lam*math.exp(2*ah*(R+2))*math.exp(-ah*D)*math.exp(-ah*rho);assert lhs<=rhs*(1+1e-12);worst['tail']=max(worst.get('tail',0),lhs/rhs)
for L in (4,7,9,12):                                    # counts in d=4 on tori
    td=lambda a,b:max(min((p-q)%L,(q-p)%L) for p,q in zip(a,b));C=[(i,j,0,0) for i in (0,1) for j in (0,1)];n={};m={}
    for c in itertools.product(range(L),repeat=4):
        r=min(td(c,q) for q in C);n[r]=n.get(r,0)+1;r=td(c,(0,)*4);m[r]=m.get(r,0)+1
    assert all(v<=32*(2*r+1)**3 for r,v in n.items()) and all(v<=(2*r+1)**4 for r,v in m.items());worst[L]=max(v/(32*(2*r+1)**3) for r,v in n.items())
print("Step 4 distance inequality, (F1)-(F3) and the far-tail bound: no violation; largest ratios",worst)
N=2;w=8*math.sqrt(N)*22.74;C1=486*13**4*(24*w+9)**2;Cp=3.19e4;K=1;al=1;kap=al/(64*K*K*C1);ll=kap;S=16*K*K*C1
def cost(J):                                            # log of sum 32(2r+1)^3 lam^{1-r/12} by its integral, q=ll/12
    q=ll/12;R=12*J+4;I=32*math.exp(-q*R)*((2*R+1)**3/q+6*(2*R+1)**2/q**2+24*(2*R+1)/q**3+48/q**4)
    return 2*K*C1*S*math.exp(-ll*J)+K*S*I
lo,hi=1.,1e30
while hi/lo>1.01:
    m=math.sqrt(lo*hi);lo,hi=(m,hi) if cost(m)>1/(2*K*Cp) else (lo,m)
print("size of the constants for N=2, first step: C1=%.1e, log(lambda)=%.1e, J about %.0e cells/12"%(C1,ll,hi))
