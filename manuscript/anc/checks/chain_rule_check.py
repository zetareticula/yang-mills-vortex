"""Tower identities of Theorem thm:exact on random finite models with nested partitions."""
import numpy as np
r=np.random.default_rng(5);mx=0
for _ in range(400):
    n=r.integers(8,60);base=r.random(n)+.01;S0=r.normal(size=n)*2;Y=r.normal(size=n)*r.choice([.3,2]);w=base*np.exp(-S0);Z0=w.sum();mu=w/Z0;muz=w*np.exp(-Y);Zz=muz.sum();muz=muz/Zz;z=Zz/Z0;F=-np.log(z)
    lab=np.arange(n);depth=r.integers(1,5);rk=np.exp(-Y);Yk=Y.copy();cond=lambda f,m,l:np.array([ (f*m)[l==c].sum()/m[l==c].sum() for c in l])
    E=[(mu@Y,muz@Y)];tot=0
    for k in range(depth):
        k_new=max(1,len(set(lab))//2);mp=dict(zip(sorted(set(lab)),r.integers(0,k_new,len(set(lab)))));new=np.array([mp[c] for c in lab])
        rn=cond(rk,mu,new);err=abs(rn-cond(np.exp(-Y),mu,new)).max();mx=max(mx,err/max(1,rn.max()),abs(mu@rn-z)/z)
        Yn=-np.log(rn);D=cond(Yk,mu,new)-Yn;assert D.min()>-1e-9;tot+=mu@D
        # D_k = relative entropy of the untwisted fibre measure of this step with respect to the twisted one
        for c in set(new):
            i=new==c;p=mu[i]/mu[i].sum();q=muz[i]/muz[i].sum();P={};Q={}
            for l,a,b in zip(lab[i],p,q):P[l]=P.get(l,0)+a;Q[l]=Q.get(l,0)+b
            mx=max(mx,abs(sum(P[l]*np.log(P[l]/Q[l]) for l in P)-D[i][0])/10)
        lab,rk,Yk=new,rn,Yn;E.append((mu@Yk,muz@Yk))
    P=[mu[lab==c].sum() for c in set(lab)];Q=[muz[lab==c].sum() for c in set(lab)]
    mx=max(mx,abs(mu@Y-F-tot-sum(p*np.log(p/q) for p,q in zip(P,Q)))/10)
    for (a,b),(c,d) in zip(E,E[1:]):assert b<=d+1e-9 and d<=F+1e-9 and F<=c+1e-9 and c<=a+1e-9
assert mx<1e-9;print('tower identities: 400 random models, largest error %.1e'%mx)
