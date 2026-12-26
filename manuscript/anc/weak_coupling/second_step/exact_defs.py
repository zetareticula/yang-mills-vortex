import itertools
L=3
def path(mu,r):
    P=[];x=[0]*4;tr=[(i,r[i]) for i in range(4) if r[i]]
    for i,s in tr:
        if s>0:P.append((tuple(x),i,1));x[i]+=1
        else:x[i]-=1;P.append((tuple(x),i,-1))
    for k in range(L):P.append((tuple(x),mu,1));x[mu]+=1
    for i,s in reversed(tr):
        if s>0:x[i]-=1;P.append((tuple(x),i,-1))
        else:P.append((tuple(x),i,1));x[i]+=1
    y=[0]*4;y[mu]=L;assert x==y
    return P

def sten(mu):
    T=[i for i in range(4) if i!=mu]
    for t in itertools.product((-1,0,1),repeat=3):
        if sum(map(abs,t))<=2:
            r=[0]*4
            for i,q in zip(T,t):r[i]=q
            yield r
