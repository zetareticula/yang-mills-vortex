# exact check, SU(2)-type layer: random couplings |J|<=b on a 2x3 periodic-free Ising patch, against the ferromagnet at b
import itertools,random,math
random.seed(3);S=[(x,y,z) for x in range(2) for y in range(3) for z in range(2)];ix={s:i for i,s in enumerate(S)}
E=[(ix[s],ix[t]) for s in S for d in range(3) for t in [tuple(a+(i==d) for i,a in enumerate(s))] if t in ix]
conf=list(itertools.product((1,-1),repeat=len(S)))
def cor(J,a,b):
    n=d=0
    for c in conf:
        w=math.exp(sum(j*c[p]*c[q] for j,(p,q) in zip(J,E)));d+=w;n+=w*c[a]*c[b]
    return n/d
w=0
for _ in range(12):
    b=random.uniform(.05,1.2);J=[random.uniform(-b,b) for _ in E];a,c=random.sample(range(len(S)),2)
    w=max(w,abs(cor(J,a,c))/cor([b]*len(E),a,c))
print('max |<xy>_J| / <xy>_ferro =',round(w,4))
