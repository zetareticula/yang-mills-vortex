"""Images of the 24 plaquettes of the reference cube under the site reflections partition the plaquettes of an even torus."""
import itertools
from collections import Counter
for n in((4,4,4,4),(4,6,4,8)):
    ref=[(x,a,b) for a in range(4) for b in range(a+1,4) for x in itertools.product((0,1),repeat=4) if x[a]==0==x[b]];assert len(ref)==24
    V=n[0]*n[1]*n[2]*n[3];C=Counter()
    for x,a,b in ref:
        I=set()
        for z in itertools.product(*map(range,n)):
            y=[]
            for i in range(4):
                if i in(a,b):y.append(z[i])                       # the unit interval [0,1] goes to [z,z+1]
                else:y.append((z[i]+(x[i] if z[i]%2==0 else 1-x[i]))%n[i])
            I.add((tuple(y),a,b))
        assert len(I)==V//4
        for p in I:C[p]+=1
    assert len(C)==6*V and set(C.values())=={1}
    print('torus',n,': 24 image sets of size V/4 partition the',6*V,'plaquettes')
