import pickle, sys
from collections import Counter
import exact19 as X
import strips_symbolic as S
X.set_maxr(int(sys.argv[1])); K=int(sys.argv[2])
cls=pickle.load(open('/tmp/gen_%d_%d.pkl'%(int(sys.argv[1]),K),'rb'))
neutral=[]; allcls=0
for T in cls:
    if len(T)!=4: continue
    allcls+=1
    ws=[S.reduce_cyc(S.plaq_word(p)) for p in T]
    occ={}
    for w in ws:
        for t in w:
            if t[0]=='M': occ.setdefault(t[1],[]).append(t[2])
    if all(sum(v)==0 for v in occ.values()): neutral.append(T)
print('size-4 classes',allcls,'| every Haar letter has net charge 0 (needed for N>=3 in SU(N) when |net|<N):',len(neutral))
pickle.dump(neutral,open('/tmp/neutral_%s_%d.pkl'%(sys.argv[1],K),'wb'))
# shape: planes and geometry
pl=Counter()
for T in neutral: pl[tuple(sorted({(p[1],p[2]) for p in T}))]+=1
print(pl.most_common(10))
