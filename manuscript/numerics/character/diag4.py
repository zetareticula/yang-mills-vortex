import pickle
from collections import Counter
import exact19 as X
import strips_symbolic as S
X.set_maxr(2)
cls=pickle.load(open('/tmp/gen_2_4.pkl','rb'))
pat=Counter()
for T in cls:
    if len(T)!=4: continue
    ws=[S.reduce_cyc(S.plaq_word(p)) for p in T]
    occ={}
    for i,w in enumerate(ws):
        for t in w:
            if t[0]=='M': occ.setdefault(t[1],[]).append(t[2])
    sig=tuple(sorted((len(v),sum(v)) for v in occ.values()))
    pat[tuple(sorted(Counter(sig).items()))]+=1
for k,v in pat.most_common(12): print(v,k)
