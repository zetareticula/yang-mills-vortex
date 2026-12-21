import sys, pickle
from collections import Counter
import exact19 as X
from exact19 import *
import strips_symbolic as S
from loops_eval import integrate
maxr=int(sys.argv[1]); K=int(sys.argv[2]); X.set_maxr(maxr)
cls=pickle.load(open('/tmp/gen_%d_%d.pkl'%(maxr,K),'rb'))
def shape(ws):
    L=[t for w in ws for t in w]
    bonds=[t[1] for t in L]
    nb=len(set(bonds)); rep= nb<len(bonds)
    multi_r=any(len({t[2] for t in L if t[1]==b})>1 for b in set(bonds))
    return (len(ws),len(L),nb,'repeat' if rep else 'distinct','multipath' if multi_r else 'onepath')
out=Counter(); ex={}
for T in cls:
    words=[S.plaq_word(p) for p in T]
    r=integrate(words)
    if r is None: key=(len(T),'unpaired (zero for N>=3; N=2 needs same-sign pairing)')
    else:
        pw,ws=r; ws=[w for w in ws if w]
        key=(len(T),)+shape(ws)
    out[key]+=1; ex.setdefault(key,T)
for k in sorted(out,key=str): print(k,out[k])
pickle.dump(ex,open('/tmp/gen_ex_%d_%d.pkl'%(maxr,K),'wb'))
