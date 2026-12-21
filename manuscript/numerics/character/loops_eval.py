# Exact symbolic Haar integration of the substituted word of a rectangular Wilson loop (fundamental rep, SU(N), N>=3 rules;
# letters must occur twice with opposite signs: glue (different traces) or split (same trace)).
import itertools, sys
from collections import Counter
import exact19 as E
import strips_symbolic as S
from loops_align import rect_links, n1_pass
def word_of(links):
    w=[]
    for (l,s) in links: w+=S.link_tok(l,s)
    return S.reduce_cyc(w)
def integrate(words):
    """words: list of cyclic words. returns (power of 1/N, [words of G letters]) or None if a letter is not pairable"""
    power=0
    words=[S.reduce_cyc(w) for w in words]
    while True:
        occ={}
        for i,w in enumerate(words):
            for k,t in enumerate(w):
                if t[0]=='M': occ.setdefault(t[1],[]).append((i,k,t[2]))
        if not occ: return power,words
        done=False
        for l,lst in occ.items():
            if len(lst)!=2 or lst[0][2]!=-lst[1][2]: 
                if len(lst)==1 or lst[0][2]==lst[1][2] if len(lst)==2 else True: return None
                continue
            (i,k1,s1),(j,k2,s2)=lst
            if i!=j:
                wi,wj=words[i],words[j]
                A=wi[k1+1:]+wi[:k1]; B=wj[k2+1:]+wj[:k2]
                new=S.reduce_cyc(A+B) if s1>0 else S.reduce_cyc(B+A)
                words=[w for q,w in enumerate(words) if q not in (i,j)]+[new]; power+=1; done=True; break
            else:
                w=words[i]
                if s1<0: (k1,s1),(k2,s2)=(k2,s2),(k1,s1)
                # Tr(m X m^-1 Y) = (1/N) Tr X Tr Y   with m at k1 (sign+), m^-1 at k2
                if k1<k2: X=w[k1+1:k2]; Y=w[k2+1:]+w[:k1]
                else:     X=w[k1+1:]+w[:k2]; Y=w[k2+1:k1]
                words=[ww for q,ww in enumerate(words) if q!=i]+[S.reduce_cyc(X),S.reduce_cyc(Y)]; power+=1; done=True; break
        if not done: return None
def classify(res):
    if res is None: return 'unpaired'
    p,ws=res
    ws=[w for w in ws if w]
    letters=[t[1:3] for w in ws for t in w]
    bonds=[t[1] for w in ws for t in w]
    distinct=len(set(bonds))==len(bonds)
    return (p,len(ws),len(bonds),'distinct bonds' if distinct else 'repeated bond')
if __name__=='__main__':
    maxr=int(sys.argv[1]); A=int(sys.argv[2]); E.set_maxr(maxr)
    summary=Counter()
    for (p,q) in itertools.combinations(range(4),2):
        for a in range(1,A):
            for b in range(1,A):
                for x in itertools.product(range(3),repeat=4):
                    links=rect_links(x,p,q,a,b)
                    ok,_,npv=n1_pass(links)
                    if not ok: continue
                    r=integrate([word_of(links)])
                    summary[(a,b,classify(r))]+=1
    for k in sorted(summary): print(k,summary[k])
