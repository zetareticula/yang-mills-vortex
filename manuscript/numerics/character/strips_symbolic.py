# Symbolic verification of the gluing structure for the 36 four-bond 3-plaquette strips:
# build the substituted words of the three plaquettes (letters: Haar links M, path holonomies G), and evaluate
# the Haar integral by repeated gluing  E Tr(X m) Tr(m^{-1} Y) = N^{-1} Tr(X Y)  with cyclic free reduction.
# Output: the resulting power of 1/N and the final cyclic G-word, for every class.
import pickle, itertools
from exact19 import *
from mc_strip import path_signed
def inv(w): return [(t[:-1]+(-t[-1],)) for t in reversed(w)]
def reduce_cyc(w):
    w=list(w); ch=True
    while ch and w:
        ch=False
        for i in range(len(w)):
            j=(i+1)%len(w)
            if len(w)>1 and w[i][:-1]==w[j][:-1] and w[i][-1]==-w[j][-1]:
                if j>i: w=w[:i]+w[j+1:]
                else: w=w[1:-1] if len(w)>2 else []
                ch=True; break
    return w
def link_tok(l,s):
    y,mu=l
    if not is_private(y,mu): return [('M',l,s)]
    x0,r=owner(y,mu); pl=path_signed(x0,mu,r); j=[i for i,(ll,sg) in enumerate(pl) if ll==l][0]
    P=[('M',ll,sg) for ll,sg in pl[:j]]; Q=[('M',ll,sg) for ll,sg in pl[j+1:]]
    rkey=tuple(sorted(r.items()))
    w=inv(P)+[('G',(x0,mu),rkey,+1)]+inv(Q)       # u = P^-1 G Q^-1
    return w if s>0 else inv(w)
def plaq_word(p):
    x,a,b=p
    return reduce_cyc(link_tok((x,a),1)+link_tok((add(x,E(a)),b),1)+link_tok((add(x,E(b)),a),-1)+link_tok((x,b),-1))
def evaluate(T):
    words=[plaq_word(p) for p in T]; power=0
    while True:
        # find Haar letter occurring once in word i (sign s) and once in word j!=i (sign -s), nowhere else
        occ={}
        for i,w in enumerate(words):
            for t in w:
                if t[0]=='M': occ.setdefault(t[1],[]).append((i,t[2]))
        if not occ: break
        done=False
        for l,lst in occ.items():
            if len(lst)==2 and lst[0][0]!=lst[1][0] and lst[0][1]==-lst[1][1]:
                (i,s),(j,_)=lst
                wi=words[i]; wj=words[j]
                ki=[k for k,t in enumerate(wi) if t[0]=='M' and t[1]==l][0]; kj=[k for k,t in enumerate(wj) if t[0]=='M' and t[1]==l][0]
                A=wi[ki+1:]+wi[:ki]; tokA=wi[ki]      # Tr(m^s A)
                B=wj[kj+1:]+wj[:kj]                   # Tr(m^-s B)
                # Tr(m A)Tr(m^-1 B)=1/N Tr(A B);  for s=-1 swap roles
                new=reduce_cyc(A+B) if s>0 else reduce_cyc(B+A)
                words=[w for k,w in enumerate(words) if k not in (i,j)]+[new]; power+=1; done=True; break
        if not done: return None,None
    return power,words
if __name__=='__main__':
    sols=pickle.load(open('/tmp/w/sols3.pkl','rb'))
    def bonds_of(S):
        B=set()
        for p in S:
            for (y,mu) in plaq_links(*p):
                if is_private(y,mu): x0,r=owner(y,mu); B.add((x0,mu))
        return B
    def canon(S):
        best=None
        for p in S:
            sh=tuple(-3*(c//3) for c in p[0]); T=tuple(sorted((add(q[0],sh),q[1],q[2]) for q in S))
            if best is None or T<best: best=T
        return best
    one=set(); four=set()
    for S in sols:
        (four if len(bonds_of(S))==4 else one).add(canon(S))
    print('translation classes: one bond',len(one),' four bonds',len(four))
    ok4=0
    for T in sorted(four):
        pw,ws=evaluate(T)
        if pw is None: print('FAIL gluing',T); continue
        w=ws[0] if len(ws)==1 else None
        g=[(t[1],t[2],t[3]) for t in w] if w else None
        okk = (pw==2 and len(ws)==1 and len(w)==4 and all(t[0]=='G' for t in w) and len({t[1] for t in w})==4)
        ok4+=okk
        if not okk: print('unexpected',T,pw,ws)
    print('four-bond strips with power N^-2 and a single trace of four G letters from four distinct bonds:',ok4,'of',len(four))
    # one-bond strips: what do they evaluate to?
    res=set()
    for T in sorted(one):
        pw,ws=evaluate(T); 
        res.add((pw,tuple(len(w) for w in ws) if ws else None, tuple(sorted({t[1] for w in ws for t in w})).__len__() if ws else None))
    print('one-bond strips: (power, word lengths, #bonds):',res)
