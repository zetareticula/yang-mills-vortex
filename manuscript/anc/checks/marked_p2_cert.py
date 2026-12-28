"""The bond factor is invariant under every m closed on P#_b (L=6,7): all 19 paths acquire the same phase. Also dim Z, dim B, dim H^1 over F_2, F_3."""
import random
from stencil import *
random.seed(7)
def nullspace(rows,n,p):
    piv={};
    for r in rows:
        r=dict((k,v%p) for k,v in r.items() if v%p)
        while r:
            k=min(r)
            if k in piv:
                f=r[k];q=piv[k]
                for j,v in q.items():
                    w=(r.get(j,0)-f*v)%p
                    if w:r[j]=w
                    else:r.pop(j,None)
            else:
                i=pow(r[k],-1,p);piv[k]={j:v*i%p for j,v in r.items()};break
    return piv
for L in(6,7):
    mu=0;sel=[line_link(mu,r,2+(sum(map(abs,r))%2)) for r in offsets(mu)];Pl={q for s in tube(mu,L) for q in s}
    for x,d in sel:
        for nu in range(4):
            if nu!=d:
                for y in(x,step(x,nu,-1)):Pl.add((y,min(d,nu),max(d,nu)))
    assert len(Pl)==18*L+78
    links=sorted({(x,d) for q in Pl for x,d,_ in plaq_links(q)});ix={l:i for i,l in enumerate(links)};verts={x for x,_ in links}|{step(x,d,1) for x,d in links}
    for p in(2,3):
        rows=[]
        for q in Pl:
            r={}
            for x,d,s in plaq_links(q):r[ix[(x,d)]]=r.get(ix[(x,d)],0)+s
            rows.append(r)
        piv=nullspace(rows,len(links),p);dZ=len(links)-len(piv)
        inc=[]
        for l,i in ix.items():inc.append({l[0]:-1,step(l[0],l[1],1):1})
        dB=len(nullspace(inc,len(verts),p));assert (dZ,dB)==({6:(236,208),7:(255,227)}[L]),(dZ,dB)
        free=[i for i in range(len(links)) if i not in piv]
        for _ in range(200):
            m=[0]*len(links)
            for i in free:m[i]=random.randrange(p)
            for i in sorted(piv,reverse=True):m[i]=-sum(v*m[j] for j,v in piv[i].items() if j!=i)%p
            assert all(sum(v*m[i] for i,v in r.items())%p==0 for r in rows)
            ph={sum(s*m[ix[(x,d)]] for x,d,s in path(mu,r,L))%p for r in offsets(mu)};assert len(ph)==1
        print('L=%d over F_%d: dim Z=%d, dim B=%d, dim H^1=%d; 200 random closed m give one phase on all 19 paths'%(L,p,dZ,dB,dZ-dB))
