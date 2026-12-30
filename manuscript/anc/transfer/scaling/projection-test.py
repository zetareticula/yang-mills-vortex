# exact check of the mechanism of Theorem 20.342 in Z_2 gauge theory in three dimensions, spatial torus 3x3, time 1 periodic (n steps):
# <W(C)> for loops of several shapes, by transfer matrix with sources; norm of T_q against lambda_0
import numpy as np,itertools
Ls=3;S=[(x,y) for x in range(Ls) for y in range(Ls)];ix={s:i for i,s in enumerate(S)}
nl=2*Ls*Ls;l=lambda x,y,m:2*ix[(x%Ls,y%Ls)]+m;st=np.arange(1<<nl,dtype=np.int64)
sp=lambda b:1-2*((st>>b)&1)
def run(beta):
    V=sum(sp(l(x,y,0))*sp(l(x+1,y,1))*sp(l(x,y+1,0))*sp(l(x,y,1)) for x,y in S)
    eV=np.exp(beta*V/2)
    def K(v):
        for b in range(nl):
            w=v.reshape(-1,2,1<<b);a=w[:,0]*np.exp(beta)+w[:,1]*np.exp(-beta);c=w[:,0]*np.exp(-beta)+w[:,1]*np.exp(beta);v=np.stack([a,c],1).reshape(-1)
        return v
    masks=[sum(1<<b for b in {l(x,y,0),l(x,y,1),l(x-1,y,0),l(x,y-1,1)}) for x,y in S]
    def P(v,q): # projector on charge q (set of sites)
        for s,m in zip(S,masks): v=(v+(-1 if s in q else 1)*v[st^m])/2
        return v
    T=lambda v,q:P(eV*K(eV*v),q)
    def top(q):
        v=P(np.random.default_rng(0).random(1<<nl),q);v/=np.linalg.norm(v)
        for _ in range(60): w=T(v,q);lam=np.linalg.norm(w);v=w/lam
        return lam,v
    l0,Om=top(frozenset());E={}
    out=[]
    # loops given as list of (charge set, duration), spatial strings drawn along axis 1 or 2 between slices
    def string(q1,q2): # product of links joining the change of charge (vertical moves in y, or x)
        d=sorted(set(q1)^set(q2));m=0
        if not d: return m
        (x1,y1),(x2,y2)=d[0],d[-1]
        if len(d)==2:
            for x in range(min(x1,x2),max(x1,x2)): m|=1<<l(x,y1,0)
            for y in range(min(y1,y2),max(y1,y2)): m^=1<<l(x2,y,1)
        return m
    A,B,C,D=(0,0),(0,1),(0,2),(1,1)
    shapes={'2x1':[([A,B],2)],'L (1x2,1x1)':[([A,C],1),([A,B],1)],'T 1,2,1':[([A,B],1),([A,C],1),([A,B],1)],'bent':[([A,B],1),([A,D],2)]}
    for n,sh in shapes.items():
        v=Om.copy();q=[];bound=1
        for q2,dur in sh+[([],0)]:
            m=string(q,q2);par=np.ones(1<<nl);
            for b in range(nl):
                if m>>b&1: par=par*sp(b)
            v=v*par;q=q2
            for _ in range(dur): v=T(v,frozenset(q))/l0
            if dur:
                k=frozenset(q)
                if k not in E: E[k]=-np.log(top(k)[0]/l0)
                bound*=np.exp(-E[k]*dur)
        out.append((n,Om@v,bound))
    return out
for beta in(.2,.4,.6,.7):
    for n,w,b in run(beta): print(beta,n,"<W> %.5f"%w,"product bound %.5f"%b,"ok" if 0<=w<=b+1e-9 else "VIOLATION")
