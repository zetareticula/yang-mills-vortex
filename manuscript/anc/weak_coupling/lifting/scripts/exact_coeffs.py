# Exact (integer) computation of M_n = D^n R0^n and of the kernel of N_n N_n^*, N_n = D M_{n-1}.  No floating point until the final export.
import itertools, math
from fractions import Fraction as Fr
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
D={}                                             # 19*D : integers
for mu in range(4):
    T=[i for i in range(4) if i!=mu];c=0
    for t in itertools.product((-1,0,1),repeat=3):
        if sum(map(abs,t))<=2:
            c+=1;r=[0]*4
            for i,s in zip(T,t):r[i]=s
            for o,i,s in path(mu,r):
                d=D.setdefault((mu,i),{});d[o]=d.get(o,0)+s
    assert c==19
D={k:{o:w for o,w in d.items() if w} for k,d in D.items()}
def refine(z,nu):                                # 81*R0 at fine link (z,nu): [(coarse x, integer weight)]
    opts=[]
    for a in range(4):
        f=z[a]//3
        if a==nu:opts.append([(f,1)])
        else:
            r=z[a]-3*f;opts.append([(f,3-r)]+([(f+1,r)] if r else []))
    return [(tuple(q[0] for q in c),math.prod(q[1] for q in c)) for c in itertools.product(*opts)]
cache={}
def ref(z,nu):
    k=(z,nu)
    if k not in cache:cache[k]=refine(z,nu)
    return cache[k]
def compose(M):                                  # M_{n+1}=D M_n R0, scaled by (19*81)^{n+1}
    out={}
    for (mu,i),st in D.items():
        for o,w in st.items():
            for nu in range(4):
                for y,m in M.get((i,nu),{}).items():
                    z=tuple(o[a]+y[a] for a in range(4));d=out.setdefault((mu,nu),{})
                    for x,v in ref(z,nu):d[x]=d.get(x,0)+w*m*v
    return {k:{x:v for x,v in d.items() if v} for k,d in out.items()}
S=19*81
def norms(A,scale):                              # sup-norm and l1-norm of the kernel, exact
    r=[0]*4;c=[0]*4
    for (mu,nu),d in A.items():
        s=sum(abs(v) for v in d.values());r[mu]+=s;c[nu]+=s
    return Fr(max(r),scale),Fr(max(c),scale)
Dn=(Fr(117,19),Fr(max(sum(abs(w) for (m,i),d in D.items() if i==j for w in d.values()) for j in range(4)),19))
chk=norms(D,19);assert chk==Dn;print("||D||_inf=%s ||D||_1=%s (per fine link class; a fine link lies in one residue class, bound below)"%Dn)
# l1 norm of D as operator: for a fine link e, sum over coarse bonds |D(b,e)|: group offsets by residue mod 3
cl={}
for (mu,i),d in D.items():
    for o,w in d.items():k=(i,)+tuple(a%3 for a in o);cl[k]=cl.get(k,0)+abs(w)
D1=Fr(max(cl.values()),19);print("operator l1 norm of D:",D1,float(D1)," => ||D||_2^2 <=",float(Dn[0]*D1))
M={(i,i):{(0,0,0,0):1} for i in range(4)};n=0;prev=None;info=[]
rng=0
for n in range(1,14):
    # M is M_{n-1}, scaled by S^{n-1}; N = D M_{n-1}, scaled by 19*S^{n-1}
    N={}
    for (mu,i),st in D.items():
        for o,w in st.items():
            for nu in range(4):
                for y,m in M.get((i,nu),{}).items():
                    k=(tuple(o[a]+y[a] for a in range(4)),nu);d=N.setdefault(mu,{});d[k]=d.get(k,0)+w*m
    sc=(19*S**(n-1))**2;P={}
    byres={}
    for mu in range(4):
        for (z,nu),v in N[mu].items():
            if v:byres.setdefault((nu,)+tuple(a%3 for a in z),[]).append((mu,tuple(a//3 for a in z),v))
    for l in byres.values():
        for (m1,y1,v1) in l:
            for (m2,y2,v2) in l:
                # (NN^*)(0,m1; y,m2)=sum_e N(0,m1;e) N(y,m2;e), e=3*y1+res=3*(y+y2)+res
                y=tuple(y1[a]-y2[a] for a in range(4));q=P.setdefault(y,[0]*16);q[4*m1+m2]+=v1*v2
    P={y:q for y,q in P.items() if any(q)}
    r=max(max(map(abs,y)) for y in P)
    for y,q in P.items():                          # hermitian symmetry, exact
        z=P[tuple(-a for a in y)];assert all(q[4*a+b]==z[4*b+a] for a in range(4) for b in range(4))
    absS=max(sum(Fr(sum(abs(q[4*a+b]) for b in range(4)),sc) for q in P.values()) for a in range(4))
    H=[[sum(Fr(abs(q[4*a+b]),sc)*sum(map(abs,y))**2 for y,q in P.items()) for b in range(4)] for a in range(4)]
    L2=max(sum(h) for h in H)                     # row-sum bound for the operator norm of the symmetric matrix H, exact
    with open(f"Pex{n}.txt","w") as f:
        f.write(f"{len(P)} {float(L2)*(1+1e-12):.17g} {float(absS)*(1+1e-12):.17g}\n")
        for y,q in sorted(P.items()):f.write(" ".join(map(str,y))+" "+" ".join("%.17g"%float(Fr(v,sc)) for v in q)+"\n")
    Mn=compose(M)
    diff={}
    for k in set(Mn)|set(M):
        for x in set(Mn.get(k,{}))|set(M.get(k,{})):
            v=Mn.get(k,{}).get(x,0)-S*M.get(k,{}).get(x,0)
            if v:diff.setdefault(k,{})[x]=v
    dn=norms(diff,S**n)[0];Rg=max(max(map(abs,x)) for d in Mn.values() for x in d)
    # M_n kills nothing on gradients: M_n grad = grad, checked exactly
    for mu in range(4):
        g={}
        for nu in range(4):
            for x,v in Mn.get((mu,nu),{}).items():
                g[x]=g.get(x,0)-v;e=tuple(x[a]+(a==nu) for a in range(4));g[e]=g.get(e,0)+v
        g={x:v for x,v in g.items() if v};u=tuple(int(a==mu) for a in range(4));assert g=={(0,0,0,0):-S**n,u:S**n}
    print("n=%d  P terms %d range %d  Lambda<=%.4f  sum|P|<=%.4f   ||M_%d-M_%d||=%.6e  range(M_%d)=%d  grad identity exact"%(n,len(P),r,float(L2),float(absS),n,n-1,float(dn),n,Rg),flush=True)
    M=Mn;last=dn;Mnorm=norms(M,S**n)[0]
# rigorous tail for n>13, from Delta_12=M_13-M_12
q=Fr(117,19)/9;tail=last+36*last*q/(1-q)
print("sum_{m>=12}||Delta_m||_inf <=",float(tail)," Mnorm",float(Mnorm))
import json
dM2=50*float(tail);D2=math.sqrt(float(Dn[0]*D1));M2=math.sqrt(float(Mnorm)*2500*float(Mnorm))
print("||D||_2<=",D2," crude ||dN||_2<=",D2*dM2)
json.dump(dict(tail=float(tail),D2=D2,dN2=D2*dM2),open("tail.json","w"))
