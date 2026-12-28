"""Dual-path lemma on a 6x5x4x3 torus: 300 random dual paths, all six orientations, loops including wrapping rectangles."""
import itertools,random
random.seed(1);n=(6,5,4,3)
for tr in range(300):
    N=random.choice((2,3,4,5,6));mu,nu=random.sample(range(4),2);a,b=n[mu],n[nu]
    m={};f=(random.randrange(a),random.randrange(b));p=f;steps=random.randrange(1,40)
    for _ in range(steps):   # edge crossed between faces; edge (x,dir) of the (mu,nu)-torus, face at x has corners x..x+1
        d,s=random.choice(((0,1),(0,-1),(1,1),(1,-1)))
        if d==0:
            e=((p[0]+(s>0))%a,p[1]);q=((p[0]+s)%a,p[1]);m[(e,1)]=m.get((e,1),0)+(1 if s>0 else -1)
        else:
            e=(p[0],(p[1]+(s>0))%b);q=(p[0],(p[1]+s)%b);m[(e,0)]=m.get((e,0),0)+(-1 if s>0 else 1)
        p=q
    g=p
    def c(x,d):   # pull-back cochain on the 4D link (x,d)
        if d not in(mu,nu):return 0
        return m.get(((x[mu],x[nu]),0 if d==mu else 1),0)
    def sh(x,d,k=1):y=list(x);y[d]=(y[d]+k)%n[d];return tuple(y)
    for x in itertools.product(*map(range,n)):
        for i in range(4):
            for j in range(i+1,4):
                A,B=(i,j) if {i,j}!={mu,nu} else (mu,nu)
                v=c(x,A)+c(sh(x,A),B)-c(sh(x,B),A)-c(x,B)
                w=((x[mu],x[nu])==f)-((x[mu],x[nu])==g) if {A,B}=={mu,nu} else 0
                assert (v-w)%N==0
    for _ in range(5):
        R,T=random.randrange(1,2*a),random.randrange(1,2*b);x0=tuple(map(random.randrange,n));s=0;D=0
        for i in range(R):s+=c(sh(x0,mu,i),mu)-c(sh(sh(x0,mu,i),nu,T),mu)
        for j in range(T):s+=c(sh(sh(x0,nu,j),mu,R),nu)-c(sh(x0,nu,j),nu)
        for i in range(R):
            for j in range(T):
                q=((x0[mu]+i)%a,(x0[nu]+j)%b);D+=(q==f)-(q==g)
        assert (s-D)%N==0
print('dual paths: 300 random paths, all plaquettes and rectangles verified')
