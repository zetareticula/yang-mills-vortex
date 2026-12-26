# M_n = D^n R^n, D = linearized 19-path blocking, R = Whitney (multilinear) refinement of 1-forms, L=3, d=4.
import numpy as np, itertools
src=open('ratio.py').read().split("# check gauge")[0];exec(src)
E=[tuple(int(a==i) for a in range(4)) for i in range(4)]
# stencils: D[(mu,i)] : dict offset->w  (coarse x,mu) = sum w A_i(3x+o)
Dst={};
for (mu,i,o),w in terms.items():
    if abs(w)>1e-14:Dst.setdefault((mu,i),{})[o]=w
# R: A_mu(z) = 1/3 sum_{x} hat weights B_mu(x), x_mu=floor(z_mu/3), transverse hats
def hat(t): # t=z-3x in fine units
    return max(0,1-abs(t)/3)
# kernel of M acting on coarse 1-forms: M[(mu,nu)][y] : (MB)_mu(0)=sum M[mu,nu][y] B_nu(y)
def compose(M):
    out={}
    for (mu,i),st in Dst.items():
        for o,w in st.items():
            for nu in range(4):
                for y,m in M.get((i,nu),{}).items():
                    z=tuple(o[a]+y[a] for a in range(4)) # fine link (z,nu)
                    opts=[]
                    for a in range(4):
                        f=z[a]//3
                        if a==nu:opts.append([(f,1/3)])
                        else:
                            r=z[a]-3*f;opts.append([(f,1-r/3)]+([(f+1,r/3)] if r else []))
                    d=out.setdefault((mu,nu),{})
                    for c in itertools.product(*opts):
                        x=tuple(q[0] for q in c);v=w*m*c[0][1]*c[1][1]*c[2][1]*c[3][1];d[x]=d.get(x,0)+v
    return {k:{x:v for x,v in d.items() if abs(v)>1e-16} for k,d in out.items()}
Id={(i,i):{(0,0,0,0):1.0} for i in range(4)}
def diffnorm(A,B): # sup-norm operator norm
    n=[0]*4
    for k in set(A)|set(B):
        for x in set(A.get(k,{}))|set(B.get(k,{})):n[k[0]]+=abs(A.get(k,{}).get(x,0)-B.get(k,{}).get(x,0))
    return max(n)
def sym(M,p):
    S=np.zeros((len(p),4,4),complex)
    for (mu,nu),d in M.items():
        O=np.array(list(d));W=np.array(list(d.values()))
        S[:,mu,nu]=np.exp(1j*p@O.T)@W
    return S
if __name__=="__main__":
    Ms=[Id];g=np.linspace(-np.pi,np.pi,13)[:-1]
    P=np.array(list(itertools.product(g,repeat=4)))
    for n in range(1,13):
        M=compose(Ms[-1]);dn=diffnorm(M,Ms[-1]);Ms.append(M)
        s=np.linalg.svd(sym(M,P),compute_uv=False)
        R=max(max(map(abs,x)) for d in M.values() for x in d)
        i=s[:,-1].argmin();print(n,"||M_n-M_(n-1)||_inf=%.2e  range %d  smin over grid=%.4f at %s  smax=%.3f"%(dn,R,s[i,-1],np.round(P[i]/np.pi,2),s.max()))
    q=np.random.default_rng(0).uniform(-3,3,(5,4));v=np.exp(1j*q)-1;print("M grad=grad",abs(np.einsum('nij,nj->ni',sym(M,q),v)-v).max())
    import pickle;pickle.dump(Ms,open('Ms.pkl','wb'))
