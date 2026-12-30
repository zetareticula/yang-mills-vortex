# leading order (free gluons), exact lattice sums: connected <E(0)E(x)> of the flowed clover energy density
import numpy as np
def corr(L,t):
    k=2*np.pi*np.fft.fftfreq(L);P=np.meshgrid(k,k,k,k,indexing='ij',sparse=True)
    ph2=sum(4*np.sin(p/2)**2 for p in P);ph2=ph2+0.;ph2[0,0,0,0]=1
    G=np.exp(-2*t*ph2)/ph2;G[0,0,0,0]=0
    # clover: F_mn ~ i(sin p_m c_n A_n - sin p_n c_m A_m), c=cos(p/2), Feynman gauge; phases of the link midpoints: A_n carries exp(ip_n/2), clover average gives cos(p_m/2)... use symmetric form
    s=[np.sin(p) for p in P];c=[np.cos(p/2) for p in P]
    pairs=[(m,n) for m in range(4) for n in range(m+1,4)]
    def vec(m,n): return {n:s[m]*c[n],m:-s[n]*c[m]}
    tot=0
    for i,a in enumerate(pairs):
        for j,b in enumerate(pairs):
            if j<i: continue
            va,vb=vec(*a),vec(*b);K=sum(va[q]*vb[q] for q in va if q in vb)
            if isinstance(K,int): continue
            D=np.fft.fftn(K*G).real/L**4;tot=tot+(1 if i==j else 2)*D*D
    return tot
for r,t,L,q in [(2,.347,8,(1,1,1,1)),(3,.78,12,(2,2,1,0)),(3,.78,20,(2,2,1,0)),(2,.78,20,(1,1,1,1)),(4,1.389,16,(2,2,2,2)),(5,2.17,20,(4,3,0,0)),(6,3.125,24,(3,3,3,3)),(6,3.125,24,(4,4,2,0)),(8,5.556,32,(4,4,4,4)),(3,.78,28,(2,2,1,0)),(6,3.125,32,(3,3,3,3))]:
    C=corr(L,t);print(f"r {r} t {t} L {L} {q}: A_tree = {1-C[q]/C[r,0,0,0]:.4f}  C(2)/C(0) {C[2,0,0,0]/C[0,0,0,0]:.3f} C(r)/C(0) {C[r,0,0,0]/C[0,0,0,0]:.4f}")
