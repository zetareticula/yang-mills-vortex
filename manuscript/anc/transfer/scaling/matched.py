# matched test: distance r = 1.2 rho in every row, rho = sqrt(8 t0); same angle within each block
import numpy as np
exec(open('analyse.py').read().split("runs=")[0])
exec("def jack"+open('analyse.py').read().split("def jack")[1].split("for f,L,b in runs")[0])
for f,L,b,r,pairs in [('s2.txt',8,2.2,2,[(0,1)]),('s3.txt',12,2.36,3,[(2,3)]),('s4.txt',16,2.4565,4,[(4,5)]),('s6.txt',24,2.58,6,[(8,10),(8,9)])]:
    D=np.loadtxt(f);t=D[0,1];h=L//2+1;S=D[:,3:3+4*h].reshape(len(D),4,h).mean(1);C=D[:,3+4*h:];X=np.column_stack([D[:,2],S,C]);rho=np.sqrt(8*t)
    def g(m):
        e=m[0];s=m[1:1+h]-e*e;c=m[1+h:]-e*e;w=np.full(h,2.);w[0]=1;w[-1]=1
        return [t*t*e,t*t*L**3*(w*s).sum(),L**3*t**2.5*s[r]]+[c[a]*t**4 for a,_ in pairs]+[1-c[q]/c[a] for a,q in pairs]
    m,e=jack(g,X,20 if len(D)>=200 else 10);k=len(pairs)
    print(f"beta {b} L {L} n {len(D)} r/rho {r/rho:.3f} t2E {m[0]:.4f}({e[0]:.4f}) chi {m[1]:.3f}({e[1]:.3f}) c(r) {m[2]:.4f}({e[2]:.4f}) C(r) {m[3]:.2e}({e[3]:.1e})",*[f"{vec[a]}/{vec[q]} A={m[3+k+i]:.4f}({e[3+k+i]:.4f})" for i,(a,q) in enumerate(pairs)])
