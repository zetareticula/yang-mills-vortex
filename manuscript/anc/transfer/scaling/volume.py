# beta 2.36, r = 3, flow time 0.78: anisotropy of (3,0,0,0) against (2,2,1,0) in four volumes, and at r = 2
import numpy as np
exec(open('analyse.py').read().split("runs=")[0])
exec("def jack"+open('analyse.py').read().split("def jack")[1].split("for f,L,b in runs")[0])
for f,L in [('v8.txt',8),('s3.txt',12),('v16.txt',16),('v20.txt',20)]:
    D=np.loadtxt(f);t=D[0,1];h=L//2+1;S=D[:,3:3+4*h].reshape(len(D),4,h).mean(1);X=np.column_stack([D[:,2],S,D[:,3+4*h:]])
    def g(m):
        e=m[0];s=m[1:1+h]-e*e;c=m[1+h:]-e*e;w=np.full(h,2.);w[0]=1;w[-1]=1
        return [1-c[3]/c[2],1-c[1]/c[0],t*t*L**3*(w*s).sum(),L**3*t**2.5*s[3]]
    m,e=jack(g,X);print(f"L {L} n {len(D)} A(3)={m[0]:.4f}({e[0]:.4f}) A(2)={m[1]:.4f}({e[1]:.4f}) chi {m[2]:.3f}({e[2]:.3f}) c(3) {m[3]:.4f}({e[3]:.4f})")
