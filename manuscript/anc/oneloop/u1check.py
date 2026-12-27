# exact identity: plaquette-weight part of the U(1) coefficient, averaged over planes, = -(1/8)(1-1/81) per step 1
import os; os.environ['OMP_NUM_THREADS']='1'
from ol import *
nk=4; tot=[];full=[]
for pl in [(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]:
    c=Cell(1,pl); s=0;n=0;ff=0; e=0.02
    for kk in itertools.product(range(nk),repeat=4):
        if kk>tuple(nk-1-a for a in kk): continue
        k=[2*np.pi*(a+.5)/nk for a in kk]
        H0,D0=c.build(0.,k,1); H1,D1=c.build(e/9,k,0,1.0); l0=logdet(H0,D0)
        s+=.5*(logdet(H1,D0)-l0)/e**2; ff+=.5*(logdet(H1,D1)-l0)/e**2; n+=1
    tot.append(s/n); full.append(ff/n); print(pl,"plaquette part %.6f full %.6f"%(tot[-1],full[-1]),flush=True)
print("average plaquette part",np.mean(tot),"exact",-(1-1/81)/8,"| average full",np.mean(full),"map part",np.mean(full)-np.mean(tot))
# independence of the regulator t
c=Cell(3,(1,2)); H,D=c.build(2*np.pi/27,[.3,0,.7,1.1],1); print("t-independence",[round(logdet(H,D,t),9) for t in (1.,4.,16.)])
