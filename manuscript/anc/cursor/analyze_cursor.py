import numpy as np
d={}
for l in open('out.txt'):
    f=l.split()
    if len(f)==6:d[int(f[1]),float(f[2])]=(float(f[3]),float(f[4]),float(f[5]))
b2=sorted(b for n,b in d if n==2);b8=sorted(b for n,b in d if n==8)
print('beta   P2-P4 (err)        P4-P8 (err)       |L|: Nt2 Nt4 Nt8')
for b in b2:
    a=d[2,b];c=d[4,b];s='%.2f %9.6f %.6f'%(b,a[0]-c[0],np.hypot(a[1],c[1]))
    if (8,b) in d:e=d[8,b];s+='  %9.6f %.6f'%(c[0]-e[0],np.hypot(c[1],e[1]))+'   %.3f %.3f %.3f'%(a[2],c[2],e[2])
    print(s)
rng=np.random.default_rng(0)
def cum(bs,y):
    return np.concatenate([[0],np.cumsum((y[1:]+y[:-1])/2*np.diff(bs))])
B=np.array(b2)
def run(noise):
    P={k:v[0]+(rng.normal()*v[1] if noise else 0) for k,v in d.items()}
    y2=np.array([P[2,b]-P[4,b] for b in b2]);D2=24*cum(np.r_[0.6,B],np.r_[0,y2])[1:]
    y4=np.array([P[4,b]-P[8,b] for b in b8]);D4=48*cum(np.r_[1.4,b8],np.r_[0,y4])[1:]
    return np.interp(b8,B,D2),D4
D2,D4=run(0);S=[run(1) for _ in range(2000)];r=np.array([s[1]/s[0] for s in S]);e2=np.std([s[0] for s in S],0);e4=np.std([s[1] for s in S],0)
print('\nbeta   D2          D4                 D4/D2')
for i,b in enumerate(b8): print('%.2f %.5f(%.5f) %.6f(%.6f)  %.4f +- %.4f'%(b,D2[i],e2[i],D4[i],e4[i],D4[i]/D2[i],r[:,i].std()))
print('free 6 gluon-modes: D2',6*.053711,'D4',6*.004493,'ratio .0837')
