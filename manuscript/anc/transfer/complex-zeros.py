import numpy as np,sys
from scipy.optimize import root
def an(f,b,tag):
    S=np.fromfile(f,dtype=np.float32).astype(float);n=S.size//16;S=S[:16*n].reshape(n,16)[n//50:];m=S.mean();X=S-m;v=X.var()
    e=np.linspace(X.min(),X.max()+1e-6,6001);c=(e[1:]+e[:-1])/2;H=np.array([np.histogram(X[:,w],e)[0] for w in range(16)]).astype(float)
    # autocorrelation -> effective sample number
    a=X[:20000];r=[(a[k:]*a[:len(a)-k]).mean()/v for k in range(1,60)];tau=1+2*sum(q for q in r if q>.03);ne=X.size/tau
    ymax=np.sqrt(2*np.log(np.sqrt(ne)/4)/v)
    def G(p,x,y):return (p*np.exp(-((x-b)+1j*y)*c)).sum()
    def find(p,x,y):
        g=lambda q:(lambda w:[w.real,w.imag])(G(p,*q)*np.exp((q[1]**2-(q[0]-b)**2)*v/2));r=root(g,[x,y]);return r.x if r.success else None
    P=H.sum(0)/H.sum();xs=np.linspace(b-.3,b+.3,61);ys=np.linspace(.03,ymax,60);A=np.angle(np.array([[G(P,x,y) for x in xs] for y in ys]))
    w=lambda d:(d+np.pi)%(2*np.pi)-np.pi
    print(tag,'n=%d tau=%.1f <S>=%.2f var=%.1f trusted to Im<%.3f'%(X.size,tau,m,v,ymax))
    for i in range(59):
        for j in range(60):
            if abs(w(A[i,j+1]-A[i,j])+w(A[i+1,j+1]-A[i,j+1])+w(A[i+1,j]-A[i+1,j+1])+w(A[i,j]-A[i+1,j]))>3:
                z=find(P,xs[j],ys[i])
                if z is None:continue
                J=np.array([q for q in(find((H.sum(0)-H[k])/(H.sum()-H[k].sum()),*z) for k in range(16)) if q is not None]);er=np.sqrt(15/16*((J-J.mean(0))**2).sum(0))
                q=np.exp(-(z[1]**2+0*(z[0]-b)**2)*v/2)*np.exp((z[0]-b)**2*v/2)*np.sqrt(ne)/np.exp((z[0]-b)**2*v)
                print('    [reliable]' if q>6 else '    [noise]   ','zero %.3f(%.3f) + i %.3f(%.3f)'%(z[0],er[0],z[1],er[1]))
for a in sys.argv[1:]:
    f,b,t=a.split(',');an(f,float(b),t)
