# Tests on a cycle of 4 links, where K is known exactly: gradient bound; and the inequality x_2 <= q/(1-q) with one free link variable.
import numpy as np,math
from scipy.special import iv as I
def K(b,x,y):
    ch=lambda n,t:np.sin((n+1)*t)/np.sin(t);c0=2*I(1,b)/b
    return c0**4*sum((I(n+1,b)/I(1,b))**4*ch(n,x)*ch(n,y) for n in range(14))
for b in(.36,.7,1.):
    u=b/4;A=np.array([[0,1,0,1],[1,0,1,0],[0,1,0,1],[1,0,1,0]]);G=np.linalg.inv(np.eye(4)-u*A)[0,1]
    s=math.sqrt(1-4*u*u);r=(1-s)/(2*u);g1=r/(1-2*u*r);P=G-g1                     # 2-regular tree = line
    lower=2*(2*b*b/8-5*b**4/384);ratio=np.linalg.det(np.eye(4)-u*A)**-2/math.exp(lower)
    x=np.linspace(1e-3,np.pi-1e-3,181);X,Y=np.meshgrid(x,x,indexing='ij');h=1e-5;gr=abs(np.log(K(b,X+h,Y))-np.log(K(b,X-h,Y)))/(2*h);X2=np.clip(X,2e-3,np.pi-2e-3)
    w=2/np.pi*np.sin(x)**2*(x[1]-x[0]);M=K(b,X,Y);W=np.sqrt(w)[:,None]*M*np.sqrt(w)[None];e=np.linalg.eigvalsh(W)[::-1];x2=(e[1:]**2).sum()/e[0]**2
    g=b*P*ratio;q=g*g/3
    print('beta %.2f: exact max gradient %.6f <= bound %.6f %s;  exact x_2 %.3e <= q/(1-q) %.3e %s'%(b,gr.max(),g,gr.max()<=g,x2,q/(1-q),x2<=q/(1-q)))
