# exact test on the 4-cycle: K(a,b)=sum d_j-free form; averaged gradient bound (nu=Haar there) and pointwise bound with odd sites integrated
import numpy as np,math
from scipy.special import iv as I
for b in(.42,.7,1.):
    N0=(2*I(1,b)/b)**4;ch=lambda n,t:np.sin((n+1)*t)/np.sin(t)
    K=lambda x,y:N0*sum((I(n+1,b)/I(1,b))**4*ch(n,x)*ch(n,y) for n in range(14))
    x=np.linspace(2e-3,np.pi-2e-3,241);X,Y=np.meshgrid(x,x,indexing='ij');h=1e-5;gr=abs(K(X+h,Y)-K(X-h,Y))/(2*h)
    # majorant: 2-regular graph C4, two even sites, A2=[[0,2],[2,0]], tree=line
    u=b/4;w=1+2*u*u;v=u/math.sqrt(w);A=np.array([[0,1,0,1],[1,0,1,0],[0,1,0,1],[1,0,1,0]]);H=np.linalg.inv(np.eye(4)-v*A)
    s=math.sqrt(1-4*v*v);Txx=1/s;r=(1-s)/(2*v);Txy=r*Txx
    dP=u/w*((H[0,1]-Txy)/v-(H[0,0]-Txx));maj=math.exp(2*2*b*b/8)*np.linalg.det(np.eye(2)-u*u*np.array([[0,2],[2,0]]))**-2
    print(b,'coef',dP/u**3,'sup|grad K| %.6g <= %.6g'%(gr.max(),b*dP*maj),gr.max()<=b*dP*maj)
