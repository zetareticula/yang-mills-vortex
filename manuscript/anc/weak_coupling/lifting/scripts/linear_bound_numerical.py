import numpy as np, itertools
from fractions import Fraction as Fr
src=open('ratio.py').read().split("# check gauge")[0];exec(src)
Lp=18.2419
# exact first-order term: M[l][mu][i]=sum w*o_l ; symmetric in (mu,i)?
M1=np.zeros((4,4,4));K2=np.zeros((4,4))
for j,(mu,i,o) in enumerate(keys):
    for l in range(4):M1[l,mu,i]+=W[j]*o[l]
    K2[mu,i]+=abs(W[j])*sum(abs(x) for x in o)**2
print("D(0)=3I:",np.abs(Dsym(np.zeros((1,4)))[0]-3*np.eye(4)).max(),"asymmetry of first-order term",np.abs(M1-M1.transpose(0,2,1)).max(),"||K2||=",np.linalg.norm(K2,2))
def cert(b,target):
    # no symmetry is used: all boxes are checked
    lvl=[np.zeros((1,4))];h=b;tot=0;C=np.zeros((1,4))
    while len(C):
        nxt=[]
        for ch in np.array_split(C,max(1,len(C)//40000)):
            s=np.linalg.svd(Dsym(ch),compute_uv=False)[:,-1];tot+=len(ch);nxt.append(ch[s-Lp*h<target*3])
        C=np.concatenate(nxt)
        if not len(C):break
        h/=2;C=(C[:,None]+h*np.array(list(itertools.product((-1,1),repeat=4)))[None]).reshape(-1,4)
        if len(C)>3e7 or h<1e-4:print("fail",h,len(C));return
    print("certified s_min/3 >= %.3f on |k|<=%.4f; boxes %d, finest half-width %.5f"%(target,b,tot,h));return True
# permutation symmetry check


cert(np.pi/3,0.03);cert(np.pi/9,0.75);cert(np.pi/27,0.9)
k2=np.linalg.norm(K2,2);pr=1
for j in range(4,60):pr*=1/(1-.5*k2/3*(np.pi/3**j)**2)
print("tail product j>=4 <=",pr,"  uniform bound on rho_n:",np.pi**2/4*(pr/(0.03*.75*.9))**2)
