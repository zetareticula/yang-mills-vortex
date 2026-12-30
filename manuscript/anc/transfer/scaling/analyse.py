import numpy as np,sys
# columns: it t Emean  4*(L/2+1) slice correlators, 15 vector correlators
vec=[(2,0,0,0),(1,1,1,1),(3,0,0,0),(2,2,1,0),(4,0,0,0),(2,2,2,2),(5,0,0,0),(4,3,0,0),(6,0,0,0),(4,4,2,0),(3,3,3,3),(10,0,0,0),(8,6,0,0),(7,0,0,0),(5,4,2,2)]
runs=[('r23.txt',11,2.3),('r24.txt',14,2.4),('r25.txt',19,2.5),('r26.txt',26,2.6)]
b0=22/(48*np.pi**2);b1=34*4/(3*(16*np.pi**2)**2);t0p=None;out=[]
def jack(f,D,nb=20):
    n=len(D)//nb*nb;B=D[:n].reshape(nb,-1,D.shape[1]).mean(1);tot=B.mean(0);full=np.array(f(tot));J=np.array([f((tot*nb-B[i])/(nb-1)) for i in range(nb)])
    return full,np.sqrt((nb-1)*((J-J.mean(0))**2).mean(0))
for f,L,b in runs:
    try: D=np.loadtxt(f)
    except Exception: continue
    if len(D)<20: continue
    t=D[0,1];h=L//2+1;S=D[:,3:3+4*h].reshape(len(D),4,h).mean(1);C=D[:,3+4*h:];X=np.column_stack([D[:,2],S,C]);rho=np.sqrt(8*t)
    def g(m):
        e=m[0];s=m[1:1+h]-e*e;c=m[1+h:]-e*e
        r=[t*t*e]
        # physical normalisation, observable t^2 E: full susceptibility and the part at time separation >= rho (one-sided)
        w=np.full(h,2.);w[0]=1
        if L%2==0:w[-1]=1
        V3=L**3
        r.append(t**4*V3*(w*s).sum()/t**2)
        ds=[d for d in range(h) if d>=rho]
        r.append(t**4*V3*sum(s[d] for d in ds)/t**2)
        r.append(s[int(round(rho))]*V3*t**4/t**1.5)
        for a,bv in[(0,1),(2,3),(4,5),(6,7),(8,9),(8,10),(13,14)]:
            r.append(1-c[bv]/c[a]);
        r+= [c[2]*t**4,c[4]*t**4,c[6]*t**4,c[13]*t**4]
        return r
    m,e=jack(g,X)
    print(f"beta {b} L {L} n {len(D)} rho/a {rho:.2f} L/rho {L/rho:.2f} t2E {m[0]:.4f}({e[0]:.4f}) chi {m[1]:.5f}({e[1]:.5f}) chi_sep {m[2]:.6f}({e[2]:.6f}) c(rho) {m[3]:.6f}({e[3]:.6f})")
    for i,(a,bv) in enumerate([(0,1),(2,3),(4,5),(6,7),(8,9),(8,10),(13,14)]):
        r=vec[a][0];s4=sum(x**4 for x in vec[bv])/r**4
        if 0.9<r/rho<1.65: print(f"   r/a {r} r/rho {r/rho:.2f} {vec[a]} vs {vec[bv]}: 1-C'/C = {m[4+i]:.4f}({e[4+i]:.4f}); /(1-s4) = {m[4+i]/(1-s4):.4f}({e[4+i]/(1-s4):.4f})")
