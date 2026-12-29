# Rigorous bound for D_3(2), SU(2): tori 2x4^3 and 4^4. Interval arithmetic (mpmath.iv).
# K(a,b) = int prod dg exp(beta sum_l s_x.R_l s_y), s on S^3, R_l in SO(4), graph = 4^3 torus (bipartite).
import mpmath as mp, itertools
from mpmath import iv
iv.dps=40; mp.mp.dps=40
def phi_terms(t,K=40):            # Phi(t)=sum (t/4)^k/(k!(k+1)!), Phi'(t); t interval >=0; remainder enclosed
    x=t/4;s=iv.mpf(0);d=iv.mpf(0);term=iv.mpf(1)
    for k in range(K):
        s+=term
        if k>=1:d+=term*k/x/4 if False else iv.mpf(0)
        term=term*x/((k+1)*(k+2))
    # derivative series: Phi'(t)=(1/4) sum_{k>=0} x^k/(k!(k+2)!)
    term2=iv.mpf(1)/2
    for k in range(K):
        d+=term2;term2=term2*x/((k+1)*(k+3))
    e=iv.mpf([0,1])*term*2;e2=iv.mpf([0,1])*term2*2
    return s+e,(d+e2)/4
def bound(b):
    b=iv.mpf(b);t0=6*b*b;P,dP=phi_terms(t0);ph=iv.log(P);dph=dP/P;g=2*b*b*dph
    U=32*ph;c=[2,0,0,-2];cnt={}
    for k in itertools.product(c,repeat=3):cnt[sum(k)**2-6]=cnt.get(sum(k)**2-6,0)+1
    assert sum(cnt.values())==64 and sum(l*m for l,m in cnt.items())==0
    for l,m in cnt.items():
        f=1-g*l/4;assert f.a>0;U-=2*iv.mpf(m)/2*iv.log(f)      # half of the eigenvalues belong to the even sublattice
    Lo=32*(iv.mpf(3)/4*b**2-iv.mpf(51)/384*b**4)
    osc=U-Lo;s=2*osc;D=-iv.log(1-(iv.exp(s)-1)**2/2);return osc.b,s.b,D.b
if __name__=='__main__':
    for b in('0.1','0.2','0.25','0.26','0.262','0.264','0.265','0.266','0.268','0.27'):
        o,s,D=bound(b);print(b,'osc<=%s  D_3<=%s  %s'%(mp.nstr(mp.mpf(o),6),mp.nstr(mp.mpf(D),6),'OK <1/200' if D<mp.mpf(1)/200 else ''),' m0>=%s'%(mp.nstr(mp.log(1/(155*mp.mpf(D)))/2,4) if 155*D<1 else '-'))
