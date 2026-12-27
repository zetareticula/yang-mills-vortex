from ol import *
import sys,time
nk=int(sys.argv[1]); qs=[int(a) for a in sys.argv[2].split(',')]; planes=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)] if len(sys.argv)<4 else [tuple(int(c) for c in sys.argv[3])]
off=0.5
# zero flux reference and neutral coefficient, 4D momentum grid on one block, k and -k identified
def ref(plane):
    c=Cell(1,plane); n0=0; ld=0; dd=0; e=0.02
    # neutral: flux enters only by weights; use dw with small f
    for kk in itertools.product(range(nk),repeat=4):
        if tuple(kk)>tuple(nk-1-a for a in kk): continue
        k=[2*np.pi*(a+off)/nk for a in kk]
        H,D=c.build(0.,k,1); l0=logdet(H,D); ld+=l0; n0+=1
        # theta f_c = e : F = e/9, phi = e*o/3
        H,D=neutral(c,k,e); dd+=0.5*(logdet(H,D)-l0)/e**2
    return ld/n0,dd/n0
def neutral(c,k,e):
    # weights via covering-lattice flux f=e/9 with uncharged transport
    return c.build(e/9,k,0,1.0)
for pl in planes:
    t0=time.time(); l0,d=ref(pl); out=[]
    for q in qs:
        c=Cell(q,pl); fc=2*np.pi/q; f=fc/9; tot=0;n=0
        o=[a for a in range(4) if a not in pl]
        for a,b in itertools.product(range(nk),repeat=2):
            k=[0.]*4; k[o[0]]=2*np.pi*(a+off)/nk; k[o[1]]=2*np.pi*(b+off)/nk
            H,D=c.build(f,k,1); tot+=logdet(H,D)/q; n+=1
        out.append((tot/n-l0)/fc**2)
    # Richardson in fc^2 with the last values
    x=np.array([(2*np.pi/q)**2 for q in qs]); a=np.polyfit(x,out,min(len(qs)-1,2))[-1] if len(qs)>1 else out[0]
    print("plane",pl,"nk",nk,"d=%.6f"%d,"a(q)=",np.round(out,6),"a=%.6f"%a,"| U1:%.5f SU2:%.5f SU3:%.5f"%(2*d,8*a+2*d,18*a+7*d),"%.0fs"%(time.time()-t0),flush=True)
