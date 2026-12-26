# Outward-rounded enclosures of the exact rational kernel of N_n N_n^* (from exact_coeffs.py, rerun here with exact export) and of cos, sin at the grid points.
import sys, math
from fractions import Fraction as Fr
src=open('exact_coeffs.py').read()
a='f.write(" ".join(map(str,y))+" "+" ".join("%.17g"%float(Fr(v,sc)) for v in q)+"\\n")'
assert a in src
src=src.replace('open(f"Pex{n}.txt","w")','open(f"Piv{n}.txt","w")').replace(a,'f.write(" ".join(map(str,y))+" "+" ".join(enc(Fr(v,sc)) for v in q)+"\\n")')
def enc(x):
    if x==0:return "0x0p+0 0x0p+0"
    d=float(x);lo=d if Fr(d)<=x else math.nextafter(d,-math.inf);hi=d if Fr(d)>=x else math.nextafter(d,math.inf)
    assert Fr(lo)<=x<=Fr(hi);return lo.hex()+" "+hi.hex()
exec(src.replace('f"{len(P)} {float(L2)*(1+1e-12):.17g} {float(absS)*(1+1e-12):.17g}\\n"','f"{len(P)} {enc(L2).split()[1]}\\n"'))
from mpmath import iv
iv.prec=200;K=9;n=2**K
def out(z):
    lo=Fr(*z.a.as_integer_ratio()) if hasattr(z.a,'as_integer_ratio') else None
    from mpmath import mp,mpf
    mp.prec=300
    def fr(m):
        s,man,e,b=m._mpf_ if hasattr(m,'_mpf_') else m;v=Fr(int(man))*(Fr(2)**e);return -v if s else v
    A,B=z._mpi_;l,h=fr(type('t',(),{'_mpf_':A})),fr(type('t',(),{'_mpf_':B}))
    dl=float(l);dh=float(h)
    if Fr(dl)>l:dl=math.nextafter(dl,-math.inf)
    if Fr(dh)<h:dh=math.nextafter(dh,math.inf)
    assert Fr(dl)<=l<=h<=Fr(dh);return dl.hex()+" "+dh.hex()
with open("trig_iv.txt","w") as f:
    f.write(f"{K}\n")
    for j in range(-n,n+1):
        c=iv.mpf(13*j)/(4*n);f.write(out(iv.cos(c))+" "+out(iv.sin(c))+"\n")
print("enclosures written")
