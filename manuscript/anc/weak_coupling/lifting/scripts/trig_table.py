# cos/sin on the dyadic grid c = j*H/2^k, H=13/4 > pi, computed with 60 digits and rounded to nearest double.
from mpmath import mp,cos,sin,mpf
import sys
mp.dps=60;K=int(sys.argv[1])            # finest level: half-width H/2^K ; centres are odd multiples of H/2^K
with open("trig.txt","w") as f:
    n=2**K;f.write(f"{K}\n")
    for j in range(-n,n+1):
        c=mpf(13)/4*j/n;f.write("%.17g %.17g\n"%(float(cos(c)),float(sin(c))))
