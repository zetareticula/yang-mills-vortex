from math import sqrt
def C(N,s):
    f1,f2,f3=.5*s**-3,.75*s**-5,1.875*s**-7
    p0=1/s; p1=2*f1; p2=4*(f1+f2); p3=8*(f1+3*f2+f3); v1=p0+p1; v2=p0+2*p1+p2; v3=p0+3*p1+3*p2+p3
    B1=v2+v1**2; B2=v3+3*v1*v2; d=N*N-1; t1=sqrt(d*221/361)*B1; t2=sqrt(d*221/361)*B2
    return dict(v=(v1,v2,v3),B1=B1,B2=B2,C1=7*sqrt(19*d)*t1,CJ=49*(sqrt(19*d)*t2+38*t1*t1))
for N in (2,3): print(N,C(N,.75))
