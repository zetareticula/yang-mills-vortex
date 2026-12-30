# leading order anisotropy of the flowed energy density, large volume (L = 8 r): (r,0,0,0) against the same length off axis, r = 1.2 rho
import numpy as np
exec(open('tree.py').read().split("for r,t,L,q")[0])
for r,L in((3,24),(6,48)):
    t=.78*(r/3)**2;C=corr(L,t);f=r//3
    print("r/a",r,"L",L,"A(2,2,1)=%.5f"%(1-C[2*f,2*f,f,0]/C[r,0,0,0]),"sqrt: ",end="")
    print("(3/5 rotation needs r=5m)")
for r,L in((5,40),):
    t=.78*(r/3)**2;C=corr(L,t);print("r/a",r,"A(4,3)=%.5f"%(1-C[4,3,0,0]/C[5,0,0,0]))
