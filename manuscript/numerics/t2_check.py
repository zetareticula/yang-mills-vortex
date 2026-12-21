import numpy as np,time
from su2 import *
for beta,lit in [(2.0,0.5008),(2.3,0.6024),(2.5,0.6522)]:
    rng=np.random.default_rng(1); lat=Lattice(8,beta,rng)
    for i in range(150): lat.sweep()
    ps=[]
    for i in range(300): lat.sweep(); ps.append(lat.plaq())
    ps=np.array(ps); print(beta, "%.4f +- %.4f"%(ps.mean(), ps.std()/np.sqrt(len(ps)/10)), "lit≈",lit)
