import sys, itertools, numpy as np
exec(open('saddle.py').read().split("ks=np.linspace")[0])
ks=np.linspace(0,np.pi,4)
for kap in (1.0,2.0):
    m=9
    for k1 in (0,np.pi/3,2*np.pi/3,np.pi):
        for Kp in itertools.product(ks,repeat=3):
            if list(Kp)!=sorted(Kp): continue
            m=min(m,np.linalg.svd(saddle(np.array([k1+1j*kap,*Kp])),compute_uv=False)[-1])
    print(f'Im K1={kap}: min sigma_min over grid = {m:.3e}')
