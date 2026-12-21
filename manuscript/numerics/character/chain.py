import numpy as np
exec(open('rho.py').read().split("for N,M in")[0])
N=2
def run(Ws,chunks=12,M=200000):
    tot=[];
    for _ in range(chunks):
        G=[]
        for b in range(4):
            gs=[haar_su(N,M) for _ in range(19)]; V=Pi(sum(gs)/19,N)
            G.append((Ws[b][None]@dag(V))@gs[0])
        loop=G[0]@G[1]@dag(G[2])@dag(G[3]); tot.append(np.einsum('mii->m',loop).real)
    t=np.concatenate(tot); return t.mean(),t.std()/np.sqrt(len(t))
I=np.eye(2,dtype=complex)
rho=0.2158
for name,Ws in (('flat (Tr W_P=+2)',[I,I,I,I]),('W4=-1 (Tr W_P=-2)',[I,I,I,-I])):
    m,e=run(Ws); print(name,'E Tr(G1G2G3^-1G4^-1)= %.5f +- %.5f ; rho^4*TrW_P = %.5f'%(m,e,rho**4*(2 if 'flat' in name else -2)))
