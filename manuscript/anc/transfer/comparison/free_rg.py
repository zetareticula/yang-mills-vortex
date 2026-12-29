# free massless scalar in d=4 (one component of the quadratic part), block averaging by 2, exact Gaussian RG.
# KL divergence per coarse site between (i) blocked and unblocked nearest-neighbour action, (ii) successive blockings of the n.n. action
import numpy as np, itertools
n=24 # coarse momenta per direction (offset grid avoids p=0)
p=2*np.pi*(np.arange(n)+.5)/n-np.pi
P=np.stack(np.meshgrid(p,p,p,p,indexing='ij'),-1).reshape(-1,4)
C0=lambda k:1/(4*np.sin(k/2)**2).sum(-1)
def blocked(m,P):
    # covariance of the average over (2^m)^4 blocks, field rescaled by b^{(d-2)/2}=2^m : sum over aliases
    b=2**m;out=np.zeros(len(P))
    rng=range(b)
    l1=2*np.pi*np.array(list(rng))/b
    # factor |u|^2 = prod sin^2(p/2)/(b^2 sin^2(p/2b+..)); separable numerators, do the sum in chunks
    q=[P[:,[i]]/b+l1[None] for i in range(4)]
    s=[4*np.sin(x/2)**2 for x in q];u=[(np.sin(P[:,[i]]/2)/(b*np.sin(q[i]/2)))**2 for i in range(4)]
    for a in rng:
        for c in rng:
            for e in rng:
                w=u[0][:,a]*u[1][:,c]*u[2][:,e];t=s[0][:,a]+s[1][:,c]+s[2][:,e]
                out+=(w[:,None]*u[3]/(t[:,None]+s[3])).sum(1)
    return out/b**4*b**2*1.0*b**0 if False else out/b**2  # variance of block mean: (1/b^4... ) normalisation fixed below
def KL(A,B):
    # Gaussian with covariance A against reference covariance B, optimal overall factor z of B (marginal coupling matched)
    r=A/B;z=r.mean();r=r/z;return .5*(r-1-np.log(r)).mean(),z
cov=[C0(P)]
for m in(1,2,3,4):
    c=blocked(m,P)
    # normalise the small-momentum limit to 1/p^2
    c*= 1/((c*(4*np.sin(P/2)**2).sum(-1))[np.argmin((P**2).sum(1))]) if True else 1
    cov.append(c)
print('KL per site, blocked(1) vs nearest-neighbour:',KL(cov[1],cov[0]))
for m in(1,2,3):print('KL per site, blocked(%d) vs blocked(%d): %.3e'%(m+1,m,KL(cov[m+1],cov[m])[0]))
print('KL per site, blocked(m) vs n.n.:',[ '%.4f'%KL(c,cov[0])[0] for c in cov[1:]])
