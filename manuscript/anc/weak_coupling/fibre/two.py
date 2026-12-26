from simple import *
def two(P):
    a=phi(P)[0]; C,D,n2=parts(P); 
    if n2[40]<1e-12: return 1+a,np.inf
    CD=np.einsum('kij,kj->ki',C,D)
    W=np.einsum('k,kij,klj->il',1/n2,C,C.conj())-np.einsum('k,ki,kl->il',1/n2**2,CD,CD.conj())
    g=np.exp(1j*np.array(P))-1; G=(abs(g)**2).sum()/81; w=np.linalg.eigvalsh(W)[-1]
    return 1+a, max(1,1/n2[40])+w/(G*(1/n2).sum())
g=np.linspace(0,np.pi,9); r=[(min(two(P)),two(P),np.round(P,2)) for P in itertools.product(g,repeat=4)]
r.sort(key=lambda x:-x[0]); 
for x in r[:5]: print(x)
print("c >=",1/r[0][0])
