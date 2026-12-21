# MILP: minimal number of plaquettes T in a window satisfying the necessary conditions
#  (N1) every non-private link has multiplicity 0 or >=2 after substitution
#  (N2) T contains a private link of each of the 4 bonds of one coarse plaquette (cycle in the bond graph)
import sys, itertools, numpy as np
from collections import defaultdict
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
from exact19 import *
def run(amin,amax,cmin,cmax,plane=(0,1),forbid=None,verbose=True,tl=600):
    a,b=plane; others=[n for n in range(4) if n not in plane]
    ranges=[None]*4
    ranges[a]=range(amin,amax+1); ranges[b]=range(amin,amax+1)
    for n in others: ranges[n]=range(cmin,cmax+1)
    P=[]
    for x in itertools.product(*ranges):
        for i in range(4):
            for j in range(i+1,4): P.append((x,i,j))
    # coarse plaquette: corner at fine origin, plane (a,b): bonds (0,a),(0,b),(3e_b,a),(3e_a,b)
    def bond_of_private(y,mu):
        x0,r=owner(y,mu); return (x0,mu)
    bonds=[((0,0,0,0),a),((0,0,0,0),b),(add((0,0,0,0),E(b,3)),a),(add((0,0,0,0),E(a,3)),b)]
    bidx={bd:i for i,bd in enumerate(bonds)}
    links=set(); data=[]
    for p in P:
        c,npv=pcount(p); kb=defaultdict(int)
        for (y,mu) in plaq_links(*p):
            if is_private(y,mu):
                bd=bond_of_private(y,mu)
                if bd in bidx: kb[bidx[bd]]+=1
        data.append((c,kb)); links.update(c.keys())
    links=sorted(links); lid={l:i for i,l in enumerate(links)}
    nP=len(P); nL=len(links); nv=nP+nL
    rows=[];lo=[];hi=[]
    A=lil_matrix((2*nL+4,nv)); r=0
    tot=np.zeros(nL)
    for i,(c,kb) in enumerate(data):
        for l,v in c.items(): tot[lid[l]]+=v
    for i,(c,kb) in enumerate(data):
        for l,v in c.items():
            A[2*lid[l],i]=v; A[2*lid[l]+1,i]=v
    for l,j in lid.items():
        A[2*j,nP+j]=-2; lo.append(0); hi.append(np.inf)         # count - 2 z >= 0
        A[2*j+1,nP+j]=-tot[j]; lo.append(-np.inf); hi.append(0)  # count - M z <= 0
    for k in range(4):
        for i,(c,kb) in enumerate(data):
            if k in kb: A[2*nL+k,i]=kb[k]
        lo.append(1); hi.append(np.inf)
    # explicit order of lo/hi: they were appended per link in dict order -> rebuild properly
    lo=[];hi=[]
    for j in range(nL): lo+= [0,-np.inf]; hi+=[np.inf,0]
    for k in range(4): lo.append(1); hi.append(np.inf)
    cost=np.concatenate([np.ones(nP),np.zeros(nL)])
    res=milp(cost,constraints=LinearConstraint(A.tocsr(),lo,hi),integrality=np.ones(nv),bounds=Bounds(0,1),options={'time_limit':tl,'disp':False})
    if verbose: print('window',amin,amax,cmin,cmax,'vars',nP,nL,'status',res.status,res.message[:60],'obj',res.fun)
    if res.x is None: return None,P
    sel=[P[i] for i in range(nP) if res.x[i]>0.5]
    return sel,P
if __name__=='__main__':
    amin,amax,cmin,cmax=map(int,sys.argv[1:5])
    sel,P=run(amin,amax,cmin,cmax)
    if sel:
        print(len(sel)); 
        for p in sorted(sel): print(p,pcount(p)[1])
