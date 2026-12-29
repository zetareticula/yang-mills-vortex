# Writes certificate.json (tree, free links, matrix N, vector y). Uses floating point only to guess y; verify.py checks it exactly.
import itertools,json,numpy as np
S=list(itertools.product(range(4),repeat=3));I={x:i for i,x in enumerate(S)}
sh=lambda x,m:tuple((x[j]+(j==m))%4 for j in range(3));link=lambda x,m:3*I[x]+m
T=sorted(int(t) for t in open('gauge-tree.txt').read().split());F=[l for l in range(192) if l not in T];pos={l:i for i,l in enumerate(F)}
N=np.zeros((129,129),int)
for x in S:
    for m in range(3):
        for n in range(m):
            p=[link(x,m),link(sh(x,m),n),link(sh(x,n),m),link(x,n)]
            for a in p:
                for b in p:
                    if a!=b and a in pos and b in pos:N[pos[a],pos[b]]+=1
y=np.linalg.solve(3*np.eye(129)-.387*N,np.ones(129))*(1+1e-6)
json.dump({"group":"SU(2)","beta":[387,1000],"link_number":"3*(16*x1+4*x2+x3)+direction, x in {0,1,2,3}^3, direction in {0,1,2}","tree_links":T,"free_links":F,"N_rows_neighbours":[[int(j) for j in range(129) for _ in range(N[i,j])] for i in range(129)],"y_denominator":10**9,"y_numerators":[int(round(v*1e9)) for v in y]},open('certificate.json','w'))
