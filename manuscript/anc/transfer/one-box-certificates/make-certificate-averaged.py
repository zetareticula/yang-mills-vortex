import json,numpy as np
c=json.load(open('certificate.json'));N=np.zeros((129,129))
for i,r in enumerate(c['N_rows_neighbours']):
    for j in r:N[i,j]+=1
w,V=np.linalg.eigh(N);v=abs(V[:,-1]);v/=v.max();print('min v',v.min())
v=np.maximum(v,1e-6)
json.dump({"group":"SU(2)","beta":[44,100],"link_number":c["link_number"],"tree_links":c["tree_links"],"free_links":c["free_links"],"N_rows_neighbours":c["N_rows_neighbours"],"lambda":[717074,100000],"v_denominator":10**9,"v_numerators":[int(round(x*1e9)) for x in v]},open('certificate-averaged.json','w'))
