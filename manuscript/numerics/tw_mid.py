import sys,json
from twist import run
beta=float(sys.argv[1]); L=int(sys.argv[2])
res=run(beta,L,[0.5],2000,200,int(sys.argv[3])); json.dump(res,open(f"twmid_{beta}_{L}.json","w"))
