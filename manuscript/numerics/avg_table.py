import json,numpy as np,glob
rows={}
for f in ['log_rhc23.txt','log_rhc23n.txt','log_rhc24.txt','log_rhc25.txt','log_rhc25b.txt']:
    for line in open(f):
        line=line.strip()
        if not line.startswith('{'):continue
        r=json.loads(line)
        for k,v in r.items():
            if isinstance(v,dict) and 'sv' in v:
                rows.setdefault((r['beta'],k),[]).append(v)
for (b,k),L in sorted(rows.items()):
    an=np.array([(v['sv'][0]-v['sv'][2])**2 for v in L])
    tr=np.array([v['trace'] if 'trace' in v else 2*sum(v['sv']) for v in L])
    nulls=[v['trace_null_mean'] for v in L if 'trace_null_mean' in v]
    nm=np.mean(nulls) if nulls else np.nan
    sem=lambda x:x.std(ddof=1)/np.sqrt(len(x)) if len(x)>1 else np.nan
    print(f"beta={b} {k:12s} n={len(L)} (s1-s3)^2={an.mean():.4f}+-{sem(an):.4f}  trace={tr.mean():.3f}+-{sem(tr):.3f} null={nm:.3f} (n_null={len(nulls)}) corr={tr.mean()-nm:.3f}")
