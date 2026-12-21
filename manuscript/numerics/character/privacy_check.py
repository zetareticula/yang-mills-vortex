import itertools, exact19 as E
for maxr in (2,1):
    E.set_maxr(maxr)
    bad=0; npaths=0
    for mu in range(4):
        for x0 in [(0,0,0,0),(3,0,-3,6)]:
            pass
            tr=[n for n in range(4) if n!=mu]
            rs=[r for r in itertools.product((-1,0,1),repeat=3) if sum(map(abs,r))<=maxr]
            owners=set()
            for r in rs:
                rd=dict(zip(tr,r)); links=E.path_links(x0,mu,rd)
                priv=[l for l in links if E.is_private(*l)]
                npaths+=1
                if len(priv)!=1: bad+=1
                else:
                    o=E.owner(*priv[0]); 
                    if o[0]!=x0 or o[1]!=rd: bad+=1
                    owners.add(priv[0])
            if len(owners)!=len(rs): bad+=1
    print('MAXR',maxr,'paths per bond',len(rs),'bad',bad)
