exec(open('on.py').read().split("print('L, beta")[0])
# thermal-excitation version: G=log(1+x_L)=F(L)-(L/s)F(s), s->infinity; dG/dbeta
print('O(N->inf): y, L, G/N, dlogG/dbeta')
for y in(.3,1.,2.,3.,5.):
    for L in(16,64,128):
        b=bofm(y/L);A=F(b,L,2*L);q=24;B=F(b,q*L,2*L);G=A[0]-B[0]/q;print(y,L,'%.5f %.3f'%(G,(A[2]-B[2]/q)/G))
s=open('z2.py').read();exec(s[:s.index('bad=0;cnt=0')])
def x(K,n):
    e,o=spec(K,1.);r=np.abs(np.concatenate([e,o]));r=np.sort(r/r.max())[:-1];return (r**n).sum()
mn=9
for n in(1,2,3,4):
    v=[(log(x(K+.01,n))-log(x(K-.01,n)))/.02 for K in np.arange(.1,2.6,.25)];mn=min(v+[mn]);print('Z2 dlog x/dK n=%d'%n,['%.3g'%t for t in v])
print('min',mn)
