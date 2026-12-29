exec(open('on.py').read().split("print('L, beta")[0])
# leading large-N: log(1+x)=N*G. d log x/dbeta = N G' /(1-exp(-N G)); beta per component
for y in(.3,1.,2.,5.):
    for L in(16,64,128):
        b=bofm(y/L);A=F(b,L,2*L);q=24;B=F(b,q*L,2*L);G=A[0]-B[0]/q;dG=A[2]-B[2]/q
        print(y,L,'dloglog=%.3f'%(dG/G),' '.join('N=%d: x=%.3g rate=%.3f'%(N,expm1(N*G),N*dG/(1-exp(-N*G))) for N in(3,10,30)))
