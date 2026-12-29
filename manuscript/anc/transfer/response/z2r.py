# exact check of (R) and of (R'): d log x/dK = (1+x)/x * d/dK[log Tr T^n - n log lambda0], Z2 3D 3x2
exec(open('z2.py').read().split('bad=0;cnt=0')[0])
def lam(K):
    e,o=spec(K,1.);return np.sort(np.concatenate([e,o]))[::-1]
h=1e-4
for K in(.3,.6,1.):
    l,lp,lm=lam(K),lam(K+h),lam(K-h);a=(lp-lm)/(2*h)/l   # nondegenerate sum is basis independent for the trace
    for n in(2,4):
        x=lambda l:((l[1:]/l[0])**n).sum();w=l[1:]**n;w/=w.sum()
        R=n*((w*a[1:]).sum()-a[0]);num=(np.log(x(lp))-np.log(x(lm)))/(2*h)
        ex=x(l);R2=(1+ex)/ex*((np.log((lp**n).sum())-np.log((lm**n).sum()))/(2*h)-n*a[0]);print(K,n,'%.8f %.8f %.8f'%(num,R,R2))
