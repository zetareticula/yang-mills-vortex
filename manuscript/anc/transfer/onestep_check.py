# (1) polar part of the mean of exponentials: Xbar = A + mean(d^3)/6 - (1/12) mean [d,[d,A]] + O(5)   (2) running-coupling arithmetic
import numpy as np, math
rng=np.random.default_rng(3)
def ah(N):
    A=rng.normal(size=(N,N))+1j*rng.normal(size=(N,N));A=(A-A.conj().T)/2;return A-np.trace(A)/N*np.eye(N)
def ex(X):
    e,v=np.linalg.eigh(-1j*X);return (v*np.exp(1j*e))@v.conj().T
def lg(U):
    e,v=np.linalg.eig(U);return v@np.diag(np.log(e))@np.linalg.inv(v)
br=lambda a,b:a@b-b@a
for N in(2,3):
  Y=[ah(N) for _ in range(19)]
  for h in(.1,.05,.025):
    X=[h*y for y in Y];A=sum(X)/19;d=[x-A for x in X];u,s,v=np.linalg.svd(sum(ex(x) for x in X)/19);L=lg(u@v)
    c=sum(np.linalg.matrix_power(q,3) for q in d)/19/6-sum(br(q,br(q,A)) for q in d)/19/12
    print('N',N,'h',h,'|third order| %.2e  remainder %.2e'%(np.linalg.norm(c),np.linalg.norm(L-A-c)),' <A,comm. term> %.2e'%np.real(np.trace(A.conj().T@(-sum(br(q,br(q,A)) for q in d)/19/12))))
eta=51/121
for N in(2,3):print('N',N,'drop per step %.4f'%(11*N*N/12/math.pi**2*math.log(3)),'eta/log3 %.4f'%(eta/math.log(3)))
x=24*math.pi**2*6/99;print('SU(3), beta_c=6: %.2f, factor %.3f; steps saved at beta=10 beta_c: %.3f'%(x,x**eta,eta/math.log(3)*math.log(10)))
for bc in(1,2,4,6):print('SU(3) beta_c',bc,'a_k Lambda one loop %.4f two loop %.4f'%(math.exp(-12*math.pi**2*bc/99),(24*math.pi**2*bc/99)**eta*math.exp(-12*math.pi**2*bc/99)))
