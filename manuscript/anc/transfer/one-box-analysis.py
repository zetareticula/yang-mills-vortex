import numpy as np,sys
def jk(d):
    a,b=d[:,0],d[:,1];lead=a*b/2;ex=(1-np.exp(-a))*(1-np.exp(-b))/2;n=len(a);m,e=ex.mean(),ex.std()/n**.5
    return lead.mean(),lead.std()/n**.5,(-np.log(1-m) if m<1 else 9),e/(1-m) if m<1 else 9
if __name__=='__main__':
  for f in sys.argv[1:]:
    d=np.loadtxt(f,ndmin=2);r=jk(d);print('%-14s n=%5d  leading %.5f(%.5f)  exact formula %.5f(%.5f)  rms D_i %.3f mean %.4f'%((f,len(d))+r+(d.std(),d.mean())))
