// compact U(1), Wilson action beta sum cos, L^4, Metropolis+overrelaxation; the same 19-path blocking as blocktest.c. Mean plaquette and staple-sign at each depth.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
typedef float complex q;static unsigned long long s[2];static inline float U(){unsigned long long x=s[0],y=s[1];s[0]=y;x^=x<<23;s[1]=x^y^(x>>17)^(y>>26);return ((s[1]+y)>>40)*5.9604645e-08f;}
typedef struct{int L,V;int*n;q*u;}lat;
static lat mk(int L){lat t;t.L=L;t.V=L*L*L*L;t.n=malloc(32*(size_t)t.V);t.u=malloc(sizeof(q)*4*t.V);int p[4]={1,L,L*L,L*L*L};for(int i=0;i<t.V;i++)for(int m=0;m<4;m++){int c=(i/p[m])%L;t.n[8*i+m]=i+((c+1)%L-c)*p[m];t.n[8*i+4+m]=i+((c+L-1)%L-c)*p[m];}return t;}
static inline q st(lat*t,int i,int m){q r=0;int im=t->n[8*i+m];for(int v=0;v<4;v++)if(v!=m){int iv=t->n[8*i+v],d=t->n[8*i+4+v],dm=t->n[8*d+m];r+=t->u[4*im+v]*conjf(t->u[4*iv+m])*conjf(t->u[4*i+v]);r+=conjf(t->u[4*dm+v])*conjf(t->u[4*d+m])*t->u[4*d+v];}return r;}
static void sweep(lat*t,float b,int or){for(int m=0;m<4;m++)for(int i=0;i<t->V;i++){q S=st(t,i,m);q*u=&t->u[4*i+m];if(or){q w=conjf(S)/cabsf(S);*u=w*w*conjf(*u);*u/=cabsf(*u);continue;}for(int h=0;h<3;h++){float a=(U()-.5f)*2.2f;q n=*u*(cosf(a)+I*sinf(a));if(U()<expf(b*crealf((n-*u)*S)))*u=n;}}}
static void block(lat*f,lat*c){int L=c->L,l=f->L;for(int j=0;j<c->V;j++){int x[4]={j%L,(j/L)%L,(j/(L*L))%L,j/(L*L*L)},i=3*(x[0]+l*(x[1]+l*(x[2]+l*x[3])));for(int m=0;m<4;m++){q sum=0;int T[3],k=0;for(int v=0;v<4;v++)if(v!=m)T[k++]=v;
 for(int a=-1;a<2;a++)for(int b=-1;b<2;b++)for(int e=-1;e<2;e++){if(abs(a)+abs(b)+abs(e)>2)continue;int r[3]={a,b,e},y=i;q g=1;
  for(int z=0;z<3;z++){if(r[z]>0){g*=f->u[4*y+T[z]];y=f->n[8*y+T[z]];}else if(r[z]<0){y=f->n[8*y+4+T[z]];g*=conjf(f->u[4*y+T[z]]);}}
  for(int z=0;z<3;z++){g*=f->u[4*y+m];y=f->n[8*y+m];}
  for(int z=2;z>=0;z--){if(r[z]>0){y=f->n[8*y+4+T[z]];g*=conjf(f->u[4*y+T[z]]);}else if(r[z]<0){g*=f->u[4*y+T[z]];y=f->n[8*y+T[z]];}}
  sum+=g;}c->u[4*j+m]=sum/cabsf(sum);}}}
int main(int c,char**v){int L=atoi(v[1]);float b=atof(v[2]);int th=atoi(v[3]),n=atoi(v[4]);s[0]=atoi(v[5])*7919+12345;s[1]=987654321987ULL;for(int i=0;i<50;i++)U();
 lat T[4];int K=0;for(int l=L;l>=2;l/=3){T[K++]=mk(l);if(l%3)break;}for(int i=0;i<4*T[0].V;i++)T[0].u[i]=1;
 for(int k=0;k<th;k++){sweep(&T[0],b,0);sweep(&T[0],b,1);sweep(&T[0],b,1);}
 double P[4]={0},Q[4]={0},G[4]={0},H[4]={0};for(int k=0;k<n;k++){for(int r=0;r<2;r++){sweep(&T[0],b,0);sweep(&T[0],b,1);sweep(&T[0],b,1);}for(int j=0;j<K;j++){if(j)block(&T[j-1],&T[j]);double p=0,g=0;for(int i=0;i<T[j].V;i++)for(int m=0;m<4;m++){float w=crealf(T[j].u[4*i+m]*st(&T[j],i,m));p+=w/6;g+=w>0?1:-1;}p/=4.*T[j].V;g/=4.*T[j].V;P[j]+=p;Q[j]+=p*p;G[j]+=g;H[j]+=g*g;}}
 for(int j=0;j<K;j++){double p=P[j]/n,g=G[j]/n;printf("U1 beta %.2f depth %d coarse %d^4 P %.4f(%.4f) sign %.4f(%.4f)\n",b,j,T[j].L,p,sqrt(fmax(0,Q[j]/n-p*p)/(n-1)),g,sqrt(fmax(0,H[j]/n-g*g)/(n-1)));}}
