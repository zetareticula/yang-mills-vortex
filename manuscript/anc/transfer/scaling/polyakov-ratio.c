// SU(2) Wilson theory on l x M x n x n: correlation of two Polyakov loops along direction 0,
// distance r along direction 1. Two-level (Luescher-Weisz) slab averages, multihit for r>=2.
// usage: polyakov-ratio l M n beta slab ntherm nmeas nsub nskip rmax seed
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
typedef struct{double a[4];}Q;
static uint64_t s[4];static inline uint64_t rl(uint64_t x,int k){return(x<<k)|(x>>(64-k));}
static inline double rnd(){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return((r>>11)+0.5)*(1.0/9007199254740992.0);}
static void seed(uint64_t x){for(int i=0;i<4;i++){x+=0x9e3779b97f4a7c15ULL;uint64_t z=x;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;s[i]=z^(z>>31);}}
static inline Q mul(Q x,Q y){Q r;double*a=x.a,*b=y.a;r.a[0]=a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];r.a[1]=a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2];
r.a[2]=a[0]*b[2]+a[2]*b[0]+a[3]*b[1]-a[1]*b[3];r.a[3]=a[0]*b[3]+a[3]*b[0]+a[1]*b[2]-a[2]*b[1];return r;}
static inline Q dag(Q x){x.a[1]=-x.a[1];x.a[2]=-x.a[2];x.a[3]=-x.a[3];return x;}
static inline void addto(Q*S,Q y){for(int i=0;i<4;i++)S->a[i]+=y.a[i];}
static int D[4],V,*up,*dn;static Q*U;static double beta;
static Q staple(int x,int m){Q S={{0,0,0,0}};int xm=up[4*x+m];for(int n=0;n<4;n++)if(n!=m){int xn=up[4*x+n],y=dn[4*x+n],ym=up[4*y+m];
 addto(&S,mul(mul(U[4*xm+n],dag(U[4*xn+m])),dag(U[4*x+n])));addto(&S,mul(mul(dag(U[4*ym+n]),dag(U[4*y+m])),U[4*y+n]));}return S;}
static inline double nrm(Q S){return sqrt(S.a[0]*S.a[0]+S.a[1]*S.a[1]+S.a[2]*S.a[2]+S.a[3]*S.a[3]);}
static void hb(int x,int m){Q S=staple(x,m);double k=nrm(S),al=beta*k,d;
 do{double r1=1-rnd(),r2=rnd(),r3=1-rnd(),c=cos(2*M_PI*r2);d=-(log(r1)+c*c*log(r3))/al;double r=rnd();if(r*r<=1-d/2&&d<2)break;}while(1);
 double a0=1-d,z=2*rnd()-1,ph=2*M_PI*rnd(),r=sqrt(1-a0*a0),q=sqrt(1-z*z);Q X={{a0,r*q*cos(ph),r*q*sin(ph),r*z}},W=dag(S);for(int i=0;i<4;i++)W.a[i]/=k;U[4*x+m]=mul(X,W);}
static void orx(int x,int m){Q S=staple(x,m);double k2=nrm(S);k2*=k2;Q W=dag(S),R=mul(mul(W,dag(U[4*x+m])),W);for(int i=0;i<4;i++)U[4*x+m].a[i]=R.a[i]/k2;}
static int slab;
static void sweep(int inner,int over){ // inner: keep links of directions 1..3 in slices x0=0 mod slab
 int S3=V/D[0];for(int m=0;m<4;m++)for(int x=0;x<V;x++){int t=x/S3;if(inner&&m>0&&t%slab==0)continue;if(over)orx(x,m);else hb(x,m);}}
static void renorm(){for(int i=0;i<4*V;i++){double n=1/nrm(U[i]);for(int j=0;j<4;j++)U[i].a[j]*=n;}}
static double I2I1(double b){double r=0;int n=40+(int)(2*b);r=b/(n+sqrt((double)n*n+b*b));for(int m=n;m>1;m--)r=1/(2*m/b+r);return r;}
static const int I_[4][4]={{0,1,2,3},{1,0,3,2},{2,3,0,1},{3,2,1,0}};static const int Sg[4][4]={{1,1,1,1},{1,-1,1,-1},{1,-1,-1,1},{1,1,-1,-1}}; // e_i e_j = Sg e_I
int main(int c,char**v){int M,n,nth,nme,nsub,nsk,rmax;D[0]=atoi(v[1]);D[1]=M=atoi(v[2]);D[2]=D[3]=n=atoi(v[3]);beta=atof(v[4]);slab=atoi(v[5]);nth=atoi(v[6]);nme=atoi(v[7]);nsub=atoi(v[8]);nsk=atoi(v[9]);rmax=atoi(v[10]);seed(atoi(v[11]));
 V=D[0]*M*n*n;int S3=V/D[0];up=malloc(16*V);dn=malloc(16*V);U=malloc(sizeof(Q)*4*V);int st[4]={M*n*n,n*n,n,1};
 for(int x=0;x<V;x++)for(int m=0;m<4;m++){int cm=x/st[m]%D[m];up[4*x+m]=x+(cm==D[m]-1?-(D[m]-1):1)*st[m];dn[4*x+m]=x+(cm==0?(D[m]-1):-1)*st[m];}
 for(int i=0;i<4*V;i++){U[i]=(Q){{1,0,0,0}};}
 for(int i=0;i<nth;i++){sweep(0,0);sweep(0,1);if(i%20==0)renorm();}
 int ns=D[0]/slab;double*T=malloc(sizeof(double)*16*ns*S3*rmax);Q*A=malloc(sizeof(Q)*ns*S3),*B=malloc(sizeof(Q)*ns*S3);
 printf("# plaquette naive1.. ml1..\n");
 for(int im=0;im<nme;im++){for(int i=0;i<nsk;i++){sweep(0,0);sweep(0,1);sweep(0,1);}renorm();
  double p=0;for(int x=0;x<V;x++){for(int m=0;m<4;m++){Q W=mul(U[4*x+m],staple(x,m));p+=W.a[0];}}p/=24.0*V;printf("%.7f",p);
  Q*P=malloc(sizeof(Q)*S3);for(int y=0;y<S3;y++){Q q={{1,0,0,0}};for(int t=0;t<D[0];t++)q=mul(q,U[4*(t*S3+y)]);P[y]=q;}
  for(int r=1;r<=rmax;r++){double g=0;for(int y=0;y<S3;y++){int y2=(y/st[1]+r)%M*st[1]+y%st[1];g+=P[y].a[0]*P[y2].a[0];}printf(" %.5e",g/S3);}free(P);
  memset(T,0,sizeof(double)*16*ns*S3*rmax);
  for(int k=0;k<nsub;k++){sweep(1,0);sweep(1,1);
   for(int j=0;j<ns;j++)for(int y=0;y<S3;y++){Q q={{1,0,0,0}},w=q;for(int t=j*slab;t<(j+1)*slab;t++){int x=t*S3+y;q=mul(q,U[4*x]);Q S=staple(x,0);double kk=nrm(S),f=I2I1(beta*kk)/kk;S=dag(S);for(int i=0;i<4;i++)S.a[i]*=f;w=mul(w,S);}A[j*S3+y]=q;B[j*S3+y]=w;}
   for(int r=1;r<=rmax;r++){Q*X=r==1?A:B;for(int j=0;j<ns;j++)for(int y=0;y<S3;y++){int y2=(y/st[1]+r)%M*st[1]+y%st[1];double*t=T+16*(((r-1)*ns+j)*(long)S3+y);Q*a=X+j*S3+y,*b=X+j*S3+y2;for(int i=0;i<4;i++)for(int l=0;l<4;l++)t[4*i+l]+=a->a[i]*b->a[l];}}}
  renorm();
  for(int r=1;r<=rmax;r++){double g=0;for(int y=0;y<S3;y++){double C[16];memcpy(C,T+16*((r-1)*(long)ns*S3+y),128);for(int j=1;j<ns;j++){double*t=T+16*(((r-1)*ns+j)*(long)S3+y),E[16]={0};
     for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int e=0;e<4;e++)for(int f=0;f<4;f++)E[4*I_[a][e]+I_[b][f]]+=Sg[a][e]*Sg[b][f]*C[4*a+b]*t[4*e+f];memcpy(C,E,128);}g+=C[0];}
   printf(" %.6e",g/S3/pow(nsub,ns));}
  printf("\n");fflush(stdout);}}
