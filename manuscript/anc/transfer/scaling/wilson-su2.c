// SU(2) Wilson theory: heat bath + overrelaxation, Wilson flow, energy density correlator.
// usage: wilson-su2 L beta ntherm nmeas nsep tflowmax dt seed out ; writes per configuration, at flow times listed, E_mean and correlators
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
typedef struct{double a[4];}Q;
static uint64_t s[4];static inline uint64_t rl(uint64_t x,int k){return(x<<k)|(x>>(64-k));}
static inline double rnd(){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return((r>>11)+0.5)*(1.0/9007199254740992.0);}
static void seed(uint64_t x){for(int i=0;i<4;i++){x+=0x9e3779b97f4a7c15ULL;uint64_t z=x;z=(z^(z>>30))*0xbf58476d1ce4e5b9ULL;z=(z^(z>>27))*0x94d049bb133111ebULL;s[i]=z^(z>>31);}}
static inline Q mul(Q x,Q y){Q r;r.a[0]=x.a[0]*y.a[0]-x.a[1]*y.a[1]-x.a[2]*y.a[2]-x.a[3]*y.a[3];
r.a[1]=x.a[0]*y.a[1]+x.a[1]*y.a[0]+x.a[2]*y.a[3]-x.a[3]*y.a[2];r.a[2]=x.a[0]*y.a[2]+x.a[2]*y.a[0]+x.a[3]*y.a[1]-x.a[1]*y.a[3];r.a[3]=x.a[0]*y.a[3]+x.a[3]*y.a[0]+x.a[1]*y.a[2]-x.a[2]*y.a[1];return r;}
static inline Q dag(Q x){x.a[1]=-x.a[1];x.a[2]=-x.a[2];x.a[3]=-x.a[3];return x;}
static inline Q add(Q x,Q y){for(int i=0;i<4;i++)x.a[i]+=y.a[i];return x;}
static int L,V;static int *up,*dn;static Q*U,*W;
static Q staple(Q*U,int x,int m){Q S={{0,0,0,0}};int xm=up[4*x+m];for(int n=0;n<4;n++)if(n!=m){int xn=up[4*x+n],y=dn[4*x+n],ym=up[4*y+m];
 S=add(S,mul(mul(U[4*xm+n],dag(U[4*xn+m])),dag(U[4*x+n])));S=add(S,mul(mul(dag(U[4*ym+n]),dag(U[4*y+m])),U[4*y+n]));}return S;}
static void hb(int x,int m,double beta){Q S=staple(U,x,m);double k=sqrt(S.a[0]*S.a[0]+S.a[1]*S.a[1]+S.a[2]*S.a[2]+S.a[3]*S.a[3]);double al=beta*k,a0,d;
 do{double r1=1-rnd(),r2=rnd(),r3=1-rnd(),c=cos(2*M_PI*r2);d=-(log(r1)+c*c*log(r3))/al;double r=rnd();if(r*r<=1-d/2&&d<2)break;}while(1);a0=1-d;
 double z=2*rnd()-1,ph=2*M_PI*rnd(),r=sqrt(1-a0*a0),q=sqrt(1-z*z);Q X={{a0,r*q*cos(ph),r*q*sin(ph),r*z}};Q Vd=dag(S);for(int i=0;i<4;i++)Vd.a[i]/=k;U[4*x+m]=mul(X,Vd);}
static void orx(int x,int m){Q S=staple(U,x,m);double k2=0;for(int i=0;i<4;i++)k2+=S.a[i]*S.a[i];Q Vd=dag(S);Q R=mul(mul(Vd,dag(U[4*x+m])),Vd);for(int i=0;i<4;i++)U[4*x+m].a[i]=R.a[i]/k2;}
static void renorm(Q*U){for(int i=0;i<4*V;i++){double n=0;for(int j=0;j<4;j++)n+=U[i].a[j]*U[i].a[j];n=1/sqrt(n);for(int j=0;j<4;j++)U[i].a[j]*=n;}}
static double*Z;
static void flowstep(double e){ // Luescher RK3; force: -traceless antihermitian part of U*staple (g0^2 S = sum tr(1-P)*2)
 static const double A[3]={0,-17./36,-8./9*0+0},B[3]={0,0,0};(void)A;(void)B;
 double c1[3]={1./4,8./9,3./4},c0[3]={0,-17./36,-1.};memset(Z,0,sizeof(double)*12*V);
 for(int st=0;st<3;st++){static double*F=0;if(!F)F=malloc(sizeof(double)*12*V);
  for(int x=0;x<V;x++)for(int m=0;m<4;m++){Q P=mul(W[4*x+m],staple(W,x,m));for(int j=0;j<3;j++)F[12*x+3*m+j]=-P.a[j+1];}
  // Z0 ; 8/9 Z1 -17/36 Z0 ; 3/4 Z2 -8/9 Z1 +17/36 Z0
  for(int i=0;i<12*V;i++)Z[i]=c1[st]*F[i]+c0[st]*Z[i]*(st==1?4.0:1.0);
  for(int l=0;l<4*V;l++){double*z=Z+3*l,n=e*sqrt(z[0]*z[0]+z[1]*z[1]+z[2]*z[2]);double sn=n>1e-12?e*sin(n)/n:e;Q X={{cos(n),sn*z[0],sn*z[1],sn*z[2]}};W[l]=mul(X,W[l]);}}
 renorm(W);}
static void clover(double*E){for(int x=0;x<V;x++){double e=0;for(int m=0;m<4;m++)for(int n=m+1;n<4;n++){int xm=up[4*x+m],xn=up[4*x+n],dm=dn[4*x+m],d_n=dn[4*x+n];int xmdn=dn[4*xm+n],dmxn=up[4*dm+n],dmdn=dn[4*dm+n];
 Q p=mul(mul(W[4*x+m],W[4*xm+n]),mul(dag(W[4*xn+m]),dag(W[4*x+n])));
 p=add(p,mul(mul(W[4*x+n],dag(W[4*dmxn+m])),mul(dag(W[4*dm+n]),W[4*dm+m])));
 p=add(p,mul(mul(dag(W[4*dm+m]),dag(W[4*dmdn+n])),mul(W[4*dmdn+m],W[4*d_n+n])));
 p=add(p,mul(mul(dag(W[4*d_n+n]),W[4*d_n+m]),mul(W[4*xmdn+n],dag(W[4*x+m]))));
 for(int j=1;j<4;j++)e+=p.a[j]*p.a[j]/16;} E[x]=2*e;}} // F=i f_j sigma_j, E=1/2 sum_{m<n}*2... = sum_{m<n} 2 f^2 *... (G^a=2f_j => 1/4 G^a G^a over all mn = 1/2 sum_{m<n} 4 f^2)
#define NV 15
static const int vec[NV][4]={{2,0,0,0},{1,1,1,1},{3,0,0,0},{2,2,1,0},{4,0,0,0},{2,2,2,2},{5,0,0,0},{4,3,0,0},{6,0,0,0},{4,4,2,0},{3,3,3,3},{10,0,0,0},{8,6,0,0},{7,0,0,0},{5,4,2,2}};
int main(int c,char**v){L=atoi(v[1]);double beta=atof(v[2]);int nt=atoi(v[3]),nm=atoi(v[4]),ns=atoi(v[5]);double dt=atof(v[6]);seed(atoll(v[7]));FILE*o=fopen(v[8],"w");int nft=c-9;double*ft=malloc(8*(nft+1));for(int i=0;i<nft;i++)ft[i]=atof(v[9+i]);
 V=L*L*L*L;up=malloc(16*V);dn=malloc(16*V);U=malloc(sizeof(Q)*4*V);W=malloc(sizeof(Q)*4*V);Z=malloc(sizeof(double)*12*V);double*E=malloc(8*V);int p[4]={1,L,L*L,L*L*L};
 for(int x=0;x<V;x++)for(int m=0;m<4;m++){int k=(x/p[m])%L;up[4*x+m]=x+((k+1)%L-k)*p[m];dn[4*x+m]=x+((k+L-1)%L-k)*p[m];}
 for(int i=0;i<4*V;i++){U[i]=(Q){{1,0,0,0}};}
 for(int it=0;it<nt+nm*ns;it++){for(int m=0;m<4;m++)for(int x=0;x<V;x++)hb(x,m,beta);for(int r=0;r<3;r++)for(int m=0;m<4;m++)for(int x=0;x<V;x++)orx(x,m);if(it%20==0)renorm(U);
  if(it<nt||(it-nt)%ns)continue;memcpy(W,U,sizeof(Q)*4*V);double t=0;int k=0;
  while(k<nft){flowstep(dt);t+=dt;if(t>ft[k]-1e-9){clover(E);double av=0;for(int x=0;x<V;x++)av+=E[x];av/=V;
    fprintf(o,"%d %g %.10g",it,ft[k],av);
    for(int mu=0;mu<4;mu++){double sl[64]={0};for(int x=0;x<V;x++)sl[(x/p[mu])%L]+=E[x]/(V/L);for(int d=0;d<=L/2;d++){double cc=0;for(int i=0;i<L;i++)cc+=sl[i]*sl[(i+d)%L];fprintf(o," %.12g",cc/L);}}
    for(int q=0;q<NV;q++){double cc=0;int cnt=0;static int pm[24][4];int np=0;for(int a=0;a<4;a++)for(int b=0;b<4;b++)for(int d=0;d<4;d++)for(int e=0;e<4;e++)if(a!=b&&a!=d&&a!=e&&b!=d&&b!=e&&d!=e){int w[4]={vec[q][a],vec[q][b],vec[q][d],vec[q][e]};int dup=0;for(int h=0;h<np;h++)if(!memcmp(pm[h],w,16))dup=1;if(!dup)memcpy(pm[np++],w,16);}
     for(int h=0;h<np;h++)for(int sg=0;sg<8;sg++){int w[4],bad=0,nz=0;memcpy(w,pm[h],16);int first=1;for(int i=0,b=0;i<4;i++)if(w[i]){if(first){first=0;}else{if((sg>>b)&1)w[i]=-w[i];b++;nz=b;}}if(sg>>nz)bad=1;if(bad)continue;
       int sh[4][64];for(int i=0;i<4;i++)for(int j=0;j<L;j++)sh[i][j]=((j+w[i]+2*L)%L)*p[i];double z=0;int x=0;for(int d=0;d<L;d++)for(int cc2=0;cc2<L;cc2++)for(int b=0;b<L;b++){int bs=sh[3][d]+sh[2][cc2]+sh[1][b];for(int a=0;a<L;a++,x++)z+=E[x]*E[bs+sh[0][a]];}cc+=z/V;cnt++;}
     fprintf(o," %.12g",cc/cnt);}
    fprintf(o,"\n");k++;}}
  fflush(o);}
 return 0;}
