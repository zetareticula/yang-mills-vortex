// SU(2): (1) exponents of volumes of almost commuting quadruples and almost anticommuting pairs; (2) beta*(E S(2^4)-2 E S(1x2^3)) = beta dD3/dbeta at L=1, and twisted minus untwisted action
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <stdint.h>
typedef struct{double a[4];}Q;
static uint64_t S0=88172645463325252ULL;static inline double U(){S0^=S0<<13;S0^=S0>>7;S0^=S0<<17;return (S0>>11)*1.1102230246251565e-16;}
static double G(){double u=U()+1e-300,v=U();return sqrt(-2*log(u))*cos(6.283185307179586*v);}
static inline Q M(Q x,Q y){Q r;double*a=x.a,*b=y.a;r.a[0]=a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];r.a[1]=a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2];r.a[2]=a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1];r.a[3]=a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0];return r;}
static inline Q D(Q x){x.a[1]=-x.a[1];x.a[2]=-x.a[2];x.a[3]=-x.a[3];return x;}
static Q nz(Q q){double n=0;for(int i=0;i<4;i++)n+=q.a[i]*q.a[i];n=1/sqrt(n);for(int i=0;i<4;i++)q.a[i]*=n;return q;}
static Q rd(double e){Q q;q.a[0]=1;for(int i=1;i<4;i++)q.a[i]=e*G();return nz(q);}
int L[4],V;Q u[64][4];int up[64][4],dn[64][4];int tw;int co[64][4];
static double pl(int x,int m,int n){Q p=M(M(u[x][m],u[up[x][m]][n]),M(D(u[up[x][n]][m]),D(u[x][n])));double t=p.a[0];if(tw&&m==0&&n==1&&co[x][0]==0&&co[x][1]==0)t=-t;return 1-t;}
static double act(){double s=0;for(int x=0;x<V;x++)for(int m=0;m<4;m++)for(int n=m+1;n<4;n++)s+=pl(x,m,n);return s;}
static void geo(){V=L[0]*L[1]*L[2]*L[3];for(int x=0;x<V;x++){int y=x,c[4];for(int m=0;m<4;m++){c[m]=y%L[m];y/=L[m];co[x][m]=c[m];}for(int m=0;m<4;m++){int d[4];memcpy(d,c,16);d[m]=(c[m]+1)%L[m];up[x][m]=d[0]+L[0]*(d[1]+L[1]*(d[2]+L[2]*d[3]));d[m]=(c[m]+L[m]-1)%L[m];dn[x][m]=d[0]+L[0]*(d[1]+L[1]*(d[2]+L[2]*d[3]));}}}
static double loc(int x,int m){ // plaquettes containing link (x,m), each once
 double s=0;for(int n=0;n<4;n++)if(n!=m){int a=m<n?m:n,b=m<n?n:m;s+=pl(x,a,b);int y=dn[x][n];if(y!=x)s+=pl(y,a,b);}return s;}
static void run(double be,int t,long nt,double*mean,double*err){tw=t;double e=0.9/sqrt(be);
 for(int x=0;x<V;x++)for(int m=0;m<4;m++)u[x][m]=rd(t?1.0:0.0);
 if(t){for(double b=0.5;b<be;b*=1.05)for(int k=0;k<60;k++)for(int x=0;x<V;x++)for(int m=0;m<4;m++){Q o=u[x][m];double s=loc(x,m);u[x][m]=M(rd(0.9/sqrt(b)),o);if(U()>=exp(-b*(loc(x,m)-s)))u[x][m]=o;}}
 double sb[40]={0};long pb=nt/40;for(long i=-nt/10;i<nt;i++){for(int x=0;x<V;x++)for(int m=0;m<4;m++)for(int h=0;h<3;h++){Q o=u[x][m];double s=loc(x,m);u[x][m]=M(rd(e*(h==2?2.2:h==1?1:0.5)),o);if(U()>=exp(-be*(loc(x,m)-s)))u[x][m]=o;}
  // global moves: rotate all links of one direction crossing a plane (moves torons)
  for(int m=0;m<4;m++){Q g=rd(0.5*pow(be,-0.25));static Q sv[64];double s=act();for(int x=0;x<V;x++)if(co[x][m]==0){sv[x]=u[x][m];u[x][m]=M(g,u[x][m]);}if(U()>=exp(-be*(act()-s)))for(int x=0;x<V;x++)if(co[x][m]==0)u[x][m]=sv[x];}
  if(i%1000==0)for(int x=0;x<V;x++)for(int m=0;m<4;m++)u[x][m]=nz(u[x][m]);
  if(i>=0&&i/pb<40)sb[i/pb]+=act()/pb;}
 double a=0,b=0;for(int i=0;i<40;i++)a+=sb[i]/40;for(int i=0;i<40;i++)b+=(sb[i]-a)*(sb[i]-a);*mean=a;*err=sqrt(b/40/39);}
int main(int c,char**v){
 if(c>1&&v[1][0]=='v'){long n=atol(v[2]);double ep[10];long h[10]={0},g[10]={0};for(int i=0;i<10;i++)ep[i]=0.8*pow(0.8,i);
  for(long k=0;k<n;k++){Q H[4];double w[4];for(int i=0;i<4;i++){for(int j=0;j<4;j++)H[i].a[j]=G();H[i]=nz(H[i]);}double mx=0;
   for(int i=0;i<4&&mx<ep[0];i++)for(int j=i+1;j<4;j++){double*a=H[i].a,*b=H[j].a;double x=a[2]*b[3]-a[3]*b[2],y=a[3]*b[1]-a[1]*b[3],z=a[1]*b[2]-a[2]*b[1];double q=2*sqrt(x*x+y*y+z*z);if(q>mx)mx=q;}
   for(int i=0;i<10;i++)if(mx<ep[i])h[i]++;
   Q p=M(M(H[0],H[1]),M(D(H[0]),D(H[1])));double t=sqrt(fmax(0,2+2*p.a[0]));for(int i=0;i<10;i++)if(t<ep[i])g[i]++;}
  for(int i=0;i<9;i++)printf("eps %.3f  commuting quadruples: exponent in s %.2f (n=%ld)   twisted pairs: %.2f\n",ep[i],log((double)h[i]/h[i+1])/log(1.25)/2,h[i+1],log((double)g[i]/g[i+1])/log(1.25)/2);return 0;}
 double bs[]={8,16,32,64,128,256};long nt=atol(v[1]);S0+=atol(v[2])*7919;double b=bs[atoi(v[3])];double A,B,C2,ea,eb,ec;
 L[0]=L[1]=L[2]=L[3]=2;geo();run(b,0,nt,&A,&ea);run(b,1,nt,&C2,&ec);L[0]=1;geo();run(b,0,2*nt,&B,&eb);
 printf("beta %g: beta*dD3/dbeta = %.2f(%.2f);  beta*(E_tw-E_0) on 2^4 = %.2f(%.2f); S_tw*beta=%.2f (72 predicted)\n",b,b*(A-2*B),b*hypot(ea,2*eb),b*(C2-A),b*hypot(ea,ec),b*C2);}
