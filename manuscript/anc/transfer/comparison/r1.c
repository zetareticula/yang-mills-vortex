#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
// SU(2) Wilson, weight exp(beta/2 Re tr U_p); heatbath (Kennedy-Pendleton) + overrelaxation. usage: Ns Nt beta sweeps seed
typedef struct{double a,b,c,d;}q;
static uint64_t s[4];static inline uint64_t rl(uint64_t x,int k){return(x<<k)|(x>>(64-k));}
static inline double rn(){uint64_t r=rl(s[1]*5,7)*9,t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return((r>>11)+0.5)/9007199254740992.0;}
static inline q mul(q x,q y){q r={x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c+x.c*y.a+x.d*y.b-x.b*y.d,x.a*y.d+x.d*y.a+x.b*y.c-x.c*y.b};return r;}
static inline q cj(q x){q r={x.a,-x.b,-x.c,-x.d};return r;}
int D[4],V;q*U;int(*up)[4],(*dn)[4];
static inline q staple(int x,int m){q S={0,0,0,0};for(int n=0;n<4;n++)if(n!=m){
 q t=mul(mul(U[4*up[x][m]+n],cj(U[4*up[x][n]+m])),cj(U[4*x+n]));int y=dn[x][n];q u=mul(mul(cj(U[4*up[y][m]+n]),cj(U[4*y+m])),U[4*y+n]);
 S.a+=t.a+u.a;S.b+=t.b+u.b;S.c+=t.c+u.c;S.d+=t.d+u.d;}return S;}
static double plaq(){double p=0;for(int x=0;x<V;x++)for(int m=0;m<4;m++)for(int n=m+1;n<4;n++)p+=mul(mul(U[4*x+m],U[4*up[x][m]+n]),cj(mul(U[4*x+n],U[4*up[x][n]+m]))).a;return p/(6.*V);}

static q lp(int x,int m,int R,int n,int T){q r={1,0,0,0};int y=x;for(int i=0;i<R;i++){r=mul(r,U[4*y+m]);y=up[y][m];}for(int i=0;i<T;i++){r=mul(r,U[4*y+n]);y=up[y][n];}for(int i=0;i<R;i++){y=dn[y][m];r=mul(r,cj(U[4*y+m]));}for(int i=0;i<T;i++){y=dn[y][n];r=mul(r,cj(U[4*y+n]));}return r;}
int main(int c,char**v){int Ns=atoi(v[1]),Nt=atoi(v[2]);double b=atof(v[3]);int N=atoi(v[4]);uint64_t z=atoll(v[5]);for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t y=z;y=(y^(y>>30))*0xbf58476d1ce4e5b9ULL;y=(y^(y>>27))*0x94d049bb133111ebULL;s[i]=y^(y>>31);}
 D[0]=D[1]=D[2]=Ns;D[3]=Nt;V=Ns*Ns*Ns*Nt;U=malloc(sizeof(q)*4*V);up=malloc(sizeof(int)*4*V);dn=malloc(sizeof(int)*4*V);
 for(int x=0;x<V;x++){int k[4],t=x;for(int m=0;m<4;m++){k[m]=t%D[m];t/=D[m];}int st=1;for(int m=0;m<4;m++){up[x][m]=x+((k[m]+1)%D[m]-k[m])*st;dn[x][m]=x+((k[m]+D[m]-1)%D[m]-k[m])*st;st*=D[m];}}
 for(int i=0;i<4*V;i++)U[i]=(q){1,0,0,0};
 int th=N/10+200,nb=40,bl=N/nb;double B[40]={0},w12[40]={0},w22[40]={0};
 for(int i=-th;i<bl*nb;i++){for(int o=0;o<NO;o++)for(int x=0;x<V;x++)for(int m=0;m<4;m++){q S=staple(x,m);double k=sqrt(S.a*S.a+S.b*S.b+S.c*S.c+S.d*S.d);q W=k>1e-14?(q){S.a/k,S.b/k,S.c/k,S.d/k}:(q){1,0,0,0};
   if(o){q g=mul(mul(cj(W),cj(U[4*x+m])),cj(W));double n=1/sqrt(g.a*g.a+g.b*g.b+g.c*g.c+g.d*g.d);U[4*x+m]=(q){g.a*n,g.b*n,g.c*n,g.d*n};}
   else{double al=b*k,a0;if(al>1.7){double d;for(;;){double r1=-log(rn())/al,r2=-log(rn())/al,cc=cos(2*M_PI*rn());d=r1*cc*cc+r2;double r=rn();if(r*r<=1-d/2)break;}a0=1-d;}
    else{for(;;){double e=exp(-2*al);a0=al>1e-9?1+log(e+rn()*(1-e))/al:2*rn()-1;double r=rn();if(r*r<=1-a0*a0)break;}}
    double r=sqrt(fmax(0,1-a0*a0)),ct=2*rn()-1,sn=sqrt(1-ct*ct),f=2*M_PI*rn();q g={a0,r*sn*cos(f),r*sn*sin(f),r*ct};U[4*x+m]=mul(g,cj(W));}}
  if(i>=0){B[i/bl]+=plaq()/bl;
#ifdef LOOPS
 for(int x=0;x<V;x++)for(int m=0;m<4;m++)for(int n=0;n<4;n++)if(n!=m){w12[i/bl]+=lp(x,m,1,n,2).a/(12.*V*bl);if(m<n)w22[i/bl]+=lp(x,m,2,n,2).a/(6.*V*bl);}
#endif
}}
 double a=0,e=0;for(int i=0;i<nb;i++)a+=B[i]/nb;for(int i=0;i<nb;i++)e+=(B[i]-a)*(B[i]-a);
#ifdef LOOPS
 double A=0,C=0,X[40],xm=0,xe=0;for(int i=0;i<nb;i++){A+=w12[i]/nb;C+=w22[i]/nb;}
 double P=0;for(int i=0;i<nb;i++)P+=B[i]/nb;for(int i=0;i<nb;i++){double p=(P*nb-B[i])/(nb-1),r=(A*nb-w12[i])/(nb-1),t=(C*nb-w22[i])/(nb-1);X[i]=-log(t*p/(r*r));xm+=X[i]/nb;}
 for(int i=0;i<nb;i++)xe+=(X[i]-xm)*(X[i]-xm);printf("chi22 %s P=%.5f W12=%.6f W22=%.6f chi=%.4f(%.4f) a*sqrt(sigma)=%.4f\n",v[3],P,A,C,-log(C*P/(A*A)),sqrt(xe*(nb-1)/nb),sqrt(fabs(-log(C*P/(A*A)))));
#endif
 printf("%d %d %s %.9f %.2e\n",Ns,Nt,v[3],a,sqrt(e/nb/(nb-1)));}
