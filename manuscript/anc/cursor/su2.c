// SU(2) Wilson action, Ns^3 x Nt periodic (Nt>=2): Kennedy-Pendleton heat bath + overrelaxation. Weight exp(-beta sum(1-Tr U_p/2)).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
typedef struct{float a,b,c,d;}Q;
static inline Q mul(Q x,Q y){return (Q){x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c+x.c*y.a+x.d*y.b-x.b*y.d,x.a*y.d+x.d*y.a+x.b*y.c-x.c*y.b};}
static inline Q dg(Q x){return (Q){x.a,-x.b,-x.c,-x.d};}
static inline Q add(Q x,Q y){return (Q){x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d};}
static uint64_t s[4];static inline uint64_t rl(uint64_t x,int k){return(x<<k)|(x>>(64-k));}
static inline uint64_t nx(){uint64_t r=rl(s[0]+s[3],23)+s[0],t=s[1]<<17;s[2]^=s[0];s[3]^=s[1];s[1]^=s[2];s[0]^=s[3];s[2]^=t;s[3]=rl(s[3],45);return r;}
static inline double U(){return ((nx()>>11)+0.5)*(1.0/9007199254740992.0);}
int Ns,Nt,V;Q*u;int*up,*dn;
static Q staple(int x,int m){Q S={0,0,0,0};int xm=up[4*x+m];for(int n=0;n<4;n++)if(n!=m){int xn=up[4*x+n],xd=dn[4*x+n],xmd=dn[4*xm+n];
 S=add(S,mul(mul(u[4*xm+n],dg(u[4*xn+m])),dg(u[4*x+n])));S=add(S,mul(mul(dg(u[4*xmd+n]),dg(u[4*xd+m])),u[4*xd+n]));}return S;}
static void sweep(double beta,int hb){for(int m=0;m<4;m++)for(int x=0;x<V;x++){Q S=staple(x,m);double k=sqrt((double)S.a*S.a+S.b*S.b+S.c*S.c+S.d*S.d);if(k<1e-12)continue;float ik=1/k;Q W={S.a*ik,S.b*ik,S.c*ik,S.d*ik};Q X;
 if(hb){double al=beta*k,a0;for(;;){double c=cos(2*M_PI*U());double d=-(log(U())+log(U())*c*c)/al;double r=U();if(r*r<=1-0.5*d){a0=1-d;break;}}
  if(a0<-1)a0=-1;double r=sqrt(fmax(0,1-a0*a0)),z=2*U()-1,p=2*M_PI*U(),q=sqrt(1-z*z);X=(Q){a0,r*q*cos(p),r*q*sin(p),r*z};u[4*x+m]=mul(X,dg(W));}
 else{Q Wd=dg(W);Q g=mul(mul(Wd,dg(u[4*x+m])),Wd);u[4*x+m]=g;}
 Q*v=&u[4*x+m];float nn=1/sqrtf(v->a*v->a+v->b*v->b+v->c*v->c+v->d*v->d);v->a*=nn;v->b*=nn;v->c*=nn;v->d*=nn;}}
static double plaq(){double t=0;for(int x=0;x<V;x++)for(int m=0;m<4;m++)for(int n=m+1;n<4;n++)t+=mul(mul(u[4*x+m],u[4*up[4*x+m]+n]),dg(mul(u[4*x+n],u[4*up[4*x+n]+m]))).a;return t/(6.0*V);}
static double poly(){double t=0;int S=Ns*Ns*Ns;for(int i=0;i<S;i++){Q p={1,0,0,0};for(int k=0;k<Nt;k++)p=mul(p,u[4*(i+S*k)+3]);t+=p.a;}return fabs(t/S);}
int main(int c,char**v){Ns=atoi(v[1]);Nt=atoi(v[2]);double beta=atof(v[3]);int th=atoi(v[4]),N=atoi(v[5]);uint64_t z=atoll(v[6])+1000003ULL*Nt+(uint64_t)(beta*1e6);for(int i=0;i<4;i++){z+=0x9e3779b97f4a7c15ULL;uint64_t y=z;y=(y^(y>>30))*0xbf58476d1ce4e5b9ULL;y=(y^(y>>27))*0x94d049bb133111ebULL;s[i]=y^(y>>31);}
 int S=Ns*Ns*Ns;V=S*Nt;u=malloc(sizeof(Q)*4*V);up=malloc(16*V);dn=malloc(16*V);int L[4]={Ns,Ns,Ns,Nt},st[4]={1,Ns,Ns*Ns,S};
 for(int x=0;x<V;x++)for(int m=0;m<4;m++){int q=(x/st[m])%L[m];up[4*x+m]=x+(q==L[m]-1?-(L[m]-1):1)*st[m];dn[4*x+m]=x+(q==0?(L[m]-1):-1)*st[m];u[4*x+m]=(Q){1,0,0,0};}
 for(int i=0;i<th;i++){sweep(beta,1);sweep(beta,0);}
 int B=20;double b[20]={0},pl=0;for(int i=0;i<N;i++){sweep(beta,1);sweep(beta,0);sweep(beta,0);b[(long)i*B/N]+=plaq();pl+=poly();}
 double m=0,e=0;int nb=N/B;for(int i=0;i<B;i++){b[i]/=nb;m+=b[i]/B;}for(int i=0;i<B;i++)e+=(b[i]-m)*(b[i]-m);printf("%d %d %.4f %.7f %.7f %.5f\n",Ns,Nt,beta,m,sqrt(e/(B*(B-1.0))),pl/N);}
