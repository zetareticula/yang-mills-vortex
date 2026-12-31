/* Section 20.104, a test and not a proof. D_3(beta;L) for compact U(1), Wilson action, by integration in beta:
   dD_3/dbeta = <S>_{(2L)^4} - 2 <S>_{L x (2L)^3}, S = sum (1 - cos). Metropolis with links in [0,2pi).
   Build: gcc -O3 -march=native -o u1 u1-box-quantity.c -lm      Usage: ./u1 L sweeps */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s=88172645463325252ULL;static inline double rn(){s^=s<<13;s^=s>>7;s^=s<<17;return (s>>11)*(1.0/9007199254740992.0);}
typedef struct{int d[4],V;double*u;int*n,*b;double w;}T;
static T mk(int a,int c){T t;t.d[0]=a;t.d[1]=t.d[2]=t.d[3]=c;t.V=a*c*c*c;t.w=2.5;t.u=calloc(4*t.V,8);t.n=malloc(16*t.V);t.b=malloc(16*t.V);
 for(int x=0;x<t.V;x++){int st=1;for(int m=0;m<4;m++){int c0=(x/st)%t.d[m];t.n[4*x+m]=x+(((c0+1)%t.d[m])-c0)*st;t.b[4*x+m]=x+(((c0+t.d[m]-1)%t.d[m])-c0)*st;st*=t.d[m];}}return t;}
static inline double pl(T*t,int x,int m,int n){return t->u[4*x+m]+t->u[4*t->n[4*x+m]+n]-t->u[4*t->n[4*x+n]+m]-t->u[4*x+n];}
static double loc(T*t,int x,int m){double e=0;for(int n=0;n<4;n++)if(n!=m){int y=t->b[4*x+n];e+=1-cos(pl(t,x,m,n));if(y!=x)e+=1-cos(pl(t,y,m,n));}return e;}
static double run(T*t,double b,int N){double a=0;int k=0;long ac=0,tr=0;for(int i=-N/5;i<N;i++){for(int x=0;x<t->V;x++)for(int m=0;m<4;m++){double o=t->u[4*x+m],e=loc(t,x,m);t->u[4*x+m]=o+t->w*(2*rn()-1);double f=loc(t,x,m);tr++;if(rn()>=exp(-b*(f-e)))t->u[4*x+m]=o;else ac++;}
 if(i<0&&i%10==0){double r=(double)ac/tr;t->w*=r>0.5?1.1:0.9;if(t->w>3.14159)t->w=3.14159;ac=tr=0;}
 if(i>=0){double S=0;for(int x=0;x<t->V;x++)for(int m=0;m<4;m++)for(int n=m+1;n<4;n++)S+=1-cos(pl(t,x,m,n));a+=S;k++;}}return a/k;}
int main(int c,char**v){int L=atoi(v[1]),N=atoi(v[2]);T A=mk(L,2*L),B=mk(2*L,2*L);double D=0,p=0,h=0.025;
 /* at beta=0: <S>=6V up to plaquettes that are trivial on sides of length 1, treated exactly by the program */
 p=run(&B,0,N)-2*run(&A,0,N);for(int i=1;i<=80;i++){double q=run(&B,i*h,N)-2*run(&A,i*h,N);D+=h*(p+q)/2;p=q;if(i%8==0){printf("beta %.2f  D_3 %.4f\n",i*h,D);fflush(stdout);}}}
