// U(1), d=4, weight (1-x^3)^9, x=(2|F|/d-1)_+, d=1.0<pi/3: zero quadratic term. Structure function of F_12.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>
int L;double *A;static double D=1.0;
#define I4(a,b,c,d) ((((a)*L+(b))*L+(c))*L+(d))
static unsigned long long s=88172645463325252ULL;static double U(){s^=s<<13;s^=s>>7;s^=s<<17;return (s>>11)*1.1102230246251565e-16;}
int up(int i,int m,int st){int x[4]={i/(L*L*L),(i/(L*L))%L,(i/L)%L,i%L};x[m]=(x[m]+st+L)%L;return I4(x[0],x[1],x[2],x[3]);}
double F(int i,int m,int n){double f=A[4*i+m]+A[4*up(i,m,1)+n]-A[4*up(i,n,1)+m]-A[4*i+n];return remainder(f,2*M_PI);}
double lw(double f){double x=2*fabs(f)/D-1;if(x<=0)return 0;if(x>=1)return -1e30;return 9*log(1-x*x*x);}
double loc(int i,int m){double t=0;for(int n=0;n<4;n++)if(n!=m){t+=lw(F(i,m,n));t+=lw(F(up(i,n,-1),m,n));}return t;}
int main(int c,char**v){L=atoi(v[1]);int N=atoi(v[2]),V=L*L*L*L;A=calloc(4*V,8);double st=.35;double S1=0,S3=0,E2=0;int n=0;long ac=0,tr=0;
for(int k=0;k<N+N/5;k++){for(int i=0;i<V;i++)for(int m=0;m<4;m++){double o=A[4*i+m],a=loc(i,m);A[4*i+m]=o+st*(2*U()-1);double b=loc(i,m);tr++;if(b<-1e29||log(U())>b-a)A[4*i+m]=o;else ac++;}
 if(k>=N/5&&k%4==0){for(int m=0;m<4;m++)for(int q=m+1;q<4;q++){int r=0;while(r==m||r==q)r++;complex double z=0,y=0;for(int i=0;i<V;i++){int x[4]={i/(L*L*L),(i/(L*L))%L,(i/L)%L,i%L};double f=F(i,m,q);E2+=f*f/(6.*V);z+=f*cexp(2*M_PI*I*x[m]/L);y+=f*cexp(2*M_PI*I*x[r]/L);}S1+=creal(z*conj(z))/V/6;S3+=creal(y*conj(y))/V/6;}n++;}}
printf("L=%d <F^2>=%.4f  S(k in plane)=%.4f  S(k transverse)=%.2e  acc %.2f n=%d\n",L,E2/n,S1/n,S3/n,(double)ac/tr,n);}
