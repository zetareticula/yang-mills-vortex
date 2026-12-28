// SU(2), slab of n layers between two frozen slices taken from the 4D ensemble; two replicas given the slices.
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef struct{double a,b,c,d;}q;
static unsigned long long s[2];
static inline unsigned long long nx(){unsigned long long a=s[0],b=s[1];s[0]=b;a^=a<<23;s[1]=a^b^(a>>17)^(b>>26);return s[1]+b;}
static inline double U(){return ((nx()>>11)+0.5)/9007199254740992.0;}
static inline q mul(q x,q y){q r={x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c-x.b*y.d+x.c*y.a+x.d*y.b,x.a*y.d+x.b*y.c-x.c*y.b+x.d*y.a};return r;}
static inline q cj(q x){q r={x.a,-x.b,-x.c,-x.d};return r;}
int L,V;double B;q*u;
#define I(t,x,y,z) ((((t)*L+(x))*L+(y))*L+(z))
int *up,*dn;
static q hb(q st){double k=sqrt(st.a*st.a+st.b*st.b+st.c*st.c+st.d*st.d);double al=B*k,x0;
 // density exp(al x0) sqrt(1-x0^2)  (Kennedy-Pendleton)
 for(;;){double r1=-log(U()),r2=-log(U()),c=cos(2*M_PI*U());double l=(r1*c*c+r2)/al;/* 1-x0=l */
  double r=U();if(l<2&&r*r<=1-l/2){x0=1-l;break;}}
 double r=sqrt(1-x0*x0),ct=2*U()-1,ph=2*M_PI*U(),sn=sqrt(1-ct*ct);
 q g={x0,r*sn*cos(ph),r*sn*sin(ph),r*ct};q w={st.a/k,-st.b/k,-st.c/k,-st.d/k};return mul(g,w);}
static q staple(q*w,int i,int m){q S={0,0,0,0};for(int n=0;n<4;n++)if(n!=m){
 int a=up[4*i+m],b=up[4*i+n],c=dn[4*i+n],e=up[4*c+m];
 q p=mul(mul(w[4*a+n],cj(w[4*b+m])),cj(w[4*i+n])),r=mul(mul(cj(w[4*e+n]),cj(w[4*c+m])),w[4*c+n]);
 S.a+=p.a+r.a;S.b+=p.b+r.b;S.c+=p.c+r.c;S.d+=p.d+r.d;}return S;}
int main(int ac,char**v){L=atoi(v[1]);B=atof(v[2]);int n=atoi(v[3]),th=atoi(v[4]),nc=atoi(v[5]),in=atoi(v[6]);s[0]=atoi(v[7])*7919ULL+88172645463325252ULL;s[1]=362436069362436069ULL;for(int i=0;i<50;i++)nx();
 V=L*L*L*L;u=malloc(4*V*sizeof(q));q*w[2];w[0]=malloc(4*V*sizeof(q));w[1]=malloc(4*V*sizeof(q));up=malloc(16*V);dn=malloc(16*V);
 for(int t=0;t<L;t++)for(int x=0;x<L;x++)for(int y=0;y<L;y++)for(int z=0;z<L;z++){int i=I(t,x,y,z);
  up[4*i]=I((t+1)%L,x,y,z);up[4*i+1]=I(t,(x+1)%L,y,z);up[4*i+2]=I(t,x,(y+1)%L,z);up[4*i+3]=I(t,x,y,(z+1)%L);
  dn[4*i]=I((t+L-1)%L,x,y,z);dn[4*i+1]=I(t,(x+L-1)%L,y,z);dn[4*i+2]=I(t,x,(y+L-1)%L,z);dn[4*i+3]=I(t,x,y,(z+L-1)%L);}
 for(int i=0;i<4*V;i++)u[i]=(q){1,0,0,0};
 #define SW(w,i,m) w[4*(i)+(m)]=hb(staple(w,i,m))
 int V3=L*L*L;double tq=0,tq2=0;
 for(int c=0;c<nc;c++){for(int k=0;k<(c?20:th);k++)for(int i=0;i<V;i++)for(int m=0;m<4;m++)SW(u,i,m);
  memcpy(w[0],u,4*V*sizeof(q));memcpy(w[1],u,4*V*sizeof(q));
  // replica 0 starts at the true configuration, replica 1 from random time links (centre + noise)
  for(int i=0;i<n*V3;i++){double g=U()*6.283,h=U()*6.283;w[1][4*i]=(q){cos(g)*cos(h),cos(g)*sin(h),sin(g)*cos(h),sin(g)*sin(h)};}
  double Q=0;int cnt=0;
  for(int k=0;k<in;k++){for(int r=0;r<2;r++)for(int i=0;i<n*V3;i++)for(int m=0;m<4;m++)if(m==0||i>=V3)SW(w[r],i,m);
   if(k>=in/3){double M=0;for(int x=0;x<V3;x++){q A={1,0,0,0},D=A;for(int t=0;t<n;t++){A=mul(A,w[0][4*(t*V3+x)]);D=mul(D,w[1][4*(t*V3+x)]);}M+=mul(A,cj(D)).a;}M/=V3;Q+=M*M;cnt++;}}
  Q/=cnt;tq+=Q;tq2+=Q*Q;}
 tq/=nc;tq2/=nc;printf("L=%2d beta=%.2f n=%d  <Q^2>=%.5f +- %.5f\n",L,B,n,tq,sqrt((tq2-tq*tq)/(nc>1?nc-1:1)));return 0;}
