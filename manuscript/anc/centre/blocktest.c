// SU(2) Wilson, L^4, heat bath + overrelaxation; 19-path blocking (L=3) iterated. Center-sensitivity lower bounds.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
typedef struct{float a,b,c,d;}q;
static unsigned long long s[2];static inline double U(){unsigned long long x=s[0],y=s[1];s[0]=y;x^=x<<23;s[1]=x^y^(x>>17)^(y>>26);return ((s[1]+y)>>11)*1.1102230246251565e-16;}
static inline q M(q x,q y){q r={x.a*y.a-x.b*y.b-x.c*y.c-x.d*y.d,x.a*y.b+x.b*y.a+x.c*y.d-x.d*y.c,x.a*y.c+x.c*y.a+x.d*y.b-x.b*y.d,x.a*y.d+x.d*y.a+x.b*y.c-x.c*y.b};return r;}
static inline q H(q x){q r={x.a,-x.b,-x.c,-x.d};return r;}
static inline q A(q x,q y){q r={x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d};return r;}
static inline q N(q x){float n=1/sqrtf(x.a*x.a+x.b*x.b+x.c*x.c+x.d*x.d);q r={x.a*n,x.b*n,x.c*n,x.d*n};return r;}
typedef struct{int L,V;int*n;q*u;}lat;
static lat mk(int L){lat t;t.L=L;t.V=L*L*L*L;t.n=malloc(sizeof(int)*8*t.V);t.u=malloc(sizeof(q)*4*t.V);int p[4]={1,L,L*L,L*L*L};for(int i=0;i<t.V;i++)for(int m=0;m<4;m++){int c=(i/p[m])%L;t.n[8*i+m]=i+((c+1)%L-c)*p[m];t.n[8*i+4+m]=i+((c+L-1)%L-c)*p[m];}return t;}
static inline q st(lat*t,int i,int m){q r={0,0,0,0};int im=t->n[8*i+m];for(int v=0;v<4;v++)if(v!=m){int iv=t->n[8*i+v],d=t->n[8*i+4+v],dm=t->n[8*d+m];r=A(r,M(M(t->u[4*im+v],H(t->u[4*iv+m])),H(t->u[4*i+v])));r=A(r,M(M(H(t->u[4*dm+v]),H(t->u[4*d+m])),t->u[4*d+v]));}return r;}
static void sweep(lat*t,double be,int or){for(int m=0;m<4;m++)for(int i=0;i<t->V;i++){q S=st(t,i,m);float k=sqrtf(S.a*S.a+S.b*S.b+S.c*S.c+S.d*S.d);q W=H(N(S));q*u=&t->u[4*i+m];
 if(or){q g=M(M(W,H(*u)),W);*u=N(g);continue;}
 double al=be*k,x0;for(;;){double r1=1-U(),r2=1-U(),r3=1-U(),c=cos(2*M_PI*r2);double l=-(log(r1)+c*c*log(r3))/(2*al);double z=U();if(z*z<=1-l){x0=1-2*l;break;}}
 double r=sqrt(1-x0*x0),ct=2*U()-1,ph=2*M_PI*U(),sn=sqrt(1-ct*ct);q x={x0,r*sn*cos(ph),r*sn*sin(ph),r*ct};*u=N(M(x,W));}}
static void block(lat*f,lat*c){int L=c->L;for(int j=0;j<c->V;j++){int x[4]={j%L,(j/L)%L,(j/(L*L))%L,j/(L*L*L)},l=f->L,i=3*(x[0]+l*(x[1]+l*(x[2]+l*x[3])));for(int m=0;m<4;m++){q s={0,0,0,0};int T[3],k=0;for(int v=0;v<4;v++)if(v!=m)T[k++]=v;
 for(int a=-1;a<2;a++)for(int b=-1;b<2;b++)for(int e=-1;e<2;e++){if(abs(a)+abs(b)+abs(e)>2)continue;int r[3]={a,b,e},y=i;q g={1,0,0,0};
  for(int z=0;z<3;z++){if(r[z]>0){g=M(g,f->u[4*y+T[z]]);y=f->n[8*y+T[z]];}else if(r[z]<0){y=f->n[8*y+4+T[z]];g=M(g,H(f->u[4*y+T[z]]));}}
  for(int z=0;z<3;z++){g=M(g,f->u[4*y+m]);y=f->n[8*y+m];}
  for(int z=2;z>=0;z--){if(r[z]>0){y=f->n[8*y+4+T[z]];g=M(g,H(f->u[4*y+T[z]]));}else if(r[z]<0){g=M(g,f->u[4*y+T[z]]);y=f->n[8*y+T[z]];}}
  s=A(s,g);}c->u[4*j+m]=N(s);}}}
static int NB=20;static double HB[4][400][40];
static void meas2(lat*t,double*h){for(int i=0;i<t->V;i++)for(int m=0;m<4;m++){q w=M(t->u[4*i+m],st(t,i,m));int b=(int)((w.a/6+1)*20);if(b<0)b=0;if(b>39)b=39;h[b]+=1;}}
static void meas(lat*t,double*o){double p=0,ap=0,sg=0;for(int i=0;i<t->V;i++){for(int m=0;m<4;m++){q w=M(t->u[4*i+m],st(t,i,m));sg+=w.a>0?1:-1;p+=w.a/6;for(int v=m+1;v<4;v++){q P=M(M(t->u[4*i+m],t->u[4*t->n[8*i+m]+v]),H(M(t->u[4*i+v],t->u[4*t->n[8*i+v]+m])));ap+=fabsf(P.a);}}}o[0]=p/(4.*t->V);o[1]=ap/(6.*t->V);o[2]=sg/(4.*t->V);}
int main(int c,char**v){int L=atoi(v[1]);double be=atof(v[2]);int th=atoi(v[3]),n=atoi(v[4]);s[0]=atoi(v[5])*7919+12345;s[1]=987654321987ULL;for(int i=0;i<50;i++)U();
 lat T[4];int K=0;for(int l=L;l>=3;l/=3){T[K++]=mk(l);if(l%3)break;}for(int i=0;i<4*T[0].V;i++){q e={1,0,0,0};T[0].u[i]=e;}
 for(int k=0;k<th;k++){sweep(&T[0],be,0);for(int a=0;a<3;a++)sweep(&T[0],be,1);}
 double S[4][3]={{0}},Q[4][3]={{0}};for(int k=0;k<n;k++){for(int r=0;r<2;r++){sweep(&T[0],be,0);for(int a=0;a<3;a++)sweep(&T[0],be,1);}for(int j=0;j<K;j++){if(j)block(&T[j-1],&T[j]);double o[3];meas(&T[j],o);if(k<400)meas2(&T[j],HB[j][k]);for(int a=0;a<3;a++){S[j][a]+=o[a];Q[j][a]+=o[a]*o[a];}}}
 for(int j=0;j<K;j++){printf("L %d beta %.2f depth %d coarse %d^4:",L,be,j,T[j].L);for(int a=0;a<3;a++){double m=S[j][a]/n;printf("  %s %.5f(%.5f)",a==0?"P":a==1?"|P|":"sign",m,sqrt(fmax(0,Q[j][a]/n-m*m)/(n-1)));}double r=S[j][0]/S[j][1],g=S[j][2]/n;printf("  D>= %.4f, %.4f\n",2*atanh(fabs(r)),2*atanh(fabs(g)));for(int c0=20;c0<38;c0+=1){double A=0,B=0,a[10]={0},b[10]={0};for(int k=0;k<n&&k<400;k++)for(int x=c0;x<40;x++){int z=k*10/n;a[z]+=HB[j][k][x];b[z]+=HB[j][k][39-x];}for(int z=0;z<10;z++){A+=a[z];B+=b[z];}if(B<30)break;double v=0,mm=log(A/B),jm=0,e[10];for(int z=0;z<10;z++){e[z]=log((A-a[z])/(B-b[z]));jm+=e[z]/10;}for(int z=0;z<10;z++)v+=(e[z]-jm)*(e[z]-jm);printf("   |x|>=%.2f n-=%.0f logratio %.4f(%.4f)\n",(c0-20)/20.,B,mm,sqrt(.9*v));}}}
