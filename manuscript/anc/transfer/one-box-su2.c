// SU(2), W independent copies in SIMD lanes. Identity: 1-exp(-D) = E[(1-exp(-D1))(1-exp(-D2))]/2, see the section "One box in SU(2)". Usage: one-box-su2 L beta outer inner seed seconds
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#define W 16
#define F _Pragma("omp simd") for(int w=0;w<W;w++)
typedef struct{float a[4][W];}__attribute__((aligned(64))) q;typedef struct{float v[W];}__attribute__((aligned(64))) f;
static unsigned rs[4][W];
static inline void rnd(float*r){F{unsigned t=rs[0][w]^(rs[0][w]<<11);rs[0][w]=rs[1][w];rs[1][w]=rs[2][w];rs[2][w]=rs[3][w];rs[3][w]=rs[3][w]^(rs[3][w]>>19)^t^(t>>8);r[w]=((rs[3][w]>>8)+.5f)*5.9604645e-08f;}}
static void seed(int s){unsigned long long z=s*0x9E3779B97F4A7C15ULL+1;for(int i=0;i<4;i++)for(int w=0;w<W;w++){z+=0x9E3779B97F4A7C15ULL;unsigned long long y=z;y=(y^(y>>30))*0xBF58476D1CE4E5B9ULL;y=(y^(y>>27))*0x94D049BB133111EBULL;rs[i][w]=(y^(y>>31))|1;}float r[W];for(int i=0;i<50;i++)rnd(r);}
static inline __attribute__((always_inline)) void mul3(q*r,const q*x,int cx,const q*y,int cy){float sx=cx?-1:1,sy=cy?-1:1;F{float a0=x->a[0][w],a1=sx*x->a[1][w],a2=sx*x->a[2][w],a3=sx*x->a[3][w],b0=y->a[0][w],b1=sy*y->a[1][w],b2=sy*y->a[2][w],b3=sy*y->a[3][w];
 r->a[0][w]=a0*b0-a1*b1-a2*b2-a3*b3;r->a[1][w]=a0*b1+a1*b0+a2*b3-a3*b2;r->a[2][w]=a0*b2+a2*b0+a3*b1-a1*b3;r->a[3][w]=a0*b3+a3*b0+a1*b2-a2*b1;}}
// M += g * X Y Z with conjugations
static inline __attribute__((always_inline)) void st3(q*M,const q*x,int cx,const q*y,int cy,const q*z,int cz,float g){q t,u;mul3(&t,x,cx,y,cy);mul3(&u,&t,0,z,cz);for(int k=0;k<4;k++)F M->a[k][w]+=g*u.a[k][w];}
static float be,tab[8002];
static void mk(){for(int i=0;i<=8001;i++){double k=i*.01,A=0,B=0;int M=400;for(int j=0;j<=M;j++){double t=M_PI*j/M,w=(j==0||j==M)?.5:1,e=exp(k*(cos(t)-1))*sin(t)*sin(t)*w;A+=e*cos(t);B+=e;}tab[i]=A/B;}}
static inline void nrm(const q*M,float*n){F n[w]=sqrtf(M->a[0][w]*M->a[0][w]+M->a[1][w]*M->a[1][w]+M->a[2][w]*M->a[2][w]+M->a[3][w]*M->a[3][w]+1e-20f);}
static void hb(q*u,const q*M){float k[W],al[W],x0[W],r1[W],r2[W],r3[W],r4[W];int ok[W]={0},left=1;nrm(M,k);F al[w]=be*k[w]+1e-6f;
 // Creutz proposal for small al, Kennedy-Pendleton otherwise; both exact
 while(left){rnd(r1);rnd(r2);rnd(r3);rnd(r4);F{float c=cosf(6.2831853f*r2[w]),d=-(logf(r1[w])+c*c*logf(r3[w]))/al[w];int a1=(d<=2)&(r4[w]*r4[w]<=1-.5f*d);float lo=expf(-2*al[w]),y=lo+r1[w]*(1-lo),z=1+logf(y)/al[w];int a2=(r4[w]*r4[w]<=1-z*z);int big=al[w]>1.2f;float nx=big?1-d:z;int a=big?a1:a2;int tk=a&!ok[w];x0[w]=tk?nx:x0[w];ok[w]=ok[w]|a;}left=0;F left|=!ok[w];}
 rnd(r1);rnd(r2);q X,R;F{float t=sqrtf(fmaxf(0,1-x0[w]*x0[w])),z=2*r1[w]-1,h=sqrtf(fmaxf(0,1-z*z)),p=6.2831853f*r2[w];X.a[0][w]=x0[w];X.a[1][w]=t*h*cosf(p);X.a[2][w]=t*h*sinf(p);X.a[3][w]=t*z;}
 mul3(&R,&X,0,M,1);nrm(&R,k);for(int i=0;i<4;i++)F u->a[i][w]=R.a[i][w]/k[w];}
static void orl(q*u,const q*M){q t,r;float n[W];mul3(&t,M,1,u,1);mul3(&r,&t,0,M,1);nrm(&r,n);for(int i=0;i<4;i++)F u->a[i][w]=r.a[i][w]/n[w];}
static int L,V3;static int*nb;
static void geo(){V3=L*L*L;nb=malloc(24*V3);int p[3]={1,L,L*L};for(int x=0;x<V3;x++){int c[3]={x%L,(x/L)%L,x/(L*L)};for(int i=0;i<3;i++){nb[6*x+i]=x+((c[i]+1)%L-c[i])*p[i];nb[6*x+3+i]=x+((c[i]+L-1)%L-c[i])*p[i];}}}
static void*al(size_t n){void*p=aligned_alloc(64,(n+63)/64*64);return p;}
static inline void sst(q*S,int x,int i,q*M){int xi=nb[6*x+i];for(int j=0;j<3;j++)if(j!=i){int xj=nb[6*x+j],d=nb[6*x+3+j],di=nb[6*d+i];st3(M,&S[3*xi+j],0,&S[3*xj+i],1,&S[3*x+j],1,1);st3(M,&S[3*di+j],1,&S[3*d+i],1,&S[3*d+j],0,1);}}
static inline void tst(q*T,q*lo,q*up,int x,float w,q*M){for(int i=0;i<3;i++){int f=nb[6*x+i],b=nb[6*x+3+i];st3(M,&up[3*x+i],0,&T[f],1,&lo[3*x+i],1,w);st3(M,&up[3*b+i],1,&T[b],1,&lo[3*b+i],0,w);}}
typedef struct{int n;q**S,**T;}tor;
static tor mkt(int n){tor t;t.n=n;t.S=malloc(8*n);t.T=malloc(8*n);for(int i=0;i<n;i++){t.S[i]=al(sizeof(q)*3*V3);t.T[i]=al(sizeof(q)*V3);memset(t.S[i],0,sizeof(q)*3*V3);memset(t.T[i],0,sizeof(q)*V3);for(int x=0;x<3*V3;x++)F t.S[i][x].a[0][w]=1;for(int x=0;x<V3;x++)F t.T[i][x].a[0][w]=1;}return t;}
#define UP(l,M) do{if(o)orl(&(l),&(M));else hb(&(l),&(M));}while(0)
static void sw(tor*t,int o){int n=t->n;for(int k=0;k<n;k++){int up=(k+1)%n,dn=(k+n-1)%n;for(int x=0;x<V3;x++){q M;memset(&M,0,sizeof M);tst(t->T[k],t->S[k],t->S[up],x,1,&M);UP(t->T[k][x],M);}
 for(int x=0;x<V3;x++)for(int i=0;i<3;i++){q M;memset(&M,0,sizeof M);int g=nb[6*x+i];sst(t->S[k],x,i,&M);st3(&M,&t->T[k][g],0,&t->S[up][3*x+i],1,&t->T[k][x],1,1);st3(&M,&t->T[dn][g],1,&t->S[dn][3*x+i],1,&t->T[dn][x],0,1);UP(t->S[k][3*x+i],M);}}}
static int h;static q*S[2][64],*T[2][64];
static void slsw(float l,int o){for(int k=0;k<h;k++){for(int r=0;r<2;r++)for(int x=0;x<V3;x++){q M;memset(&M,0,sizeof M);if(k==0){tst(T[r][0],S[r][0],S[r][1],x,1-l,&M);tst(T[r][0],S[r][0],S[1-r][1],x,l,&M);}else tst(T[r][k],S[r][k],S[r][k+1],x,1,&M);UP(T[r][k][x],M);}
 int t=k+1;if(t<h)for(int r=0;r<2;r++)for(int x=0;x<V3;x++)for(int i=0;i<3;i++){q M;memset(&M,0,sizeof M);int g=nb[6*x+i];sst(S[r][t],x,i,&M);st3(&M,&T[r][t][g],0,&S[r][t+1][3*x+i],1,&T[r][t][x],1,1);
  for(int p=0;p<2;p++){float c=t==1?(p==r?1-l:l):(p==r);if(c>0)st3(&M,&T[p][t-1][g],1,&S[p][t-1][3*x+i],1,&T[p][t-1][x],0,c);}UP(S[r][t][3*x+i],M);}}}
static void dS(float l,double*out){float s[W]={0};for(int r=0;r<2;r++)for(int x=0;x<V3;x++){q A,B;memset(&A,0,sizeof A);memset(&B,0,sizeof B);tst(T[r][0],S[r][0],S[r][1],x,1,&A);tst(T[r][0],S[r][0],S[1-r][1],x,1,&B);
 F{float n=1e-20f,d=0;for(int k=0;k<4;k++){float m=(1-l)*A.a[k][w]+l*B.a[k][w];n+=m*m;d+=m*(A.a[k][w]-B.a[k][w]);}n=sqrtf(n);float y=be*n*100;y=y>8000?8000:y;int i=(int)y;s[w]+=(tab[i]+(y-i)*(tab[i+1]-tab[i]))*d/n;}}for(int w=0;w<W;w++)out[w]+=be*s[w]/2;}
static const double gx[4]={.1834346424956498,.5255324099163290,.7966664774136267,.9602898564975363},gw[4]={.3626837833783620,.3137066458778873,.2223810344533745,.1012285362903763};
static void slab(int inner,double*D){memset(D,0,8*W);for(int g=0;g<8;g++){float l=g<4?.5-.5*gx[3-g]:.5+.5*gx[g-4];double c=.5*(g<4?gw[3-g]:gw[g-4]),a[W]={0};int n=inner/8,th=10+n/20;for(int k=0;k<th;k++){slsw(l,0);slsw(l,1);}for(int k=0;k<n;k++){slsw(l,0);slsw(l,1);dS(l,a);}for(int w=0;w<W;w++)D[w]+=c*a[w]/n;}}
int main(int c,char**v){L=atoi(v[1]);geo();mk();be=atof(v[2]);int out=atoi(v[3]),inn=atoi(v[4]);seed(atoi(v[5]));double lim=atof(v[6]);time_t t0=time(0);h=L/2;tor R[2]={mkt(L),mkt(L)};for(int r=0;r<2;r++)for(int k=0;k<300;k++){sw(&R[r],0);sw(&R[r],1);}
 for(int r=0;r<2;r++)for(int k=0;k<=h;k++){S[r][k]=al(sizeof(q)*3*V3);T[r][k]=al(sizeof(q)*V3);}
 for(int o=0;o<out&&time(0)-t0<lim;o++){for(int r=0;r<2;r++)for(int k=0;k<15;k++){sw(&R[r],0);sw(&R[r],1);}double D[2][W];
  for(int z=0;z<2;z++){for(int r=0;r<2;r++){for(int k=0;k<=h;k++)memcpy(S[r][k],R[r].S[(z*h+k)%L],sizeof(q)*3*V3);for(int k=0;k<h;k++)memcpy(T[r][k],R[r].T[z*h+k],sizeof(q)*V3);}slab(inn,D[z]);}
  for(int w=0;w<W;w++)printf("%.5f %.5f\n",D[0][w],D[1][w]);fflush(stdout);}}
