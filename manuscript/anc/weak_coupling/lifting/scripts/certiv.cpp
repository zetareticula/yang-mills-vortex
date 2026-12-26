// Independent checker, interval arithmetic throughout.  Certifies lambda_min(P_n(p)) >= t for all |p|_inf <= 13/4.
// An interval [a,b] is stored as (-a,b); the rounding mode is upward for the whole run, so every sum and product is an outer enclosure.
// Inputs: outward-rounded enclosures of the exact rational kernel (Piv*.txt), of cos and sin at the grid points (trig_iv.txt), and an upper bound of Lambda.
// Uses the hermitian symmetry C_{-y}=C_y^T (checked in exact arithmetic by exact_coeffs.py), no other symmetry.  Box centres and half-widths are dyadic, hence exact.
#include <cstdio>
#include <cstdlib>
#include <cfenv>
#include <cmath>
#include <vector>
#pragma STDC FENV_ACCESS ON
struct I{double n,h;};                                   // [-n,h]
static inline double mx(double a,double b){return a>b?a:b;}
static inline I add(I a,I b){return{a.n+b.n,a.h+b.h};}
static inline I neg(I a){return{a.h,a.n};}
static inline I sub(I a,I b){return add(a,neg(b));}
static inline I mul(I a,I b){double al=-a.n,bl=-b.n;     // hi = max of products rounded up ; -lo = max of (-products) rounded up
  return{mx(mx(a.n*bl,a.n*b.h),mx((-a.h)*bl,(-a.h)*b.h)),mx(mx(al*bl,al*b.h),mx(a.h*bl,a.h*b.h))};}
static inline I scal(double s,I a){return s>=0?I{s*a.n,s*a.h}:I{(-s)*a.h,(-s)*a.n};}
static inline I divp(I a,I d){double dl=-d.n;            // d>0
  return{mx(a.n/dl,a.n/d.h),mx(a.h/dl,a.h/d.h)};}
struct T{int y[4];std::vector<int> si,ti;std::vector<I> s,t;};
static std::vector<T> H;static I C0[4][4];static double Lam,tt;static int K;static std::vector<I> ct,st;static long boxes=0;static int deep=0;static bool fail=false;
static bool pd(const I R[4][4],const I J[4][4],double shift){ // interval LDL^*: success proves every matrix in the enclosure minus shift is positive definite
  I d[4],a[4][4],b[4][4];for(int i=0;i<4;i++)for(int j=0;j<=i;j++){I x=R[i][j],y=J[i][j];if(i==j){x=add(x,I{shift,-shift});y={0,0};}
    for(int k=0;k<j;k++){ // subtract l_ik d_k conj(l_jk), with a,b = l*d stored, so (a_ik conj(a_jk))/d_k
      I re=add(mul(a[i][k],a[j][k]),mul(b[i][k],b[j][k])),im=sub(mul(b[i][k],a[j][k]),mul(a[i][k],b[j][k]));x=sub(x,divp(re,d[k]));if(i!=j)y=sub(y,divp(im,d[k]));}
    if(i==j){if(!(-x.n>0))return false;d[i]=x;}else{a[i][j]=x;b[i][j]=y;}}return true;}
static void rec(const int*c,int k){if(fail)return;boxes++;if(k>deep)deep=k;double h=std::ldexp(3.25,-k);int N=1<<K;I pr[4][5],pi[4][5];const I one={-1,1},zero={0,0};
  for(int l=0;l<4;l++){I x=ct[c[l]+N],y=st[c[l]+N];pr[l][2]=one;pi[l][2]=zero;pr[l][3]=x;pi[l][3]=y;pr[l][4]=sub(mul(x,x),mul(y,y));pi[l][4]=scal(2,mul(x,y));for(int m=1;m<=2;m++){pr[l][2-m]=pr[l][2+m];pi[l][2-m]=neg(pi[l][2+m]);}}
  I P[4][4],Q[4][4],DR[4][4][4],DI[4][4][4];for(int i=0;i<4;i++)for(int j=0;j<4;j++){P[i][j]=C0[i][j];Q[i][j]=zero;for(int l=0;l<4;l++)DR[l][i][j]=DI[l][i][j]=zero;}
  for(const T&q:H){I r=one,s=zero;for(int l=0;l<4;l++)if(q.y[l]){I x=pr[l][q.y[l]+2],y=pi[l][q.y[l]+2],u=sub(mul(r,x),mul(s,y));s=add(mul(r,y),mul(s,x));r=u;}
    for(size_t e=0;e<q.si.size();e++){int i=q.si[e]/4,j=q.si[e]%4;I A=mul(q.s[e],r),B=mul(q.s[e],s);P[i][j]=add(P[i][j],A);for(int l=0;l<4;l++)if(q.y[l])DR[l][i][j]=add(DR[l][i][j],scal(-q.y[l],B));}
    for(size_t e=0;e<q.ti.size();e++){int i=q.ti[e]/4,j=q.ti[e]%4;I A=mul(q.t[e],s),B=mul(q.t[e],r);Q[i][j]=add(Q[i][j],A);for(int l=0;l<4;l++)if(q.y[l])DI[l][i][j]=add(DI[l][i][j],scal(q.y[l],B));}}
  double sh=tt+0.5*Lam*h*h;                              // rounded up; 0.5 and h*h exact or up
  bool ok=true;for(int v=0;v<16&&ok;v++){I A[4][4],B[4][4];for(int i=0;i<4;i++)for(int j=0;j<=i;j++){A[i][j]=P[i][j];B[i][j]=Q[i][j];for(int l=0;l<4;l++){double g=(v>>l&1)?h:-h;A[i][j]=add(A[i][j],scal(g,DR[l][i][j]));B[i][j]=add(B[i][j],scal(g,DI[l][i][j]));}}ok=pd(A,B,sh);}
  if(ok)return;if(k+1>K){fail=true;return;}int s=1<<(K-k-1);for(int v=0;v<16;v++){int q[4];for(int l=0;l<4;l++)q[l]=c[l]+((v>>l&1)?s:-s);rec(q,k+1);}}
static double rd(FILE*f){char b[64];if(fscanf(f,"%63s",b)!=1)exit(3);return strtod(b,nullptr);}   // hexadecimal floats: exact
int main(int n,char**a){FILE*f=fopen(a[1],"r"),*g=fopen("trig_iv.txt","r");int ny;if(!f||!g||fscanf(f,"%d",&ny)!=1)return 2;Lam=rd(f);tt=std::nextafter(strtod(a[2],nullptr),1.0);
  std::vector<int> Y;std::vector<I> C;for(int i=0;i<ny;i++){for(int l=0;l<4;l++){int y;if(fscanf(f,"%d",&y)!=1||abs(y)>2)return 2;Y.push_back(y);}for(int e=0;e<16;e++){double lo=rd(f),hi=rd(f);C.push_back({-lo,hi});}}
  if(fscanf(g,"%d",&K)!=1)return 2;for(int j=0;j<=2<<K;j++){double p=rd(g),q=rd(g),r=rd(g),s=rd(g);ct.push_back({-p,q});st.push_back({-r,s});}
  fesetround(FE_UPWARD);volatile double e1=1.0,e2=std::ldexp(1.0,-60);if(!(e1+e2>1.0)){puts("rounding mode not active");return 4;}
  for(int i=0;i<ny;i++){int*y=&Y[4*i];int sg=0;for(int l=0;l<4&&!sg;l++)sg=y[l];if(!sg){for(int e=0;e<16;e++)C0[e/4][e%4]=C[16*i+e];continue;}if(sg<0)continue;
    T q;for(int l=0;l<4;l++)q.y[l]=y[l];for(int r=0;r<4;r++)for(int s=0;s<=r;s++){I u=C[16*i+4*r+s],v=C[16*i+4*s+r];I p=add(u,v),m=sub(u,v);if(p.n||p.h){q.si.push_back(4*r+s);q.s.push_back(p);}if(r!=s&&(m.n||m.h)){q.ti.push_back(4*r+s);q.t.push_back(m);}}H.push_back(q);}
  int c[4]={0,0,0,0};rec(c,0);printf("%s: %s lambda_min >= %s on |p|_inf<=13/4 [interval arithmetic]; boxes %ld, finest half-width 13/4*2^-%d\n",a[1],fail?"FAILED":"CERTIFIED",a[2],boxes,deep);return fail;}
