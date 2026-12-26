// Certificate for the Gaussian fibre lemma.  For every P in [0,pi]^4 one of the following holds (C and g carry a common factor 9, n_k=|e^{ip_k}-1|^2, p_k=(P+2 pi k)/3):
//  (A) (1/c-1) C_0C_0^* - W' >= 0,                 W' = sum_{k!=0} (C_kC_k^*/n_k - g g^*/n_k^2)
//  (B) n_0>=n_min and |g|^2 S (1/c-max(1,1/n_0)) I - W >= 0,   W = sum_k (...), S = sum_k 1/n_k.
// Interval arithmetic, mean-value form, adaptive subdivision.  usage: cert2 c part nparts
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <complex>
#include <vector>
#include <algorithm>
using namespace std;
const double U=2.3e-16, T0=1e-300;
struct I{double m,r;};                         // midpoint-radius; every operation adds a rounding allowance
static inline I mk(double m,double r=0){return {m,r};}
static inline I operator+(I a,I b){double m=a.m+b.m;return {m,(a.r+b.r+U*fabs(m))*(1+4*U)+T0};}
static inline I operator-(I a,I b){double m=a.m-b.m;return {m,(a.r+b.r+U*fabs(m))*(1+4*U)+T0};}
static inline I operator*(I a,I b){double m=a.m*b.m;return {m,(fabs(a.m)*b.r+fabs(b.m)*a.r+a.r*b.r+U*fabs(m))*(1+8*U)+T0};}
static inline I inv(I a){ // a>0
  double lo=a.m-a.r*(1+U); if(!(lo>1e-6)) return {0,1e300}; double m=1/a.m; return {m,(a.r/(lo*a.m)*(1+8*U)+4*U*fabs(m))*(1+8*U)};}
static inline I icos(I a){double c=cos(a.m),s=sin(a.m);double r=min(fabs(s)*a.r+a.r*a.r/2,2.0);return {c,r*(1+8*U)+8*U};}
static inline I isin(I a){double c=cos(a.m),s=sin(a.m);double r=min(fabs(c)*a.r+a.r*a.r/2,2.0);return {s,r*(1+8*U)+8*U};}
struct D{I v;I g[4];};                         // value and gradient
static inline D dc(double x){D d;d.v=mk(x,U*fabs(x));for(int i=0;i<4;i++)d.g[i]=mk(0);return d;}
static inline D operator+(const D&a,const D&b){D d;d.v=a.v+b.v;for(int i=0;i<4;i++)d.g[i]=a.g[i]+b.g[i];return d;}
static inline D operator-(const D&a,const D&b){D d;d.v=a.v-b.v;for(int i=0;i<4;i++)d.g[i]=a.g[i]-b.g[i];return d;}
static inline D operator*(const D&a,const D&b){D d;d.v=a.v*b.v;for(int i=0;i<4;i++)d.g[i]=a.v*b.g[i]+a.g[i]*b.v;return d;}
static inline D dinv(const D&a){D d;d.v=inv(a.v);I q=d.v*d.v;for(int i=0;i<4;i++){I t=q*a.g[i];d.g[i]=mk(-t.m,t.r);}return d;}

// Real closed form (links and bonds at their midpoints), entries times 9:
//  C_mm=(1+2cos p_m)(1+2 sum_o cos p_n+4 sum_{n<r in o} cos p_n cos p_r)/19,  C_mn=4 sin(p_n/2) sin(3p_m/2)[1+sum_{r!=m,n}(r>n?2:2cos p_r)]/19,  g_m=2 sin(P_m/2)
struct Q4{D C0[4][4],W[4][4],g[4];D n0,Sp;};
static D trig(int a,double m,double rr,double f,bool sine){ // sin or cos of f*x, x=m+-rr, dx/dP_a=1/3 ; f in {.5,1,1.5} exact
  D d=dc(0); I ph=mk(m*f,rr*f*(1+4*U)+4*U*fabs(m*f)); I s=isin(ph),c=icos(ph); I k=mk(f/3,U); I t=k*s; d.v=sine?s:c; d.g[a]=sine?k*c:mk(-t.m,t.r); return d; }
void eval(const double*P,double h,Q4&q){
  const double pi=3.14159265358979323846; for(int i=0;i<4;i++)for(int j=0;j<4;j++)q.W[i][j]=dc(0); D S1=dc(0),S2=dc(0);
  D co[4][3],sh[4][3],s3[4][3],l3[4][3],n1[4][3];
  for(int a=0;a<4;a++)for(int k=0;k<3;k++){ double m=(P[a]+2*pi*(k-1))/3, rr=h/3*(1+4*U)+2e-15;
     co[a][k]=trig(a,m,rr,1,false); sh[a][k]=trig(a,m,rr,.5,true); s3[a][k]=trig(a,m,rr,1.5,true); l3[a][k]=dc(1)+dc(2)*co[a][k]; n1[a][k]=dc(4)*sh[a][k]*sh[a][k]; 
     if(k==1) q.g[a]=dc(2)*s3[a][1]; }
  D f=dinv(dc(19)), f4=dc(4)*f;
  for(int t=0;t<81;t++){ int k[4]={t%3,t/3%3,t/9%3,t/27}; D C[4][4];
    for(int m=0;m<4;m++){ int o[3],z=0; for(int n=0;n<4;n++)if(n!=m)o[z++]=n; D c0=co[o[0]][k[o[0]]],c1=co[o[1]][k[o[1]]],c2=co[o[2]][k[o[2]]];
      C[m][m]=l3[m][k[m]]*(dc(1)+dc(2)*(c0+c1+c2)+dc(4)*(c0*(c1+c2)+c1*c2))*f;
      for(int i=0;i<3;i++){ int n=o[i]; D b=dc(1); for(int j=0;j<3;j++)if(j!=i){int r=o[j]; b=b+(r>n?dc(2):dc(2)*co[r][k[r]]);} C[m][n]=f4*sh[n][k[n]]*s3[m][k[m]]*b; } }
    D n=n1[0][k[0]]+n1[1][k[1]]+n1[2][k[2]]+n1[3][k[3]];
    if(t==40){ for(int i=0;i<4;i++)for(int j=0;j<4;j++)q.C0[i][j]=C[i][j]; q.n0=n; continue; }
    D ni=dinv(n); S1=S1+ni; D n2=ni*ni; S2=S2+n2;
        for(int i=0;i<4;i++)for(int j=i;j<4;j++){ D x=dc(0); for(int l=0;l<4;l++)x=x+C[i][l]*C[j][l]; D y=x*ni-dc(4)*s3[i][k[i]]*s3[j][k[j]]*n2; q.W[i][j]=((k[i]+k[j])&1)?q.W[i][j]-y:q.W[i][j]+y; }   /* sign (-1)^{k_i+k_j}: bond phase e^{-3ip/2}=e^{-iP/2}(-1)^k */ }
  q.Sp=S1; }
void matA(const Q4&q,double c,D M[4][4]){ D f=dinv(dc(c))-dc(1); for(int i=0;i<4;i++)for(int j=i;j<4;j++){D t=dc(0);for(int l=0;l<4;l++)t=t+q.C0[i][l]*q.C0[j][l];M[i][j]=t*f-q.W[i][j];} }
void matB(const Q4&q,double c,bool big,D M[4][4]){ D ni=dinv(q.n0),S=q.Sp+ni; D G=dc(0); for(int i=0;i<4;i++)G=G+q.g[i]*q.g[i];
  D f=G*S*(dinv(dc(c))-(big?dc(1):ni)); for(int i=0;i<4;i++)for(int j=i;j<4;j++){D t=dc(0);for(int l=0;l<4;l++)t=t+q.C0[i][l]*q.C0[j][l]; t=t*ni-q.g[i]*q.g[j]*ni*ni; M[i][j]=dc(0)-q.W[i][j]-t; if(i==j)M[i][j]=M[i][j]+f;} }
bool pos(D L0[4][4],D L1[4][4],double h){ double F=0; double M[4][4];
  for(int i=0;i<4;i++)for(int j=i;j<4;j++){ double rx=L0[i][j].v.r; for(int a=0;a<4;a++)rx+=h*(fabs(L1[i][j].g[a].m)+L1[i][j].g[a].r); F+=(i==j?1:2)*rx*rx; M[i][j]=M[j][i]=L0[i][j].v.m;}
  double rho=sqrt(F)*(1+1e-12)+1e-9; if(!(rho<1e6))return false; for(int i=0;i<4;i++)M[i][i]-=rho;
  for(int k=0;k<4;k++){ double p=M[k][k]; if(!(p>1e-9))return false; for(int i=k+1;i<4;i++)for(int j=k+1;j<4;j++)M[i][j]-=M[i][k]*M[k][j]/p; } return true; }
long nA=0,nB=0;
bool test(const double*P,double h,double c){ static thread_local Q4 a,b; D L0[4][4],L1[4][4]; eval(P,0,a); eval(P,h,b);
  matA(a,c,L0);matA(b,c,L1); if(pos(L0,L1,h)){nA++;return true;}
  double lo=b.n0.v.m-b.n0.v.r; if(lo>c*1.0001){ matB(a,c,true,L0);matB(b,c,true,L1); bool o=pos(L0,L1,h); if(o&&lo>=1){nB++;return true;} if(o){ matB(a,c,false,L0);matB(b,c,false,L1); if(pos(L0,L1,h)){nB++;return true;} } }
  return false; }
long nb=0; int maxd=0; double cc;
void rec(double*P,double h,int dep){ nb++; if(dep>maxd)maxd=dep; if(dep>12){printf("FAIL at %.6f %.6f %.6f %.6f\n",P[0],P[1],P[2],P[3]);exit(1);}
  if(test(P,h,cc))return; for(int m=0;m<16;m++){double Q[4];for(int a=0;a<4;a++)Q[a]=P[a]+((m>>a&1)?h/2:-h/2);rec(Q,h/2*(1+1e-15)+1e-16,dep+1);} }
#ifdef DUMP
int main(){double P[4];while(scanf("%lf%lf%lf%lf",P,P+1,P+2,P+3)==4){static Q4 q;eval(P,0,q);D A[4][4],B[4][4];matA(q,.5,A);matB(q,.5,false,B);for(int i=0;i<4;i++)for(int j=i;j<4;j++)printf("%.15g ",A[i][j].v.m);for(int i=0;i<4;i++)for(int j=i;j<4;j++)printf("%.15g ",B[i][j].v.m);puts("");}}
#elif !defined(PROBE)
int main(int ac,char**av){ cc=atof(av[1]); int part=atoi(av[2]),np=atoi(av[3]);  
  const int B=8; double H=3.14159265358979323846/(2*B),HH=H*(1+1e-13); int id=0;
  for(int i=0;i<B*B*B*B;i++){ if(id++%np!=part)continue; double P[4];int t=i;for(int a=0;a<4;a++){P[a]=(2*(t%B)+1)*H;t/=B;} rec(P,HH,0); if((id/np)%256==0){fprintf(stderr,"part %d box %d/4096 tests %ld\n",part,i,nb);} }
  printf("c=%g part %d/%d: PROVED on all boxes; tests %ld, leaves by (A) %ld, by (B) %ld, max depth %d\n",cc,part,np,nb,nA,nB,maxd); }
#else
#include <ctime>
int main(){double Ps[7][4]={{0,0,0,0},{.4,.4,.4,.4},{1.5,1.5,1.5,1.5},{3,3,3,3},{0,0,0,3.1},{.8,2,1.2,2.6},{1.96,1.18,.79,0}};
for(double c:{.25,.4,.5})for(auto&P:Ps){double h=.8;clock_t t0=clock();int n=0;while(h>1e-4&&!test(P,h,c)){h*=.8;n++;}printf("c %.2f P %.1f %.1f %.1f %.1f  h_ok %.4f  ms/test %.2f\n",c,P[0],P[1],P[2],P[3],h,1e3*(clock()-t0)/CLOCKS_PER_SEC/(n+1));}}
#endif
