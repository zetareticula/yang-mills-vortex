// SU(2) slab: L^3 x n layers, spatial links on slices 0 and n frozen. Two replicas for the same slice fields.
// usage: slab L n beta mode seed therm meas nslices ; mode 0: slices = 1 ; mode 1: slices at distance n taken from a periodic L^3 x T run
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
typedef struct{float a[4];}Q; static unsigned long long s[2];
static inline double rn(){unsigned long long x=s[0],y=s[1];s[0]=y;x^=x<<23;s[1]=x^y^(x>>17)^(y>>26);return ((s[1]+y)>>11)*(1.0/9007199254740992.0)+1e-17;}
static inline Q mul(Q x,Q y){Q r;float*a=x.a,*b=y.a;r.a[0]=a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];
r.a[1]=a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2];r.a[2]=a[0]*b[2]-a[1]*b[3]+a[2]*b[0]+a[3]*b[1];r.a[3]=a[0]*b[3]+a[1]*b[2]-a[2]*b[1]+a[3]*b[0];return r;}
static inline Q dg(Q x){x.a[1]=-x.a[1];x.a[2]=-x.a[2];x.a[3]=-x.a[3];return x;}
static int L;static double beta;
typedef struct{int T,per;Q*u;}F; // u[(t*V+site)*4+mu], mu=0 time
static int V;static int*up,*dn;
static Q one={{1,0,0,0}};
#define U(f,t,x,m) (f)->u[(((t)*V+(x))<<2)+(m)]
static inline int tp(F*f,int t){return f->per?(t+1)%f->T:t+1;} static inline int tm_(F*f,int t){return f->per?(t+f->T-1)%f->T:t-1;}
static Q staple(F*f,int t,int x,int m){Q r={{0,0,0,0}};
 for(int k=0;k<4;k++){if(k==m)continue;
  int t1=t,x1=x,t2=t,x2=x,t3=t,x3=x,t4,x4;
  if(m==0)t1=tp(f,t);else x1=up[3*x+m-1];
  if(k==0)t2=tp(f,t);else x2=up[3*x+k-1];
  if(k==0)t3=tm_(f,t);else x3=dn[3*x+k-1];
  t4=t3;x4=x3;if(m==0)t4=tp(f,t3);else x4=up[3*x3+m-1];
  Q p=mul(mul(U(f,t1,x1,k),dg(U(f,t2,x2,m))),dg(U(f,t,x,k)));
  Q q=mul(mul(dg(U(f,t4,x4,k)),dg(U(f,t3,x3,m))),U(f,t3,x3,k));
  for(int i=0;i<4;i++)r.a[i]+=p.a[i]+q.a[i];}
 return r;}
static void upd(F*f,int t,int x,int m,int hb){Q st=staple(f,t,x,m);double k=sqrt(st.a[0]*st.a[0]+st.a[1]*st.a[1]+st.a[2]*st.a[2]+st.a[3]*st.a[3]);
 if(k<1e-8)return;Q v=dg(st);for(int i=0;i<4;i++)v.a[i]/=k; // maximizer
 Q*u=&U(f,t,x,m);
 if(!hb){Q w=mul(mul(v,dg(*u)),v);*u=w;return;}
 double bk=beta*k,d,a0;do{double c=cos(2*M_PI*rn());d=-(log(rn())+c*c*log(rn()))/(bk);double r=rn();if(r*r<=1-0.5*d&&d<=2)break;}while(1);
 a0=1-d;double sn=sqrt(fmax(0,1-a0*a0)),z=2*rn()-1,ph=2*M_PI*rn(),q=sqrt(1-z*z);Q g={{a0,sn*q*cos(ph),sn*q*sin(ph),sn*z}};
 Q w=mul(g,v);double nn=0;for(int i=0;i<4;i++)nn+=w.a[i]*w.a[i];nn=1/sqrt(nn);for(int i=0;i<4;i++)w.a[i]*=nn;*u=w;}
static void sweep(F*f,int hb){int T=f->T;for(int t=0;t<T;t++)for(int m=0;m<4;m++){if(!f->per&&m>0&&t==0)continue;for(int x=0;x<V;x++)upd(f,t,x,m,hb);}}
int main(int c,char**v){L=atoi(v[1]);int n=atoi(v[2]);beta=atof(v[3]);int mode=atoi(v[4]);s[0]=atoi(v[5])*7919ULL+12345;s[1]=88172645463325252ULL;for(int i=0;i<50;i++)rn();
 int th=atoi(v[6]),me=atoi(v[7]),ns=atoi(v[8]);V=L*L*L;up=malloc(12*V);dn=malloc(12*V);
 for(int x=0;x<V;x++){int c3[3]={x%L,(x/L)%L,x/L/L},st[3]={1,L,L*L};for(int i=0;i<3;i++){up[3*x+i]=x+st[i]*(((c3[i]+1)%L)-c3[i]);dn[3*x+i]=x+st[i]*(((c3[i]+L-1)%L)-c3[i]);}}
 F big;int TT=L>n+2?L:n+2;if(mode){big.T=TT;big.per=1;big.u=malloc(sizeof(Q)*4*V*TT);for(int i=0;i<4*V*TT;i++)big.u[i]=one;for(int i=0;i<200;i++)sweep(&big,i%4==0);}
 F r[2];for(int k=0;k<2;k++){r[k].T=n;r[k].per=0;r[k].u=malloc(sizeof(Q)*4*V*(n+1));}
 double tM=0,tQ=0,tC=0,tq=0;double sQ=0,sM=0;Q*P[2];P[0]=malloc(sizeof(Q)*V);P[1]=malloc(sizeof(Q)*V);
 for(int is=0;is<ns;is++){ if(mode)for(int i=0;i<40;i++)sweep(&big,i%4==0);
  for(int k=0;k<2;k++)for(int t=0;t<=n;t++)for(int x=0;x<V;x++)for(int m=0;m<4;m++)U(&r[k],t,x,m)=mode?U(&big,t,x,m):one;
  if(0);// start: replica 1 randomized by global centre flips of each layer, and hot vertical links
  for(int t=0;t<n;t++)for(int x=0;x<V;x++){Q g;double nn=0;for(int i=0;i<4;i++){g.a[i]=rn()+rn()+rn()-1.5;nn+=g.a[i]*g.a[i];}for(int i=0;i<4;i++)g.a[i]/=sqrt(nn);U(&r[1],t,x,0)=g;}
  double M=0,Qs=0,C=0;for(int i=0;i<th;i++)for(int k=0;k<2;k++)sweep(&r[k],i%4==0);
  for(int i=0;i<me;i++){for(int j=0;j<4;j++)for(int k=0;k<2;k++)sweep(&r[k],j==0);
   double m4[2][4]={{0}},q=0,cc=0;for(int k=0;k<2;k++)for(int x=0;x<V;x++){Q g=one;for(int t=0;t<n;t++)g=mul(g,U(&r[k],t,x,0));P[k][x]=g;for(int a=0;a<4;a++)m4[k][a]+=g.a[a];}
   static double*qq=0;if(!qq)qq=malloc(8*V);for(int x=0;x<V;x++){qq[x]=0;for(int a=0;a<4;a++)qq[x]+=P[0][x].a[a]*P[1][x].a[a];q+=qq[x];}
   for(int x=0;x<V;x++){int y=x;for(int j=0;j<L/2;j++)y=up[3*y];for(int k=0;k<2;k++)for(int a=0;a<4;a++)cc+=.5*P[k][x].a[a]*P[k][y].a[a];}
   for(int k=0;k<2;k++)for(int a=0;a<4;a++)M+=.5*m4[k][a]*m4[k][a]/V/V; Qs+=q*q/V/V;C+=cc/V;}
  M/=me;Qs/=me;C/=me;tM+=M;sM+=M*M;tQ+=Qs;sQ+=Qs*Qs;tC+=C;}
 printf("L=%d n=%d beta=%.2f mode=%d  M2=%.5f(%.5f) C(L/2)=%.5f  Q2=%.6f(%.6f)  1/V=%.6f\n",L,n,beta,mode,tM/ns,sqrt(fabs(sM/ns-tM*tM/ns/ns)/ns),tC/ns,tQ/ns,sqrt(fabs(sQ/ns-tQ*tQ/ns/ns)/ns),1.0/V);return 0;}
