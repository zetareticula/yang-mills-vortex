// SU(2) on Lp x Lp x M x M (periodic; optional twist in the (3,4) plane). Plane loops: W and the centre-averaged estimator W*prod tanh(beta sum_y s_P,y).
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
static unsigned long long s[2];static double U(){unsigned long long x=s[0],y=s[1];s[0]=y;x^=x<<23;s[1]=x^y^(x>>17)^(y>>26);return ((s[1]+y)>>11)*1.1102230246251565e-16;}
typedef struct{double a[4];}q;static q mul(q x,q y){q r;double*a=x.a,*b=y.a;r.a[0]=a[0]*b[0]-a[1]*b[1]-a[2]*b[2]-a[3]*b[3];r.a[1]=a[0]*b[1]+a[1]*b[0]+a[2]*b[3]-a[3]*b[2];r.a[2]=a[0]*b[2]+a[2]*b[0]+a[3]*b[1]-a[1]*b[3];r.a[3]=a[0]*b[3]+a[3]*b[0]+a[1]*b[2]-a[2]*b[1];return r;}
static q cj(q x){x.a[1]*=-1;x.a[2]*=-1;x.a[3]*=-1;return x;}
int L[4],V,tw,ab;q*u;int *n;static int crd(int i,int m){for(int k=0;k<m;k++)i/=L[k];return i%L[m];}
static double sg(int i,int m,int v){return (tw&&((m==2&&v==3)||(m==3&&v==2))&&crd(i,2)==0&&crd(i,3)==0)?-1:1;}
static q st(int i,int m){q r={{0,0,0,0}};int im=n[8*i+m];for(int v=0;v<4;v++)if(v!=m){int iv=n[8*i+v],d=n[8*i+4+v],dm=n[8*d+m];q x=mul(mul(u[4*im+v],cj(u[4*iv+m])),cj(u[4*i+v])),y=mul(mul(cj(u[4*dm+v]),cj(u[4*d+m])),u[4*d+v]);double g=sg(i,m,v),h=sg(d,m,v);for(int k=0;k<4;k++)r.a[k]+=g*x.a[k]+h*y.a[k];}return r;}
static void hb(int i,int m,double b){q S=st(i,m);if(ab){for(int h=0;h<4;h++){double a=(U()-.5)*2.4;q X={{cos(a),0,0,sin(a)}},w=mul(X,u[4*i+m]),o=u[4*i+m];double d=(w.a[0]-o.a[0])*S.a[0]-(w.a[3]-o.a[3])*S.a[3];if(U()<exp(b*d))u[4*i+m]=w;}return;}double k=sqrt(S.a[0]*S.a[0]+S.a[1]*S.a[1]+S.a[2]*S.a[2]+S.a[3]*S.a[3]),al=b*k,x0;q w=S;for(int j=0;j<4;j++)w.a[j]/=k;
 do{x0=1+log(U()+1e-300)*0;double r1=U(),r2=U(),r3=U(),c=cos(2*M_PI*r2);double d=-(log(r1+1e-300)+c*c*log(r3+1e-300))/(al);x0=1-d;double r=U();if(r*r<=1-d/2&&d<=2)break;}while(1);
 double t=sqrt(fmax(0,1-x0*x0)),z=2*U()-1,f=2*M_PI*U(),h=sqrt(1-z*z);q X={{x0,t*h*cos(f),t*h*sin(f),t*z}};u[4*i+m]=mul(X,cj(w));}
int main(int c,char**v){L[0]=L[1]=atoi(v[1]);L[2]=L[3]=atoi(v[2]);double b=atof(v[3]);tw=atoi(v[4]);int th=atoi(v[5]),nm=atoi(v[6]);s[0]=atoi(v[7])*7919+1;ab=c>8?atoi(v[8]):0;s[1]=88172645463325252ULL;V=L[0]*L[1]*L[2]*L[3];u=malloc(sizeof(q)*4*V);n=malloc(32*V);int p[4]={1,L[0],L[0]*L[1],L[0]*L[1]*L[2]};
 for(int i=0;i<V;i++)for(int m=0;m<4;m++){int x=crd(i,m);n[8*i+m]=i+((x+1)%L[m]-x)*p[m];n[8*i+4+m]=i+((x+L[m]-1)%L[m]-x)*p[m];u[4*i+m]=(q){{1,0,0,0}};}
 int R=6,B=20,A=L[0]*L[1],T=L[2]*L[3];double (*w)[2][7]=calloc(B,sizeof*w);double*t=malloc(8*A);double av=0;
 for(int k=0;k<th+nm;k++){for(int i=0;i<V;i++)for(int m=0;m<4;m++)hb(i,m,b);for(int m=0;m<4;m++)for(int i=0;i<V;i++){q S=st(i,m);double k2=0;for(int j=0;j<4;j++)k2+=S.a[j]*S.a[j];q W=cj(S),x=mul(mul(W,cj(u[4*i+m])),W);for(int j=0;j<4;j++)x.a[j]/=k2;u[4*i+m]=x;}
  if(k<th)continue;int bn=(k-th)*B/nm;
  for(int a=0;a<A;a++){double x=0;for(int y=0;y<T;y++){int i=a+A*y;q P=mul(mul(u[4*i],u[4*n[8*i]+1]),mul(cj(u[4*n[8*i+1]]),cj(u[4*i+1])));x+=P.a[0];}t[a]=tanh(b*x);av+=t[a]/A/nm;}
  for(int i=0;i<V;i++)for(int r=1;r<=R;r++){q g={{1,0,0,0}};int y=i;for(int j=0;j<r;j++){g=mul(g,u[4*y]);y=n[8*y];}for(int j=0;j<r;j++){g=mul(g,u[4*y+1]);y=n[8*y+1];}for(int j=0;j<r;j++){y=n[8*y+4];g=mul(g,cj(u[4*y]));}for(int j=0;j<r;j++){y=n[8*y+5];g=mul(g,cj(u[4*y+1]));}
   double pr=1;int x0=crd(i,0),y0=crd(i,1);for(int e=0;e<r;e++)for(int f=0;f<r;f++)pr*=t[(x0+e)%L[0]+L[0]*((y0+f)%L[1])];w[bn][0][r]+=g.a[0]/V/(nm/B);w[bn][1][r]+=g.a[0]*pr/V/(nm/B);}}
 printf(ab?"U1 ":"SU2 ");printf("Lp %d M %d beta %.2f twist %d  mean c_P %.4f  bound 1-e^{-2 beta M^2}=%.6f\n",L[0],L[2],b,tw,av,1-exp(-2*b*T));for(int r=1;r<=R;r++){printf("  R=%d",r);for(int z=0;z<2;z++){double a=0,d=0;for(int j=0;j<B;j++)a+=w[j][z][r]/B;for(int j=0;j<B;j++)d+=pow(w[j][z][r]-a,2);printf("  %s %.5f(%.5f)",z?"centre-averaged":"W",a,sqrt(d/B/(B-1)));}printf("\n");}/*second difference of -log W(R,R), jackknife*/for(int r=2;r<=5;r++){double a[7]={0};for(int k=1;k<=R;k++)for(int j=0;j<B;j++)a[k]+=w[j][1][k];double J[64],m=0,e=0;int ok=1;for(int j=0;j<B;j++){double x[3];for(int z=0;z<3;z++){x[z]=r-1+z?(a[r-1+z]-w[j][1][r-1+z])/(B-1):1;if(x[z]<=0)ok=0;}J[j]=ok?-(log(x[2])+log(x[0])-2*log(x[1]))/2:0;m+=J[j]/B;}for(int j=0;j<B;j++)e+=(J[j]-m)*(J[j]-m);if(ok)printf("  sigma(%d) %.4f(%.4f)",r,m,sqrt(e*(B-1.)/B));}printf("\n");}
