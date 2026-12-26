/* Rigorous check of lambda_min(P(p)) >= t on [-pi,pi]^4 (contained in |p|_inf<=13/4), P(p)=sum_y C_y e^{ip.y}, |y|_inf<=2.
   Boxes have dyadic centres, so no error in the centres.  e^{i y_l c_l} comes from a table correct to 1/2 ulp (60-digit evaluation).
   ERROR BUDGET (u=2^-53): each phase is a product of at most 8 table entries: relative error <= 60u; coefficient rounding u; summation of at most 335 terms: 335u.
   So every entry of P has error <= 400u*sum|C| <= 400u*3.4 < 1.6e-13, every entry of dP_l at most twice that; h<=3.25 and four directions give < 5e-12 for the
   affine matrix, < 2e-11 in operator norm.  Cholesky: if the floating point factorization of A-s runs to completion, A-s >= -n(n+1)u*tr(A)/(1-..) > -1e-13 (Demmel; Rump 2006).
   All this is covered by the extra shift MARGIN=1e-9.  Remaining assumptions: IEEE-754 arithmetic, a correct compiler (no -ffast-math). */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#define MARGIN 1e-9
int ny,Y[400][4],K;double C[400][16],Lam,SA,t,*ct,*st;long boxes=0;int deepest=0,fail=0;
static int chol(double R[4][4],double I[4][4],double s){double a[4][4],b[4][4];for(int i=0;i<4;i++)for(int j=0;j<=i;j++){double x=0.5*(R[i][j]+R[j][i]),y=0.5*(I[i][j]-I[j][i]);if(i==j){x-=s;y=0;}
  for(int k=0;k<j;k++){x-=a[i][k]*a[j][k]+b[i][k]*b[j][k];y-=b[i][k]*a[j][k]-a[i][k]*b[j][k];}
  if(i==j){if(!(x>0))return 0;a[i][i]=sqrt(x);b[i][i]=0;}else{a[i][j]=x/a[j][j];b[i][j]=y/a[j][j];}}return 1;}
static void rec(const int*c,int k){ if(fail)return; /* centre c[l]*H/2^K, half-width H/2^k */ boxes++;if(k>deepest)deepest=k;
 double h=3.25/(1L<<k);int N=1<<K;double pr[4][5],pi[4][5];
 for(int l=0;l<4;l++){double x=ct[c[l]+N],y=st[c[l]+N];pr[l][2]=1;pi[l][2]=0;pr[l][3]=x;pi[l][3]=y;pr[l][4]=x*x-y*y;pi[l][4]=2*x*y;pr[l][1]=x;pi[l][1]=-y;pr[l][0]=pr[l][4];pi[l][0]=-pi[l][4];}
 double P[2][4][4]={{{0}}},D[4][2][4][4]={{{{0}}}};
 for(int a=0;a<ny;a++){double r=1,i=0;for(int l=0;l<4;l++){double x=pr[l][Y[a][l]+2],y=pi[l][Y[a][l]+2],q=r*x-i*y;i=r*y+i*x;r=q;}
  for(int e=0;e<16;e++){double zr=r*C[a][e],zi=i*C[a][e];P[0][e/4][e%4]+=zr;P[1][e/4][e%4]+=zi;for(int l=0;l<4;l++){double w=Y[a][l];if(w){D[l][0][e/4][e%4]-=w*zi;D[l][1][e/4][e%4]+=w*zr;}}}}
 if(!chol(P[0],P[1],t+MARGIN)){fail=1;printf("not certified at a centre\n");return;}
 int ok=1;for(int v=0;v<16&&ok;v++){double A[4][4],B[4][4];for(int i=0;i<4;i++)for(int j=0;j<4;j++){A[i][j]=P[0][i][j];B[i][j]=P[1][i][j];for(int l=0;l<4;l++){double g=(v>>l&1)?h:-h;A[i][j]+=g*D[l][0][i][j];B[i][j]+=g*D[l][1][i][j];}}
  ok=chol(A,B,t+MARGIN+0.5*Lam*h*h*(1+1e-9));}
 if(ok)return;if(k+1>K){fail=1;printf("too deep\n");return;}
 int s=1<<(K-k-1);for(int v=0;v<16;v++){int q[4];for(int l=0;l<4;l++)q[l]=c[l]+((v>>l&1)?s:-s);rec(q,k+1);}}
int main(int n,char**a){FILE*f=fopen(a[1],"r"),*g=fopen("trig.txt","r");t=atof(a[2]);if(fscanf(f,"%d %lf %lf",&ny,&Lam,&SA)!=3)return 1;
 for(int i=0;i<ny;i++){for(int l=0;l<4;l++){if(!fscanf(f,"%d",&Y[i][l]))return 1;if(abs(Y[i][l])>2)return 2;}for(int j=0;j<16;j++)if(!fscanf(f,"%lf",&C[i][j]))return 1;}
 if(!fscanf(g,"%d",&K))return 1;int N=1<<K;ct=malloc(8*(2*N+1));st=malloc(8*(2*N+1));for(int j=0;j<=2*N;j++)if(fscanf(g,"%lf %lf",ct+j,st+j)!=2)return 1;
 int c[4]={0,0,0,0};rec(c,0);printf("%s: %s lambda_min >= %.4f on |p|_inf<=13/4; boxes %ld, finest half-width 13/4*2^-%d\n",a[1],fail?"FAILED":"CERTIFIED",t,boxes,deepest);return fail;}
