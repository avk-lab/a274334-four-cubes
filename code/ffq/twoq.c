// q=7: search x_i = a_i U + b_i T + c_i (i=1..4) over F_7 with sum x_i^3 = U^3 in F_7[U,T], nondegenerate.
#include <stdio.h>
#include <stdlib.h>
int q;
int md(int x){x%=q; return x<0?x+q:x;}
// cubic in (U,T,1) coefficients indexed by exponents (i,j) with i+j<=3: c[i][j] coefficient of U^i T^j
void cube(int a,int b,int c,int out[4][4]){ for(int i=0;i<4;i++)for(int j=0;j<4;j++)out[i][j]=0;
  int bin[4][4]={{1,0,0,0},{1,1,0,0},{1,2,1,0},{1,3,3,1}}; int mult[4][4][4]; 
  // (aU+bT+c)^3 = sum 3!/(i!j!k!) a^i b^j c^k U^i T^j
  int f[4]={1,1,2,6};
  for(int i=0;i<=3;i++)for(int j=0;i+j<=3;j++){int k=3-i-j; int coef=6/(f[i]*f[j]*f[k]); int v=coef; for(int r=0;r<i;r++)v=v*a%q; for(int r=0;r<j;r++)v=v*b%q; for(int r=0;r<k;r++)v=v*c%q; out[i][j]=md(v);} }
int main(int argc,char**argv){ q=atoi(argv[1]); int Q3=q*q*q; static int C[2197][4][4]; for(int x=0;x<Q3;x++) cube(x/(q*q),(x/q)%q,x%q,C[x]);
  long cnt=0;
  for(int x1=0;x1<Q3;x1++) for(int x2=x1;x2<Q3;x2++) for(int x3=x2;x3<Q3;x3++){
    int R[4][4]; for(int i=0;i<4;i++)for(int j=0;j<4;j++) R[i][j]=md((i==3&&j==0?1:0)-C[x1][i][j]-C[x2][i][j]-C[x3][i][j]);
    for(int x4=x3;x4<Q3;x4++){ int ok=1; for(int i=0;i<4&&ok;i++)for(int j=0;i+j<4&&ok;j++) if(C[x4][i][j]!=R[i][j]) ok=0;
      if(!ok) continue;
      int X[4]={x1,x2,x3,x4}; int nd=1;
      for(int r=0;r<4;r++){ if(X[r]==0) nd=0; int a=X[r]/(q*q),b=(X[r]/q)%q,c=X[r]%q; if(b==0&&c==0&&(md(a*a*a)==1)) nd=0; }
      for(int r=0;r<4&&nd;r++)for(int s=r+1;s<4&&nd;s++){ int z=1; for(int i=0;i<4;i++)for(int j=0;i+j<4;j++) if(md(C[X[r]][i][j]+C[X[s]][i][j])) z=0; if(z) nd=0; }
      if(nd){ cnt++; if(cnt<=3){ printf("identity:"); for(int r=0;r<4;r++) printf(" (%dU+%dT+%d)",X[r]/(q*q),(X[r]/q)%q,X[r]%q); printf("\n");} } } }
  printf("nondegenerate two-variable identities over F_7 (unordered): %ld\n",cnt); }
