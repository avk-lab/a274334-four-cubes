/* ffmon q n [maxpi] : for monic irreducible pi of degree n over F_q (q prime >= 5),
   count unordered monic solutions pi^3 = x1^3+x2^3+x3^3+x4^3, x1 = pi + r (deg r <= n-3),
   x2,x3,x4 monic of degree <= n-1 (forced by leading-term analysis). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
typedef unsigned long long u64;
int q,n,D; /* D = 3n-2 coefficients for degree <= 3n-3 */
static void mul(const int*a,int da,const int*b,int db,int*c){ for(int i=0;i<=da+db;i++)c[i]=0;
  for(int i=0;i<=da;i++) if(a[i]) for(int j=0;j<=db;j++) c[i+j]=(c[i+j]+a[i]*b[j])%q; }
static void cube(const int*a,int d,int*c){ int t[64]; mul(a,d,a,d,t); mul(t,2*d,a,d,c); }
static u64 enc(const int*c){ u64 k=0; for(int i=D-1;i>=0;i--) k=k*q+((c[i]%q)+q)%q; return k; }
typedef struct{u64 k; unsigned iy, iz;} E;
static int cmpE(const void*a,const void*b){ u64 x=((E*)a)->k,y=((E*)b)->k; return x<y?-1:x>y; }
static double H[16][16][16]; int M; int (*mon)[16]; int *mdeg; int (*mc)[64];
static int irred(const int*p){ /* trial division by monic polys of degree 1..n/2 */
  int a[16],r[16];
  for(int d=1; d<=n/2; d++){ long cnt=1; for(int i=0;i<d;i++)cnt*=q;
    for(long s=0;s<cnt;s++){ long x=s; for(int i=0;i<d;i++){a[i]=x%q;x/=q;} a[d]=1;
      memcpy(r,p,sizeof(int)*(n+1));
      for(int i=n;i>=d;i--){ int c=r[i]; if(c) for(int j=0;j<=d;j++) r[i-d+j]=((r[i-d+j]-c*a[j])%q+q)%q; }
      int z=1; for(int i=0;i<d;i++) if(r[i]) z=0; if(z) return 0; } }
  return 1; }
int main(int argc,char**argv){ q=atoi(argv[1]); n=atoi(argv[2]); long maxpi=argc>3?atol(argv[3]):1000000000L; D=3*n-2;
  /* monic polys of degree 0..n-1 */
  M=0; long qq=1; for(int d=0;d<n;d++){ M+=qq; qq*=q; }
  mon=malloc(sizeof(*mon)*M); mdeg=malloc(sizeof(int)*M); mc=malloc(sizeof(*mc)*M);
  int idx=0; qq=1; for(int d=0;d<n;d++){ for(long s=0;s<qq;s++){ long x=s; memset(mon[idx],0,sizeof(mon[idx]));
      for(int i=0;i<d;i++){mon[idx][i]=x%q;x/=q;} mon[idx][d]=1; mdeg[idx]=d; memset(mc[idx],0,sizeof(mc[idx])); cube(mon[idx],d,mc[idx]); idx++; } qq*=q; }
  long T=(long)M*(M+1)/2; E*tab=malloc(sizeof(E)*T); long t=0;
  for(int y=0;y<M;y++) for(int z=y;z<M;z++){ int c[64]; for(int i=0;i<D;i++) c[i]=(mc[y][i]+mc[z][i])%q; tab[t].k=enc(c); tab[t].iy=y; tab[t].iz=z; t++; }
  qsort(tab,T,sizeof(E),cmpE);
  long R=1; for(int i=0;i<=n-3;i++) R*=q; /* r of degree <= n-3 : q^(n-2) */
  long npi=0,nzero=0; double sum=0; long mn=-1,mx=0;
  long P=1; for(int i=0;i<n;i++) P*=q;
  int p[16]; 
  for(long s=0;s<P && npi<maxpi;s++){ long x=s; for(int i=0;i<n;i++){p[i]=x%q;x/=q;} p[n]=1; if(!irred(p)) continue;
    npi++; int p3[64]; cube(p,n,p3); long U=0;
    for(long rs=0; rs<R; rs++){ int x1[16]; memcpy(x1,p,sizeof(int)*(n+1)); long y=rs; for(int i=0;i<=n-3;i++){ x1[i]=(x1[i]+y%q)%q; y/=q; }
      int x13[64]; cube(x1,n,x13); int base[64]; for(int i=0;i<=3*n;i++) base[i]=((p3[i]-x13[i])%q+q)%q;
      for(int i=D;i<=3*n;i++) if(base[i]) { fprintf(stderr,"deg?\n"); exit(1); }
      for(int a=0;a<M;a++){ int c[64]; for(int i=0;i<D;i++) c[i]=((base[i]-mc[a][i])%q+q)%q; u64 k=enc(c);
        long lo=0,hi=T; while(lo<hi){ long m=(lo+hi)/2; if(tab[m].k<k) lo=m+1; else hi=m; }
        for(long m=lo;m<T && tab[m].k==k;m++) if((int)tab[m].iy>=a){ U++; int e[3]={mdeg[a],mdeg[tab[m].iy],mdeg[tab[m].iz]}; for(int u=0;u<3;u++)for(int v=u+1;v<3;v++) if(e[v]>e[u]){int w=e[u];e[u]=e[v];e[v]=w;} H[e[0]][e[1]][e[2]]++; } } }
    sum+=U; if(U==0) nzero++; if(mn<0||U<mn) mn=U; if(U>mx) mx=U;
    if(getenv("V")) { printf("pi="); for(int i=n;i>=0;i--) printf("%d",p[i]); printf(" U=%ld\n",U); } }
  double qn3=1; for(int i=0;i<n-3;i++) qn3*=q; if(n<3) qn3=1.0; 
  printf("q=%d n=%d #pi=%ld zero=%ld min=%ld max=%ld mean=%.3f mean/q^(n-3)=%.4f\n",q,n,npi,nzero,mn,mx,sum/npi,sum/npi/qn3);
  for(int a=0;a<16;a++)for(int b=0;b<16;b++)for(int c=0;c<16;c++) if(H[a][b][c]>0) printf("cfg %d %d %d mean %.5f\n",a,b,c,H[a][b][c]/npi);
  return 0; }
