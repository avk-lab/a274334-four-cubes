// For prime q (q != 2,3): search a nondegenerate identity sum_{i<=4} (a_i t + b_i)^3 = t^3 over F_q.
// Family 1: x1,2 = a t +- b, x3,4 = c t +- d.  Also report count of all nontrivial n=1 identities (brute force on a_i,b_i, i<=3).
#include <stdio.h>
#include <stdlib.h>
int q;
int md(long x){ x%=q; return x<0?x+q:x; }
int main(int argc,char**argv){ for(int ai=1;ai<argc;ai++){ q=atoi(argv[ai]); long found=0;
  int mu[3],nm=0; for(int z=1;z<q;z++) if(md((long)z*z*z)==1) mu[nm++]=z;
  int inv2=(q+1)/2;
  for(int a=1;a<q;a++) for(int c=1;c<q;c++){ if(md(2L*(md((long)a*a*a)+md((long)c*c*c)))!=1) continue;
    for(int d=1;d<q;d++) for(int b=1;b<q;b++){ if(md((long)a*b*b+(long)c*d*d)) continue;
      // nondegeneracy: pairs x_i^3+x_j^3 != 0 i.e. x_j != -z x_i ; x_i != z t (b,d nonzero ok)
      long X[4][2]={{a,b},{a,q-b},{c,d},{c,q-d}}; int ok=1;
      for(int i=0;i<4&&ok;i++) for(int j=i+1;j<4&&ok;j++) for(int z=0;z<nm;z++) if(md(X[j][0]+(long)mu[z]*X[i][0])==0 && md(X[j][1]+(long)mu[z]*X[i][1])==0) ok=0;
      if(ok){ if(!found) printf("q=%d: (%dt+%d)^3+(%dt-%d)^3+(%dt+%d)^3+(%dt-%d)^3 = t^3\n",q,a,b,a,b,c,d,c,d); found++; } } }
  if(!found) printf("q=%d: no identity of the symmetric shape\n",q); } }
