// Sanity pilot: random 4-subsets of Quo(4); report largest generated sublattice. Not a proof.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#define N 4
static int E=0; static unsigned short el[400]; static short idx[65536];
static short J[400][400], M[400][400];
static unsigned short tc(unsigned short r){ // transitive closure, bit i*N+j means (i,j)
  int ch=1; while(ch){ch=0; for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(r>>(i*N+j)&1) for(int k=0;k<N;k++) if((r>>(j*N+k)&1) && !(r>>(i*N+k)&1)){r|=1<<(i*N+k);ch=1;}} return r;}
static unsigned long long rs=88172645463325252ULL; static unsigned long long xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int main(int argc,char**argv){
  unsigned short diag=0; for(int i=0;i<N;i++) diag|=1<<(i*N+i);
  memset(idx,-1,sizeof idx);
  for(int r=0;r<65536;r++){ if((r&diag)!=diag) continue; if(tc(r)!=r) continue; idx[r]=E; el[E++]=r; }
  printf("|Quo(4)|=%d\n",E);
  for(int a=0;a<E;a++)for(int b=0;b<E;b++){ M[a][b]=idx[el[a]&el[b]]; J[a][b]=idx[tc(el[a]|el[b])]; }
  long samples=atol(argv[1]); int best=0; int in[400]; int S[400];
  clock_t t0=clock(); long hit=0;
  for(long s=0;s<samples;s++){
    memset(in,0,sizeof in); int n=0;
    while(n<4){ int x=xr()%E; if(!in[x]){in[x]=1;S[n++]=x;} }
    for(int i=0;i<n;i++) for(int j=0;j<=i;j++){ // process pairs (i,j) with j<=i in order of insertion
      int a=S[i],b=S[j]; int m=M[a][b], jn=J[a][b];
      if(!in[m]){in[m]=1;S[n++]=m;} if(!in[jn]){in[jn]=1;S[n++]=jn;}
    }
    if(n>best){best=n; printf("sample %ld: closure %d gens %d %d %d %d\n",s,n,S[0],S[1],S[2],S[3]); fflush(stdout);}
    if(n==E){hit++; if(hit==1) printf("GENERATING 4-SET FOUND (unverified)\n");}
    if((double)(clock()-t0)/CLOCKS_PER_SEC>50) {printf("time cap at sample %ld\n",s); break;}
  }
  printf("best %d hits %ld\n",best,hit);
}
