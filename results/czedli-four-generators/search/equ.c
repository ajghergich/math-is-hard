// Sanity pilot: random 4-tuples (mu1..mu4) in Equ(N) with block counts k,k+1,k+2,k+3; report largest generated sublattice. Not a proof.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#ifndef N
#define N 7
#endif
typedef unsigned long long u64;
static int E=0; static u64 el[1000]; static int nb[1000];
static short J[1000][1000], M[1000][1000];
static u64 tc(u64 r){int ch=1; while(ch){ch=0; for(int i=0;i<N;i++)for(int j=0;j<N;j++) if(r>>(i*N+j)&1) for(int k=0;k<N;k++) if((r>>(j*N+k)&1)&&!(r>>(i*N+k)&1)){r|=1ULL<<(i*N+k);ch=1;}} return r;}
static int find(u64 r){for(int i=0;i<E;i++) if(el[i]==r) return i; return -1;}
static int rgs[N];
static void gen(int pos,int mx){ if(pos==N){u64 r=0;int b=0;for(int i=0;i<N;i++){if(rgs[i]+1>b)b=rgs[i]+1;for(int j=0;j<N;j++) if(rgs[i]==rgs[j]) r|=1ULL<<(i*N+j);} nb[E]=b; el[E++]=r; return;}
  for(int v=0;v<=mx+1;v++){rgs[pos]=v; gen(pos+1, v>mx?v:mx);} }
static u64 rs=88172645463325252ULL; static u64 xr(){rs^=rs<<13;rs^=rs>>7;rs^=rs<<17;return rs;}
int main(int argc,char**argv){
  rgs[0]=0; gen(1,0); printf("|Equ(%d)|=%d\n",N,E);
  for(int a=0;a<E;a++)for(int b=0;b<E;b++){M[a][b]=find(el[a]&el[b]); J[a][b]=find(tc(el[a]|el[b]));}
  int k=atoi(argv[1]); long samples=atol(argv[2]); double cap=atof(argv[3]);
  int cls[N+2][1000], cn[N+2]; memset(cn,0,sizeof cn);
  for(int i=0;i<E;i++){cls[nb[i]][cn[nb[i]]++]=i;}
  printf("window %d..%d sizes %d %d %d %d\n",k,k+3,cn[k],cn[k+1],cn[k+2],cn[k+3]);
  static int in[1000]; int S[1000]; int best=0; long hit=0; clock_t t0=clock(); long s;
  for(s=0;s<samples;s++){
    memset(in,0,sizeof in); int n=0;
    for(int t=0;t<4;t++){int x=cls[k+t][xr()%cn[k+t]]; in[x]=1; S[n++]=x;}
    for(int i=0;i<n;i++) for(int j=0;j<=i;j++){int a=S[i],b=S[j]; int m=M[a][b], jn=J[a][b]; if(!in[m]){in[m]=1;S[n++]=m;} if(!in[jn]){in[jn]=1;S[n++]=jn;}}
    if(n>best){best=n; printf("sample %ld: closure %d gens %d %d %d %d\n",s,n,S[0],S[1],S[2],S[3]); fflush(stdout);}
    if(n==E){hit++; if(hit==1){printf("GENERATING 4-TUPLE FOUND (unverified):"); for(int t=0;t<4;t++){printf(" [");for(int i=0;i<N;i++){for(int j=0;j<N;j++) if(el[S[t]]>>(i*N+j)&1){printf("%d",j);break;}}printf("]");} printf("\n");}}
    if((double)(clock()-t0)/CLOCKS_PER_SEC>cap){printf("time cap at sample %ld\n",s); break;}
  }
  printf("samples %ld best %d hits %ld\n",s,best,hit);
}
