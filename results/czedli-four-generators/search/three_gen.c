/* Does Equ(n) have a three-element generating set?  Exhaustive, for n = 4..7. */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
static int NN;
static int *M, *J;
#define MM(i,j) M[(long)(i)*NN+(j)]
#define JJ(i,j) J[(long)(i)*NN+(j)]
static int *S; static char *inS;
static int closure_size(int a,int b,int c){
    memset(inS,0,NN); int n=0,g[3]={a,b,c};
    for(int t=0;t<3;t++) if(!inS[g[t]]){inS[g[t]]=1;S[n++]=g[t];}
    if(n<3) return 0;
    for(int i=0;i<n;i++){ int x=S[i];
        for(int j=0;j<=i;j++){ int y=S[j], m=MM(x,y), u=JJ(x,y);
            if(!inS[m]){inS[m]=1;S[n++]=m; if(n==NN) return NN;}
            if(!inS[u]){inS[u]=1;S[n++]=u; if(n==NN) return NN;} } }
    return n;
}
int main(int argc,char**argv){
    FILE*f=fopen(argv[1],"r"); if(!f){fprintf(stderr,"no tables\n");return 1;}
    if(fscanf(f,"%d",&NN)!=1) return 1;
    M=malloc(sizeof(int)*(long)NN*NN); J=malloc(sizeof(int)*(long)NN*NN);
    S=malloc(sizeof(int)*(NN+8)); inS=malloc(NN);
    int tmp; for(int i=0;i<NN;i++) if(fscanf(f,"%d",&tmp)!=1) return 1;   /* block counts */
    for(long i=0;i<(long)NN*NN;i++) if(fscanf(f,"%d",&M[i])!=1) return 1;
    for(long i=0;i<(long)NN*NN;i++) if(fscanf(f,"%d",&J[i])!=1) return 1;
    fclose(f);
    long long tried=0; int gen=0, best=0;
    for(int a=0;a<NN;a++)for(int b=a+1;b<NN;b++)for(int c=b+1;c<NN;c++){
        tried++; int s=closure_size(a,b,c);
        if(s>best) best=s;
        if(s==NN) gen++;
    }
    printf("{\"lattice_size\": %d, \"triples\": %lld, \"generating\": %d, \"largest_closure\": %d}\n",
           NN, tried, gen, best);
    return 0;
}
