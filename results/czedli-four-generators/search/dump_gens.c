/* Dump the generating four-sets, as index quadruples, for later orbit counting.
   argv[1] tables file, argv[2] output file, argv[3..6] the four block counts
   (or "all" in argv[3] to range over every four-subset of the lattice).      */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
static int NN; static int *M,*J,*BL;
#define MM(i,j) M[(long)(i)*NN+(j)]
#define JJ(i,j) J[(long)(i)*NN+(j)]
static int *S; static char *inS;
static int gens4(int a,int b,int c,int d){
    memset(inS,0,NN); int n=0,g[4]={a,b,c,d};
    for(int t=0;t<4;t++) if(!inS[g[t]]){inS[g[t]]=1;S[n++]=g[t];}
    if(n<4) return 0;
    for(int i=0;i<n;i++){ int x=S[i];
        for(int j=0;j<=i;j++){ int y=S[j], m=MM(x,y), u=JJ(x,y);
            if(!inS[m]){inS[m]=1;S[n++]=m; if(n==NN) return 1;}
            if(!inS[u]){inS[u]=1;S[n++]=u; if(n==NN) return 1;} } }
    return n==NN;
}
int main(int argc,char**argv){
    FILE*f=fopen(argv[1],"r"); if(fscanf(f,"%d",&NN)!=1) return 1;
    M=malloc(sizeof(int)*(long)NN*NN); J=malloc(sizeof(int)*(long)NN*NN);
    BL=malloc(sizeof(int)*NN); S=malloc(sizeof(int)*(NN+8)); inS=malloc(NN);
    for(int i=0;i<NN;i++) fscanf(f,"%d",&BL[i]);
    for(long i=0;i<(long)NN*NN;i++) fscanf(f,"%d",&M[i]);
    for(long i=0;i<(long)NN*NN;i++) fscanf(f,"%d",&J[i]);
    fclose(f);
    FILE*o=fopen(argv[2],"w"); long long gen=0,tried=0;
    if(!strcmp(argv[3],"all")){
        for(int a=0;a<NN;a++)for(int b=a+1;b<NN;b++)for(int c=b+1;c<NN;c++)for(int d=c+1;d<NN;d++){
            tried++; if(gens4(a,b,c,d)){gen++; fprintf(o,"%d %d %d %d\n",a,b,c,d);} }
    } else {
        int k[4]; for(int t=0;t<4;t++) k[t]=atoi(argv[3+t]);
        int *L[4],C[4];
        for(int t=0;t<4;t++){ L[t]=malloc(sizeof(int)*NN); C[t]=0;
            for(int i=0;i<NN;i++) if(BL[i]==k[t]) L[t][C[t]++]=i; }
        for(int a=0;a<C[0];a++)for(int b=0;b<C[1];b++)for(int c=0;c<C[2];c++)for(int d=0;d<C[3];d++){
            tried++; if(gens4(L[0][a],L[1][b],L[2][c],L[3][d])){
                gen++; fprintf(o,"%d %d %d %d\n",L[0][a],L[1][b],L[2][c],L[3][d]); } }
    }
    fclose(o);
    printf("{\"tested\": %lld, \"generating\": %lld, \"dumped_to\": \"%s\"}\n",tried,gen,argv[2]);
    return 0;
}
