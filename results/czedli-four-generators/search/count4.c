/* Exhaustive count of 4-element generating subsets of Quo(4). */
#include <stdio.h>
#include <string.h>
static int Nn, M[355][355], J[355][355];
static int S[400]; static char inS[355];
static int closes_all(int a,int b,int c,int d){
    memset(inS,0,sizeof(inS));
    int n=0; int g[4]={a,b,c,d};
    for(int t=0;t<4;t++){ if(!inS[g[t]]){inS[g[t]]=1;S[n++]=g[t];} }
    for(int i=0;i<n;i++){
        int x=S[i];
        for(int j=0;j<=i;j++){
            int y=S[j], m=M[x][y], u=J[x][y];
            if(!inS[m]){inS[m]=1;S[n++]=m; if(n==355) return 1;}
            if(!inS[u]){inS[u]=1;S[n++]=u; if(n==355) return 1;}
        }
    }
    return n==355;
}
int main(void){
    FILE*f=fopen("quo4_tables.txt","r");
    if(!f){fprintf(stderr,"no tables\n");return 1;}
    if(fscanf(f,"%d",&Nn)!=1) return 1;
    for(int i=0;i<Nn;i++)for(int j=0;j<Nn;j++) if(fscanf(f,"%d",&M[i][j])!=1) return 1;
    for(int i=0;i<Nn;i++)for(int j=0;j<Nn;j++) if(fscanf(f,"%d",&J[i][j])!=1) return 1;
    fclose(f);
    long long total=0, gen=0;
    for(int a=0;a<Nn;a++)for(int b=a+1;b<Nn;b++)for(int c=b+1;c<Nn;c++)for(int d=c+1;d<Nn;d++){
        total++; if(closes_all(a,b,c,d)) gen++;
    }
    printf("{\"four_subsets_tested\": %lld, \"generating\": %lld, \"rate_percent\": %.6f}\n",
           total, gen, 100.0*(double)gen/(double)total);
    return 0;
}
