/* For each window of four consecutive block counts on 7 points, count the
   four-element subsets of Equ(7) that generate Equ(7).                     */
#include <stdio.h>
#include <string.h>
#include <stdlib.h>
#define NN 877
static int M[NN][NN], J[NN][NN], BL[NN];
static int S[NN+8]; static char inS[NN];
static int gens4(int a,int b,int c,int d){
    memset(inS,0,sizeof(inS));
    int n=0,g[4]={a,b,c,d};
    for(int t=0;t<4;t++) if(!inS[g[t]]){inS[g[t]]=1;S[n++]=g[t];}
    if(n<4) return 0;
    for(int i=0;i<n;i++){
        int x=S[i];
        for(int j=0;j<=i;j++){
            int y=S[j], m=M[x][y], u=J[x][y];
            if(!inS[m]){inS[m]=1;S[n++]=m; if(n==NN) return 1;}
            if(!inS[u]){inS[u]=1;S[n++]=u; if(n==NN) return 1;}
        }
    }
    return n==NN;
}
int main(int argc,char**argv){
    FILE*f=fopen("equ7_tables.txt","r"); int t;
    if(!f){fprintf(stderr,"no tables\n");return 1;}
    if(fscanf(f,"%d",&t)!=1||t!=NN) return 1;
    for(int i=0;i<NN;i++) if(fscanf(f,"%d",&BL[i])!=1) return 1;
    for(int i=0;i<NN;i++)for(int j=0;j<NN;j++) if(fscanf(f,"%d",&M[i][j])!=1) return 1;
    for(int i=0;i<NN;i++)for(int j=0;j<NN;j++) if(fscanf(f,"%d",&J[i][j])!=1) return 1;
    fclose(f);
    /* control mode: run the note's own witness, and degenerate inputs, through
       the SAME gens4 used for the counts below. */
    if(!strcmp(argv[1],"control")){
        int w[4]; FILE*c=fopen("control_idx.txt","r");
        if(!c){fprintf(stderr,"no control_idx.txt\n");return 1;}
        for(int i=0;i<4;i++) fscanf(c,"%d",&w[i]);
        fclose(c);
        printf("POSITIVE  the note's witness, block counts %d,%d,%d,%d: gens4 = %d (want 1)\n",
               BL[w[0]],BL[w[1]],BL[w[2]],BL[w[3]], gens4(w[0],w[1],w[2],w[3]));
        printf("NEGATIVE  generator 4 repeated:  gens4 = %d (want 0)\n", gens4(w[0],w[1],w[2],w[2]));
        printf("NEGATIVE  generator 1 repeated:  gens4 = %d (want 0)\n", gens4(w[0],w[0],w[1],w[2]));
        printf("NEGATIVE  all four the same:     gens4 = %d (want 0)\n", gens4(w[0],w[0],w[0],w[0]));
        /* sensitivity: how many single replacements of the fourth generator still work */
        int keep=0,tot=0;
        for(int i=0;i<NN;i++){ if(i==w[3]) continue; tot++; if(gens4(w[0],w[1],w[2],i)) keep++; }
        printf("SENSITIVITY  replacing generator 4 by each of the other %d elements: %d still generate\n", tot, keep);
        return 0;
    }
    int k0=atoi(argv[1]);
    static int L[8][NN]; static int C[8];
    for(int k=k0;k<k0+4;k++){ C[k-k0]=0; for(int i=0;i<NN;i++) if(BL[i]==k) L[k-k0][C[k-k0]++]=i; }
    long long total=0, gen=0; int fa=-1,fb=-1,fc=-1,fd=-1;
    for(int a=0;a<C[0];a++)for(int b=0;b<C[1];b++)for(int c=0;c<C[2];c++)for(int d=0;d<C[3];d++){
        total++;
        if(gens4(L[0][a],L[1][b],L[2][c],L[3][d])){
            gen++; if(fa<0){fa=L[0][a];fb=L[1][b];fc=L[2][c];fd=L[3][d];}
        }
    }
    printf("{\"window\": \"%d,%d,%d,%d\", \"sizes\": [%d,%d,%d,%d], \"tested\": %lld, \"generating\": %lld}\n",
           k0,k0+1,k0+2,k0+3,C[0],C[1],C[2],C[3],total,gen);
    return 0;
}
