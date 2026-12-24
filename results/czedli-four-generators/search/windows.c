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
/* The same closure with no early exit and no duplicate guard, so it reports a
   SIZE instead of a yes/no.  Control mode uses it to choose a non-generating
   quadruple without asking gens4, and then to cross-check gens4's answer
   against a plain count.  Nothing outside control mode calls it.           */
static int SZ[NN+8]; static char inSZ[NN];
static int closure_size(int a,int b,int c,int d){
    memset(inSZ,0,sizeof(inSZ));
    int n=0,g[4]={a,b,c,d};
    for(int t=0;t<4;t++) if(!inSZ[g[t]]){inSZ[g[t]]=1;SZ[n++]=g[t];}
    for(int i=0;i<n;i++){
        int x=SZ[i];
        for(int j=0;j<=i;j++){
            int y=SZ[j], m=M[x][y], u=J[x][y];
            if(!inSZ[m]){inSZ[m]=1;SZ[n++]=m;}
            if(!inSZ[u]){inSZ[u]=1;SZ[n++]=u;}
        }
    }
    return n;
}
int main(int argc,char**argv){
    if(argc<2){fprintf(stderr,"usage: windows control | windows <first block count>\n");return 2;}
    FILE*f=fopen("equ7_tables.txt","r"); int t;
    if(!f){fprintf(stderr,"no tables\n");return 1;}
    if(fscanf(f,"%d",&t)!=1||t!=NN) return 1;
    for(int i=0;i<NN;i++) if(fscanf(f,"%d",&BL[i])!=1) return 1;
    for(int i=0;i<NN;i++)for(int j=0;j<NN;j++) if(fscanf(f,"%d",&M[i][j])!=1) return 1;
    for(int i=0;i<NN;i++)for(int j=0;j<NN;j++) if(fscanf(f,"%d",&J[i][j])!=1) return 1;
    fclose(f);
    /* Control mode: run the note's own witness, degenerate inputs, and one
       genuinely non-generating quadruple of DISTINCT elements, through the SAME
       gens4 used for the counts below.

       The three repeated-element negatives feed duplicate elements, so gens4
       rejects them at its own "if(n<4) return 0" guard before any closure runs:
       they exercise that guard, not the closure.  That is why the fourth
       negative is built from four distinct elements of the 2,3,4,5 window --
       there the closure routine runs to completion and must still report 0.
       The quadruple is picked by closure_size, not by gens4, so the choice does
       not presuppose the answer, and the two routines are then required to
       agree.  Every expectation below is checked: a disagreement makes control
       mode exit nonzero instead of only printing "(want N)" for a reader.    */
    if(!strcmp(argv[1],"control")){
        int w[4]; FILE*c=fopen("control_idx.txt","r");
        if(!c){fprintf(stderr,"no control_idx.txt\n");return 1;}
        for(int i=0;i<4;i++){
            if(fscanf(c,"%d",&w[i])!=1){fprintf(stderr,"control_idx.txt: need 4 indices\n");return 1;}
            if(w[i]<0||w[i]>=NN){fprintf(stderr,"control_idx.txt: index %d out of range\n",w[i]);return 1;}
        }
        fclose(c);
        int fails=0;
        #define WANT(got,exp,what) do{ if((got)!=(exp)){ fails++; \
            fprintf(stderr,"windows control: %s gave %d, want %d\n",(what),(got),(exp)); } }while(0)
        int pos=gens4(w[0],w[1],w[2],w[3]);
        printf("POSITIVE  the note's witness, block counts %d,%d,%d,%d: gens4 = %d (want 1)\n",
               BL[w[0]],BL[w[1]],BL[w[2]],BL[w[3]], pos);
        WANT(pos,1,"POSITIVE the note's witness");
        int n1=gens4(w[0],w[1],w[2],w[2]);
        printf("NEGATIVE  generator 4 repeated:  gens4 = %d (want 0)\n", n1);
        WANT(n1,0,"NEGATIVE generator 4 repeated");
        int n2=gens4(w[0],w[0],w[1],w[2]);
        printf("NEGATIVE  generator 1 repeated:  gens4 = %d (want 0)\n", n2);
        WANT(n2,0,"NEGATIVE generator 1 repeated");
        int n3=gens4(w[0],w[0],w[0],w[0]);
        printf("NEGATIVE  all four the same:     gens4 = %d (want 0)\n", n3);
        WANT(n3,0,"NEGATIVE all four the same");
        /* four DISTINCT elements, one of each block count 2,3,4,5: the first
           quadruple in index order whose closure reaches at least 100 of the
           877 elements, so the closure demonstrably ran and grew and the test
           is not the trivial case of four nested partitions. */
        static int WL[4][NN]; int WC[4]={0,0,0,0};
        for(int k=2;k<=5;k++) for(int i=0;i<NN;i++) if(BL[i]==k) WL[k-2][WC[k-2]++]=i;
        int q[4]={0,0,0,0}, qcl=0, found=0;
        for(int a=0;a<WC[0]&&!found;a++)for(int b=0;b<WC[1]&&!found;b++)
        for(int cc=0;cc<WC[2]&&!found;cc++)for(int d=0;d<WC[3]&&!found;d++){
            int s=closure_size(WL[0][a],WL[1][b],WL[2][cc],WL[3][d]);
            if(s>=100){ q[0]=WL[0][a];q[1]=WL[1][b];q[2]=WL[2][cc];q[3]=WL[3][d]; qcl=s; found=1; }
        }
        if(!found){
            fails++;
            fprintf(stderr,"windows control: found no four distinct elements of the "
                           "2,3,4,5 window with a closure of 100 or more\n");
        }else{
            int n4=gens4(q[0],q[1],q[2],q[3]);
            printf("NEGATIVE  four distinct elements, block counts %d,%d,%d,%d "
                   "(indices %d,%d,%d,%d, closure %d of %d): gens4 = %d (want 0)\n",
                   BL[q[0]],BL[q[1]],BL[q[2]],BL[q[3]],q[0],q[1],q[2],q[3],qcl,NN,n4);
            WANT(n4,0,"NEGATIVE four distinct elements of the 2,3,4,5 window");
            WANT(qcl==NN,n4==1,"gens4 and closure_size agree on that negative");
        }
        int pcl=closure_size(w[0],w[1],w[2],w[3]);
        printf("CROSSCHECK  plain closure count of the witness: %d of %d (want %d)\n", pcl, NN, NN);
        WANT(pcl,NN,"CROSSCHECK plain closure count of the witness");
        WANT(pcl==NN,pos==1,"gens4 and closure_size agree on the witness");
        /* sensitivity: how many single replacements of the fourth generator still work */
        int keep=0,tot=0;
        for(int i=0;i<NN;i++){ if(i==w[3]) continue; tot++; if(gens4(w[0],w[1],w[2],i)) keep++; }
        printf("SENSITIVITY  replacing generator 4 by each of the other %d elements: %d still generate\n", tot, keep);
        #undef WANT
        if(fails){
            fprintf(stderr,"windows control: %d control(s) disagreed with the stated expectation\n",fails);
            return 1;
        }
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
